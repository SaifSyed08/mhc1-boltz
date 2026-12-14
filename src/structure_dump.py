"""Write predicted and true structures for chosen records, for PyMOL.

Why this exists
---------------
Validation keeps numbers, not coordinates, so a bad peptide RMSD could not be
looked at. Ernest (2026-10-12) asked for the unusual peptides to be inspected in
PyMOL. This callback writes, for every record listed in the env var
STRUCTURE_DUMP_IDS (comma-separated record ids, e.g. "7wj3,7t5m,7cir"):

  <output>/structures/<id>/truth.cif     the crystal, as the model was given it
                                         (masked chains removed; unresolved
                                         atoms left out)
  <output>/structures/<id>/sample<k>.cif each diffusion sample
  <output>/structures/<id>/view.pml      loads them, superposes every sample on
                                         the truth's alpha1/alpha2 groove CA (the
                                         MHC-Fine frame), colours the peptide

Each validation overwrites the files, so a training run leaves the last one.
Truth is batch["coords"][b, 0], the real complex, never Boltz's chain-swapped
truth (reports/UPSTREAM_PATCHES.md section 8).

Atom order: the tokenizer walks the unmasked chains, residues and atoms in
order, which is exactly Structure.remove_invalid_chains() order -- the same
assumption Boltz's own prediction writer makes (data/write/writer.py). A record
whose unpadded atom count does not match is skipped with a message, never
written wrong.
"""
import os
from dataclasses import replace
from pathlib import Path

import pathlib
import numpy as np
from pytorch_lightning import Callback

from peptide_rmsd import GROOVE_RESIDUES, record_ids


def _target_dirs(trainer):
    """record id -> the dataset's target_dir, for every validation record."""
    out = {}
    try:
        dl = trainer.val_dataloaders
        if isinstance(dl, (list, tuple)):
            dl = dl[0]
        for d in dl.dataset.datasets:
            for r in d.manifest.records:
                out[str(r.id)] = Path(d.target_dir)
    except Exception as exc:
        print(f"[structure_dump] target dirs unavailable: {type(exc).__name__}: {exc}")
    return out


class StructureDump(Callback):
    def __init__(self, output_dir):
        self.dir = Path(output_dir) / "structures"
        # Split on commas AND whitespace. `sbatch --export=ALL,VAR="a,b,c"`
        # splits its own argument on commas, so only "a" reaches the job and
        # "b"/"c" are read as further --export entries. Passing the ids
        # space-separated survives that, so accept either.
        raw = os.environ.get("STRUCTURE_DUMP_IDS", "").replace(",", " ")
        self.want = {s.strip() for s in raw.split() if s.strip()}
        # "all" writes every validation record. Needed for the interface-feature
        # work, where the question is whether a truth-free score ranks samples
        # across the whole val set, not how one peptide looks in PyMOL. Listing
        # 99 ids by hand invites a typo that silently drops a record, and a
        # dropped record is indistinguishable from one the atom-count guard
        # skipped.
        self.want_all = self.want == {"all"}
        self._ids = None
        self._dirs = {}
        if self.want_all:
            print(f"[structure_dump] will write EVERY validation record to "
                  f"{self.dir}")
        elif self.want:
            print(f"[structure_dump] will write {len(self.want)} record(s) to "
                  f"{self.dir}: {' '.join(sorted(self.want))}")

    def on_validation_epoch_start(self, trainer, pl_module):
        if self.want:
            self._ids = record_ids(trainer)
            self._dirs = self._dirs or _target_dirs(trainer)

    def on_validation_batch_start(self, trainer, pl_module, batch, batch_idx,
                                  dataloader_idx=0):
        """Publish which record is about to be validated, as `pl_module._record_id`.

        The record id is not visible inside Boltz1.forward, and contrast guidance
        has to know which record it is looking at to find that record's partner.
        Computed exactly as the dump below computes it (same ids list, same
        position formula), so the id used to pick a partner is the id the output
        is filed under. Set to None, never left stale, when it cannot be worked
        out: a guided run treats None as an error rather than guessing.
        """
        try:
            if self._ids is None:
                self._ids = record_ids(trainer)
            bsz = int(batch["asym_id"].shape[0])
            pos = batch_idx * bsz
            pl_module._record_id = (
                self._ids[pos] if self._ids and bsz == 1 and pos < len(self._ids) else None
            )
        except Exception:  # never let telemetry break a run
            pl_module._record_id = None

    def on_validation_batch_end(self, trainer, pl_module, outputs, batch, batch_idx,
                                dataloader_idx=0):
        # Runs BEFORE PeptideRMSD clears the stash only if registered first;
        # train.py registers this callback ahead of PeptideRMSD.
        if not self.want or trainer.sanity_checking:
            return
        stash = getattr(pl_module, "_val_stash", None)
        if stash is None:
            return
        try:
            bsz = int(batch["asym_id"].shape[0])
            for b in range(bsz):
                pos = batch_idx * bsz + b
                rid = self._ids[pos] if self._ids and pos < len(self._ids) else None
                if rid is not None and (self.want_all or rid in self.want):
                    self._write(rid, batch, stash, b)
        except Exception as exc:  # telemetry must never break a run
            print(f"[structure_dump] failed: {type(exc).__name__}: {exc}")

    @staticmethod
    def _atomic_savez(path, **arrays):
        """Write an .npz that a reader either sees whole or not at all.

        TWO writers race on this one path. (1) `_write` deliberately saves a
        minimal coords.npz BEFORE anything that can raise, then replaces it with
        a richer one once Structure.load() succeeds. (2) a single-record
        validation set is padded across DDP ranks, so EVERY rank runs this for
        the same record -- three `[structure_dump] will write 1 record(s)` lines
        in the log, three writers, one filename.

        np.savez_compressed truncates and then streams, so an interleaved write
        leaves a torn zip. On 2026-12-11 that destroyed basin_f0.3 and
        basin_f0.9 ("BadZipFile: Bad magic number for central directory") while
        f0.0/f0.5/f0.7 happened to win their races -- nondeterministic, 2 of 5.

        Writing to a per-rank temp file and os.replace()-ing it is atomic within
        a filesystem, so every reader sees one writer's complete output. The
        last finisher wins, and since all ranks compute the same record that is
        a valid result either way.

        NOT a rank-0 guard, deliberately: the distributed sampler decides which
        rank gets the record, and with padding that need not be rank 0. Gating
        on rank would silently write NOTHING whenever rank 0 was not the one
        holding the data -- trading loud corruption for a silent empty dump,
        which is the worse failure. Duplicated work on 2 ranks is the price.
        """
        import os
        import tempfile
        path = pathlib.Path(path)
        tag = os.environ.get("RANK") or os.environ.get("LOCAL_RANK") or str(os.getpid())
        # suffix MUST be .npz. np.savez_compressed appends ".npz" to any name
        # lacking it, and mkstemp has ALREADY created the bare path as an empty
        # file -- so with suffix=".tmp" the data lands in "<tmp>.tmp.npz" while
        # the empty "<tmp>.tmp" still exists, an existence check picks the empty
        # one, and os.replace puts a 0-byte file where the dump belongs. The
        # first version of this helper did exactly that and silently emptied
        # every record; the concurrency test below caught it. Keeping .npz means
        # numpy writes precisely the path we rename.
        fd, tmp = tempfile.mkstemp(dir=str(path.parent),
                                   prefix=f".{path.name}.r{tag}.", suffix=".npz")
        os.close(fd)
        try:
            np.savez_compressed(tmp, **arrays)
            assert os.path.getsize(tmp) > 0, f"empty temp dump {tmp}"
            os.replace(tmp, path)
        finally:
            if os.path.exists(tmp):
                try:
                    os.unlink(tmp)
                except OSError:
                    pass

    def _write(self, rid, batch, stash, b):
        from boltz.data.types import Interface, Structure
        from boltz.data.write.mmcif import to_mmcif

        pad = batch["atom_pad_mask"][b].bool()
        n = stash["n_samples"]
        true = batch["coords"][b, 0][pad].float().cpu().numpy()
        resolved = batch["atom_resolved_mask"][b][pad].bool().cpu().numpy()
        preds = [stash["pred"][b * n + k][pad].float().cpu().numpy() for k in range(n)]

        out = self.dir / rid
        out.mkdir(parents=True, exist_ok=True)

        # Coordinates FIRST, before anything that can raise. An earlier version
        # of this wrote them after Structure.load().remove_invalid_chains(),
        # which is exactly what fails: that function guards its connections
        # loop on `atom_1 in atom_map and atom_2 in atom_map` and then indexes
        # res_map/chain_map unconditionally (boltz/data/types.py connections
        # block), so a record carrying a connection whose residue or chain was
        # dropped raises KeyError. Records with a non-standard residue have
        # connections, so 7cir, 7cis and 7dyn died here while 7ciq, which has
        # none, wrote fine. The outer handler in on_validation_batch_end caught
        # it and the whole dump was lost.
        #
        # These arrays need no Structure at all. Atom order is the tokenizer's
        # walk over unmasked chains, residues and atoms in order, so it can be
        # reconstructed locally from data/processed/structures/<id>.npz without
        # going through remove_invalid_chains.
        self._atomic_savez(out / "coords.npz", true=true, resolved=resolved,
                           pred=np.stack(preds), record_id=np.array(rid))

        src = self._dirs.get(rid)
        if src is None:
            print(f"[structure_dump] {rid}: no target_dir, coords.npz kept"); return
        try:
            struct = Structure.load(src / "structures" / f"{rid}.npz").remove_invalid_chains()
        except Exception as exc:
            print(f"[structure_dump] {rid}: remove_invalid_chains failed, "
                  f"coords.npz kept: {type(exc).__name__}: {exc}")
            return
        if len(struct.atoms) != len(true):
            print(f"[structure_dump] {rid}: {len(struct.atoms)} structure atoms vs "
                  f"{len(true)} unpadded batch atoms -- not written")
            return

        # Rewrite coords.npz with the residue and chain metadata now that the
        # structure did load, so analysis does not have to reconstruct it. Same
        # path: the richer file replaces the minimal one written above. A record
        # that never gets here still has coordinates, which is the point.
        self._atomic_savez(
            out / "coords.npz",
            true=true, resolved=resolved, pred=np.stack(preds),
            atom_name=struct.atoms["name"], atom_res=np.concatenate(
                [np.full(int(r["atom_num"]), i, dtype=np.int32)
                 for i, r in enumerate(struct.residues)]),
            res_name=np.array([str(r["name"]) for r in struct.residues]),
            res_is_standard=struct.residues["is_standard"],
            res_atom_center=struct.residues["atom_center"],
            chain_name=np.array([str(c["name"]) for c in struct.chains]),
            chain_res_idx=struct.chains["res_idx"],
            chain_res_num=struct.chains["res_num"],
            chain_mol_type=struct.chains["mol_type"],
        )

        def save(name, coords, present):
            atoms = struct.atoms.copy()
            atoms["coords"] = coords
            atoms["is_present"] = present
            residues = struct.residues.copy()
            residues["is_present"] = True
            st = replace(struct, atoms=atoms, residues=residues,
                         interfaces=np.array([], dtype=Interface))
            (out / f"{name}.cif").write_text(to_mmcif(st))

        try:
            save("truth", true, resolved)
            for k, p in enumerate(preds):
                save(f"sample{k}", p, np.ones(len(p), dtype=bool))
            (out / "view.pml").write_text(self._pml(struct, n, resolved))
        except Exception as exc:  # coords.npz above is already written
            print(f"[structure_dump] {rid}: mmCIF/pml step failed, coords.npz "
                  f"kept: {type(exc).__name__}: {exc}")

    @staticmethod
    def _pml(struct, n, resolved):
        """Superpose on the groove exactly as peptide_rmsd does, colour the peptide.

        Groove = GROOVE_RESIDUES heavy-chain residues from the first one with a
        resolved CA (peptide_rmsd's groove_start), so PyMOL's frame is the
        metric's frame. Residues are numbered res_idx + 1 in the written mmCIF.
        """
        chains = list(struct.chains)
        hc = max(chains, key=lambda c: int(c["res_num"]))
        pep = min(chains, key=lambda c: int(c["res_num"]))
        res = struct.residues[hc["res_idx"]:hc["res_idx"] + hc["res_num"]]
        ok = [int(r["res_idx"]) for r in res if resolved[int(r["atom_center"])]]
        first = ok[0] if ok else 0
        # Only groove residues whose CA the crystal resolved: truth.cif omits the
        # rest, and pair_fit needs equal atom counts (the metric drops them too).
        keep = [i + 1 for i in ok if first <= i < first + GROOVE_RESIDUES]
        spans, start = [], None
        for a, b in zip(keep, keep[1:] + [None]):
            start = a if start is None else start
            if b != a + 1:
                spans.append(f"{start}-{a}" if a > start else f"{a}")
                start = None
        hc, pep = str(hc["name"]), str(pep["name"])
        groove = f"chain {hc} and resi {'+'.join(spans)} and name CA"
        lines = ["load truth.cif, truth"]
        for k in range(n):
            lines.append(f"load sample{k}.cif, sample{k}")
            if spans:   # no resolved heavy-chain CA: the metric skips it too
                lines.append(f"pair_fit sample{k} and {groove}, truth and {groove}")
        lines += [
            "hide everything",
            f"show cartoon, chain {hc}",
            f"show sticks, chain {pep} and not hydro",
            "color grey80, truth",
            "color lightblue, sample*",
            f"color green, truth and chain {pep}",
            f"color magenta, sample* and chain {pep}",
            f"orient chain {pep}",
            f"# peptide = chain {pep} (green: crystal, magenta: samples); heavy chain = {hc}",
        ]
        return "\n".join(lines) + "\n"
