"""Check processed NPZ connections, optionally writing a new dataset.

    python scripts/audit_connections.py data/processed
    python scripts/audit_connections.py data/processed --output runs/checked_inputs

Default is read-only (exit 1 if repair is needed). A copy contains the supplied
NPZs, manifests and split lists. Supply --require-ids for a specific evaluation
split. A partial source remains partial. Originals are never edited.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from step6_write import reorder_connections  # noqa: E402


def inspect_record(path, dest=None):
    raw = path.read_bytes()
    with np.load(io.BytesIO(raw), allow_pickle=False) as z:
        old, chains, residues = z["connections"], z["chains"], z["residues"]
        fixed, changed = reorder_connections(old, chains, residues, n_atoms=len(z["atoms"]))
        swapped = any(not np.array_equal(old[k], fixed[k]) for k in fixed.dtype.names)
        mask = z["mask"].astype(bool)
        kept = mask[fixed["chain_1"]] & mask[fixed["chain_2"]]
        result = dict(id=path.stem, rows=len(old), retained=int(kept.sum()),
                      changed=changed, swapped=swapped, sha256=hashlib.sha256(raw).hexdigest())
        if dest is not None:
            target = dest / path.name
            if changed:
                payload = {k: fixed if k == "connections" else z[k] for k in z.files}
                np.savez_compressed(target, **payload)
            else:
                target.write_bytes(raw)
            result["output_sha256"] = hashlib.sha256(target.read_bytes()).hexdigest()
        return result


def audit(source, output=None, required=()):
    source = source.resolve()
    files = sorted((source / "structures").glob("*.npz"))
    if not files:
        raise ValueError(f"no structure files in {source}/structures")
    missing = set(required) - {p.stem for p in files}
    if missing:
        raise ValueError(f"missing required IDs: {sorted(missing)}")
    if output is not None:
        output = output.resolve()
        if output.exists() or source in output.parents:
            raise ValueError("output must be a new directory outside the source")
        output.parent.mkdir(parents=True, exist_ok=True)

    def scan(dest):
        records = []
        for path in files:
            try:
                records.append(inspect_record(path, dest))
            except (ValueError, KeyError, IndexError) as exc:
                raise ValueError(f"{path.name}: {exc}") from exc
        totals = {k: sum(r[k] for r in records) for k in ("rows", "retained", "changed", "swapped")}
        return dict(files=len(files), **totals, records=records)

    if output is None:
        return scan(None)
    # Publish only when every input passed. Never leave a half-written data
    # directory where a job might mistake it for a completed copy.
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "dataset"
        (stage / "structures").mkdir(parents=True)
        report = scan(stage / "structures")
        for glob in ("manifest.json", "manifest_test.json", "*.txt"):
            for path in source.glob(glob):
                shutil.copyfile(path, stage / path.name)
        (stage / "connection_audit.json").write_text(json.dumps(report, indent=2) + "\n")
        stage.rename(output)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--require-ids", type=Path)
    args = parser.parse_args()
    required = args.require_ids.read_text().split() if args.require_ids else ()
    if args.require_ids and not required:
        parser.error("empty list of required IDs")
    report = audit(args.source, args.output, required)
    print(json.dumps(report, indent=2))
    return int(args.output is None and report["changed"] > 0)


if __name__ == "__main__":
    sys.exit(main())
