#!/usr/bin/env python3
"""Fetch MSAs for the project's unique long chains from the public ColabFold
MMseqs2 service.

WHY A LOCAL CLIENT RATHER THAN MOL-1'S. Mol-1 ships
`mol/web_service/colab_request_utils.run_mmseqs2_service`, and it failed on our
276-residue heavy chain with "MMseqs2 API is giving errors", going
PENDING -> ERROR in 60 s. The sequence was not the problem (276 aa, no
non-standard characters) and neither was egress: a login node reaches
api.colabfold.com in 0.29 s, and a direct POST to /ticket/msa with mode=env
returns 200 and completes. So the fault is in that wrapper's request shape, not
in our input. This module uses the request form that was verified to work.

WHY THIS IS THREE SEARCHES AND NOT A PIPELINE. Across every input JSON there
are six unique protein sequences and three of them are 9-10 residue peptides,
where an MSA contributes nothing. What is left is two MHC heavy chains and one
b2m, reused across all 16 chain slots. This unblocks Mol-1 in its own regime,
the Protenix base arms, and the cutoff-matched comparison, all of which failed
for want of exactly these.

DELIBERATELY NOT SENT: any email address. The service invites a contact in the
User-Agent and the upstream client accepts an `email=`. The sequences here are
public PDB entries; the operator's contact details are not, so a generic tool
identifier goes out instead.

Run on a LOGIN node. Compute nodes have no route to the service.
"""
from __future__ import annotations

import argparse
import glob
import json
import pathlib
import sys
import time

import requests

HOST = "https://api.colabfold.com"
UA = {"User-Agent": "colabfold/1.5.5"}
MIN_LEN = 50
POLL = 20          # seconds; be a polite client on a shared public service
MAX_WAIT = 3600


def unique_chains(pattern: str) -> dict[str, int]:
    seqs: dict[str, int] = {}
    for f in sorted(glob.glob(pattern)):
        d = json.load(open(f))
        for it in (d if isinstance(d, list) else [d]):
            for ch in it.get("sequences", []):
                p = ch.get("proteinChain") or ch.get("protein") or {}
                s = p.get("sequence")
                if s and len(s) >= MIN_LEN:
                    seqs[s] = seqs.get(s, 0) + 1
    return seqs


def submit(seq: str, tag: str) -> str:
    r = requests.post(f"{HOST}/ticket/msa",
                      data={"q": f">{tag}\n{seq}\n", "mode": "env"},
                      headers=UA, timeout=60)
    r.raise_for_status()
    j = r.json()
    if "id" not in j:
        raise RuntimeError(f"no ticket id in {j}")
    return j["id"]


def wait(tid: str) -> None:
    t0 = time.time()
    last = None
    while time.time() - t0 < MAX_WAIT:
        s = requests.get(f"{HOST}/ticket/{tid}", headers=UA,
                         timeout=60).json().get("status")
        if s != last:
            print(f"      {s} at {time.time()-t0:.0f}s", flush=True)
            last = s
        if s == "COMPLETE":
            return
        if s == "ERROR":
            raise RuntimeError("service returned ERROR for this ticket")
        time.sleep(POLL)
    raise TimeoutError(f"still {last} after {MAX_WAIT}s")


def download(tid: str, dest: pathlib.Path) -> pathlib.Path:
    r = requests.get(f"{HOST}/result/download/{tid}", headers=UA,
                     timeout=300, stream=True)
    r.raise_for_status()
    out = dest / "msa.tar.gz"
    with open(out, "wb") as fh:
        for chunk in r.iter_content(chunk_size=1 << 20):
            fh.write(chunk)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default="runs/protenix/inputs/*.json")
    ap.add_argument("--out", default="data/assets/msa_colabfold")
    a = ap.parse_args()

    seqs = unique_chains(a.inputs)
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    print(f"{len(seqs)} unique chains of length >= {MIN_LEN}", flush=True)

    rc = 0
    for i, (s, n) in enumerate(sorted(seqs.items(), key=lambda kv: -len(kv[0]))):
        tag = f"chain{i}_len{len(s)}"
        dest = out / tag
        dest.mkdir(parents=True, exist_ok=True)
        got = dest / "msa.tar.gz"
        if got.is_file() and got.stat().st_size > 1000:
            print(f"  {tag}: already have {got.stat().st_size} B, skipping",
                  flush=True)
            continue
        (dest / "query.fasta").write_text(f">{tag}\n{s}\n")
        print(f"  {tag}: {len(s)} aa, used in {n} chain slots", flush=True)
        try:
            tid = submit(s, tag)
            print(f"      ticket {tid}", flush=True)
            wait(tid)
            p = download(tid, dest)
            print(f"      downloaded {p} ({p.stat().st_size} B)", flush=True)
        except Exception as e:
            print(f"      FAILED {type(e).__name__}: {e}", flush=True)
            rc = 1
    print("done", flush=True)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
