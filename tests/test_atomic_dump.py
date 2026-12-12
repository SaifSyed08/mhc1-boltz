"""Three concurrent writers must never leave a torn or empty coords.npz.

This test exercises the REAL `_atomic_savez` from src/structure_dump.py by
extracting that function with `ast` and exec-ing it standalone, because
importing the module needs boltz installed.

It does NOT fall back to a local reimplementation. An earlier version did, and
the fallback carried the original bug, so the test kept failing after the fix
was in and kept passing against code that was never run. A test that quietly
substitutes its own copy of the thing under test measures nothing.

Regressions this pins:
  1. The DDP race. A single-record validation set is padded across ranks, so
     every rank writes the same path; non-atomic writes tore basin_f0.3 and
     basin_f0.9 into "BadZipFile" on 2026-12-11.
  2. The empty-file bug in the first fix. mkstemp pre-creates the bare path, and
     np.savez_compressed appends ".npz" to any name lacking it, so a ".tmp"
     suffix put the data in "<tmp>.tmp.npz" and renamed the 0-byte "<tmp>.tmp"
     over the dump.
"""

import ast
import multiprocessing as mp
import pathlib
import sys
import tempfile

import numpy as np

SRC = pathlib.Path(__file__).resolve().parent.parent / "src" / "structure_dump.py"
TARGET_FN = "_atomic_savez"


def load_real_function():
    """Pull TARGET_FN out of SRC without importing boltz. No fallback."""
    tree = ast.parse(SRC.read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == TARGET_FN:
            node.decorator_list = []          # drop @staticmethod
            mod = ast.Module(body=[node], type_ignores=[])
            ns = {"np": np, "pathlib": pathlib, "tempfile": tempfile}
            exec(compile(ast.fix_missing_locations(mod), str(SRC), "exec"), ns)
            return ns[TARGET_FN]
    raise AssertionError(f"{TARGET_FN} not found in {SRC} -- renamed or deleted?")


_FN = load_real_function()
_TARGET = None


def _worker(i):
    big = np.full((10, 3188, 3), float(i), dtype=np.float32)
    for _ in range(12):
        _FN(_TARGET, pred=big, who=np.array(i))


def main():
    global _TARGET
    with tempfile.TemporaryDirectory() as d:
        _TARGET = pathlib.Path(d) / "coords.npz"
        procs = [mp.Process(target=_worker, args=(i,)) for i in range(3)]
        for p in procs:
            p.start()
        for p in procs:
            p.join()
            assert p.exitcode == 0, f"writer exited {p.exitcode}"

        data = np.load(_TARGET, allow_pickle=True)
        who, pred = int(data["who"]), data["pred"]

        assert pred.shape == (10, 3188, 3), f"wrong shape {pred.shape}"
        assert (pred == float(who)).all(), "file mixes data from several writers"
        leftover = [f.name for f in pathlib.Path(d).iterdir() if f.name != "coords.npz"]
        assert not leftover, f"temp files left behind: {leftover}"

        print(f"PASS  readable, {pred.shape}, entirely from writer {who}, no temp residue")
        return 0


if __name__ == "__main__":
    sys.exit(main())
