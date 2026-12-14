"""Synthetic v1 data, independent of local files, GPU or Boltz installation."""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from audit_connections import audit  # noqa: E402
from step6_write import CONNECTION_V1, reorder_connections  # noqa: E402

V1 = np.dtype(CONNECTION_V1)
ARCHIVE = np.dtype(CONNECTION_V1[4:] + CONNECTION_V1[2:4] + CONNECTION_V1[:2])
CHAINS = np.array([(0, 1), (1, 2)], dtype=[("res_idx", "i4"), ("res_num", "i4")])
RES = np.array([(0, 4), (4, 3), (7, 2)], dtype=[("atom_idx", "i4"), ("atom_num", "i4")])
GOOD = (1, 1, 1, 2, 6, 7)
BAD = (6, 7, 1, 2, 1, 1)


@pytest.mark.parametrize("layout", [V1, ARCHIVE])
@pytest.mark.parametrize("row", [GOOD, BAD])
def test_layout_does_not_determine_values(layout, row):
    source = np.array([row], dtype=layout)
    original = source.copy()
    fixed, changed = reorder_connections(source, CHAINS, RES)
    assert fixed.dtype == V1 and fixed.tolist() == [GOOD]
    assert changed == (layout != V1 or row == BAD)
    assert np.array_equal(original, source)
    again, changed = reorder_connections(fixed, CHAINS, RES)
    assert not changed and np.array_equal(again, fixed)


def test_positional_load_and_token_graph():
    # A by-name copy of an atom-first archive row makes the old loader
    # connect atom 1 to itself instead of connecting atoms 6 and 7.
    archive = np.array([GOOD], dtype=ARCHIVE)
    legacy = np.empty(1, dtype=V1)
    for name in V1.names:
        legacy[name] = archive[name]
    assert legacy.tolist() == [BAD]
    fixed, _ = reorder_connections(legacy, CHAINS, RES)
    assert np.array_equal(archive.astype(V1), fixed)
    tokens = np.array([0, 0, 0, 0, 1, 1, 1, 2, 3])
    def edge(rows):
        return tuple(tokens[rows.astype(V1)[k][0]] for k in ("atom_1", "atom_2"))
    assert edge(legacy) == (0, 0)
    assert edge(fixed) == (1, 2)


@pytest.mark.parametrize("layout", [V1, ARCHIVE])
def test_empty(layout):
    out, changed = reorder_connections(np.empty(0, dtype=layout), CHAINS, RES)
    assert out.dtype == V1 and not len(out) and changed == (layout != V1)


def test_interchain_duplicate_and_invariant_rows():
    rows = [(0, 1, 0, 2, 3, 8)] * 2 + [(0, 0, 0, 0, 0, 0)]
    fixed, changed = reorder_connections(np.array(rows, dtype=V1), CHAINS, RES)
    assert not changed and fixed.tolist() == rows
    _, changed = reorder_connections(fixed[-1:], CHAINS, RES)
    assert not changed


@pytest.mark.parametrize("rows", [
    [GOOD, BAD], [(1, 1, 1, 2, 6, 6)], [(1, 1, 1, 2, 6, 9)],
    [(0, 1, 1, 2, 6, 7)], [(1, 1, 1, 3, 6, 7)], [(1, 1, 1, 2, -1, 7)],
    [(1, 1, 1, 2, 6, 2**32 + 7)],
])
def test_no_mixed_orientation_out_of_range_or_wrapping(rows):
    with pytest.raises(ValueError):
        reorder_connections(np.array(rows, dtype=[(k, "i8") for k in V1.names]), CHAINS, RES)


def test_outside_actual_atom_table():
    with pytest.raises(ValueError):
        reorder_connections(np.array([GOOD], dtype=V1), CHAINS, RES, n_atoms=7)


@pytest.mark.parametrize("bad", [
    np.zeros(1, dtype=CONNECTION_V1[:-1]), np.zeros((1, 1), dtype=V1),
    np.zeros(0, dtype=CONNECTION_V1 + [("other", "i4")]),
    np.zeros(1, dtype=[(k, "f8") for k in V1.names]),
])
def test_reject_unknown_schema(bad):
    with pytest.raises(ValueError):
        reorder_connections(bad, CHAINS, RES)


def test_ambiguous_overlapping_chain_metadata():
    chains = np.array([(0, 1), (0, 1)], dtype=CHAINS.dtype)
    with pytest.raises(ValueError, match="ambiguous"):
        reorder_connections(np.array([(0, 1, 0, 0, 1, 0)], dtype=V1), chains, RES)


def sample(source, name, rows):
    p = source / "structures" / (name + ".npz")
    p.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(p, atoms=np.arange(9), chains=CHAINS, residues=RES,
                        mask=np.array([False, True]), connections=np.array(rows, dtype=V1),
                        opaque=np.array([1.5, 2.5]))
    return p


def test_existing_data_copy(tmp_path):
    src, dst = tmp_path / "old", tmp_path / "new"
    a = sample(src, "a", [BAD, (3, 8, 0, 2, 0, 1)])
    b = sample(src, "b", [])
    (src / "manifest.json").write_text("[]")
    (src / "ids.txt").write_text("a\nb\n")
    before = a.read_bytes()
    assert audit(src)["changed"] == 1
    report = audit(src, dst, ["a", "b"])
    assert report["rows"] == 2 and report["retained"] == 1 and report["swapped"] == 1
    assert (dst / "manifest.json").read_bytes() == (src / "manifest.json").read_bytes()
    assert (dst / "ids.txt").read_text() == "a\nb\n"
    assert a.read_bytes() == before and (dst / "structures" / b.name).read_bytes() == b.read_bytes()
    with np.load(a) as old, np.load(dst / "structures" / a.name) as new:
        assert old.files == new.files and new["connections"].tolist() == [GOOD, (0, 1, 0, 2, 3, 8)]
        for k in old.files:
            if k != "connections":
                assert np.array_equal(old[k], new[k])
    assert not audit(dst)["changed"]
    for bad in (src, dst, src / "nested"):
        with pytest.raises(ValueError):
            audit(src, bad)


def test_no_partial_copy(tmp_path):
    src, dst = tmp_path / "old", tmp_path / "new"
    sample(src, "a", [BAD])
    with pytest.raises(ValueError, match="missing required"):
        audit(src, dst, ["absent"])
    sample(src, "z", [GOOD, BAD])
    with pytest.raises(ValueError, match="z.npz"):
        audit(src, dst)
    assert not dst.exists()


def test_writer_on_archive_shaped_input(tmp_path, monkeypatch):
    """Exercise the real stage, including its mask, dtype upgrade and manifest."""
    import step6_write as writer

    d = tmp_path / "data"
    (d / "npz_raw").mkdir(parents=True)
    for name, value in dict(ROOT=tmp_path, D=d, R=tmp_path / "reports",
                            OUT=d / "processed", MANIFEST_SRC=d / "manifest_source.json").items():
        monkeypatch.setattr(writer, name, value)
    (d / "candidates.json").write_text(json.dumps([{"pdb_id": "DEMO", "split": "validation"}]))
    (d / "chain_selection.json").write_text(json.dumps({"DEMO": {"keep_chain_idx": [1]}}))
    record = {"id": "demo", "chains": [
        {"chain_id": i, "chain_name": name, "msa_id": -1} for i, name in enumerate("AB")
    ]}
    writer.MANIFEST_SRC.write_text(json.dumps([record]))
    chains = np.array([(0, 1, "A"), (1, 2, "B")], dtype=CHAINS.dtype.descr + [("name", "U2")])
    np.savez(d / "npz_raw" / "demo.npz", chains=chains, atoms=np.arange(9), residues=RES,
             mask=np.ones(2, dtype=bool), connections=np.array([GOOD], dtype=ARCHIVE))
    writer.main()
    with np.load(writer.OUT / "structures" / "demo.npz") as z:
        assert z["mask"].tolist() == [False, True]
        assert z["connections"].dtype == V1 and z["connections"].tolist() == [GOOD]
        assert not z["chains"]["cyclic_period"].any()
    assert audit(writer.OUT)["changed"] == 0
    stats = json.loads((writer.R / "write_report.json").read_text())["stats"]
    assert stats["connections_values_swapped"] == 1
