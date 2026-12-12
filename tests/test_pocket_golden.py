"""Pins the rewritten pocket.py against the frozen pre-rewrite copy."""
import logging

import pytest

import pocket_reference as old
from vspipeline import pocket as new
from tests.test_pocket import _het

LINES = [
    _het("O", "HOH", "A", "1", 0.0, 0.0, 0.0),
    _het("O", "HOH", "A", "1", 0.5, 0.0, 0.0, serial=2),       # duplicate residue
    _het("O", "WAT", "B", "2", 3.0, 0.0, 0.0, serial=3),
    _het("O", "HOH", "A", "3", 4.0, 0.0, 0.0, serial=4),       # exactly on threshold
    _het("O", "HOH", "A", "4", 4.001, 0.0, 0.0, serial=5),
    _het("ZN", "ZN", "A", "5", 1.0, 2.0, 3.0, element="ZN", serial=6),
    _het("CA", "LIG", "A", "6", 1.0, 2.0, 3.0, element="", serial=7),  # name fallback
    _het("K", "K", "", "7", -1.0, -2.0, -3.0, element="K", serial=8),
    _het("PA", "NAD", "A", "8", 0.0, 0.0, 0.0, element="P", serial=9),
    _het("XX", "XXX", "A", "9", 0.0, 0.0, 0.0, element="XE", serial=10),
    _het("S1", "SO4", "A", "10", 0.0, 0.0, 0.0, element="S", serial=11),
    _het("H1", "HOH", "A", "11", -0.0, 0.0, 0.0, element="H", serial=12),
    "HETATM short",
    "ATOM      1  C   ALA A   1       0.000   0.000   0.000  1.00  0.00           C",
    "HETATM    1  Ü   ÜNI A  13       1.000   2.000   3.000  1.00  0.00           O",
]


@pytest.fixture
def pdb(tmp_path):
    p = tmp_path / "p.pdb"
    p.write_text("\n".join(LINES) + "\n", encoding="utf-8")
    return str(p)


def test_detectors_match(pdb):
    for fn, args in ((lambda m, f: m.detect_water_molecules(f, (0.0, 0.0, 0.0)), ()),
                     (lambda m, f: m.detect_water_molecules(f, (1.0, 1.0, 1.0), 0.0), ()),
                     (lambda m, f: m.detect_water_molecules(f, (0.0, 0.0, 0.0), 100.0), ()),
                     (lambda m, f: m.detect_metal_ions(f), ()),
                     (lambda m, f: m.detect_cofactors(f), ())):
        assert fn(new, pdb) == fn(old, pdb)
    assert len(old.detect_water_molecules(pdb, (0.0, 0.0, 0.0))) == 4  # boundary kept


def test_missing_and_empty_file(tmp_path, caplog):
    caplog.set_level(logging.DEBUG)
    missing = str(tmp_path / "none.pdb")
    empty = tmp_path / "e.pdb"
    empty.write_text("")
    for f in (missing, str(empty)):
        assert new.detect_metal_ions(f) == old.detect_metal_ions(f) == []
    msgs = [r.getMessage() for r in caplog.records]
    assert msgs[0] == msgs[1] or "Could not detect" in msgs[0]


def test_parse_and_line_builders(pdb):
    for line in LINES + ["", "HETATM"]:
        assert new._parse_hetatm(line) == old._parse_hetatm(line)
    for line in LINES:
        p = old._parse_hetatm(line)
        if p:
            assert new._hetatm_to_pdbqt_line(p, 7) == old._hetatm_to_pdbqt_line(p, 7)
    assert new._hetatm_to_pdbqt_line({**old._parse_hetatm(LINES[0]), "element": "ZN"}, 1) \
        == old._hetatm_to_pdbqt_line({**old._parse_hetatm(LINES[0]), "element": "ZN"}, 1)


def test_max_serial(tmp_path):
    f = tmp_path / "r.pdbqt"
    f.write_text("ATOM      3 x\nHETATM  abc\nATOM  99999 y\nREMARK 7\n")
    assert new._max_pdbqt_serial(str(f)) == old._max_pdbqt_serial(str(f)) == 99999
    assert new._max_pdbqt_serial(str(tmp_path / "no")) == old._max_pdbqt_serial(str(tmp_path / "no")) == 0


@pytest.mark.parametrize("chains", [["A"], ["A", "B"], ["Z"]])
@pytest.mark.parametrize("offset", [(0.0, 0.0, 0.0), (1.5, -2.25, 0.125)])
def test_append_matches(tmp_path, pdb, chains, offset, caplog):
    keep = [("A", "1", "HOH"), ("B", "2", "WAT"), ("A", "5", "ZN"), ("A", "9", "XXX"),
            ("A", "10", "SO4"), ("A", "8", "NAD"), ("A", "13", "ÜNI")]
    out = {}
    for tag, mod in (("old", old), ("new", new)):
        f = tmp_path / f"{tag}.pdbqt"
        f.write_text("ATOM      5  C   ALA A   1       0.000   0.000   0.000\n")
        caplog.clear()
        n = mod._append_hetatm_to_receptor(str(f), pdb, keep, chains, offset=offset)
        out[tag] = (n, f.read_bytes(), [r.getMessage() for r in caplog.records])
    assert out["new"] == out["old"]


def test_append_nonascii_written_as_utf8(tmp_path, pdb):
    f = tmp_path / "n.pdbqt"
    f.write_text("")
    new._append_hetatm_to_receptor(str(f), pdb, [("A", "13", "ÜNI")], ["A"])
    assert "Ü".encode("utf-8") in f.read_bytes()


def test_append_creates_missing_receptor(tmp_path, pdb):
    outs = []
    for mod in (old, new):
        f = tmp_path / f"{mod.__name__}.pdbqt"
        mod._append_hetatm_to_receptor(str(f), pdb, [("A", "5", "ZN")], ["A"])
        outs.append(f.read_bytes())
    assert outs[0] == outs[1] and outs[0].startswith(b"HETATM    1")
