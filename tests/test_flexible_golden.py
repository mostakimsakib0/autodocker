"""Pins the rewritten flexible.py against the frozen pre-rewrite copy."""
import logging
import os
import random

import pytest

import flexible_reference as old
from vspipeline import flexible as new

TYPES = ["C", "A", "N", "NA", "OA", "SA", "HD", "H", "Zn", "ZN", "CL", "Cl", "FE", "XX", "CA", "P", "MG"]
NAMES = ["N", "CA", "C", "O", "H", "CB", "CG", "CD", "CE", "NZ", "OG", "SD", "CD1", "CD2", "NE1", "OH"]


def _line(serial, name, resnum, chain="A", typ="C", xyz=(0.0, 0.0, 0.0), rec="ATOM  ",
          res="LYS", icode=" "):
    x, y, z = xyz
    return (f"{rec:<6s}{serial:>5d} {name:^4s} {res:>3s} {chain}{resnum:>4}{icode}   "
            f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}    {-0.1:+6.3f} {typ:<2s}")


def _receptor(rng, n_res=14, chains="ABC", junk=True, short=False):
    out, serial = ["REMARK header é", "ROOT"], 1
    for r in range(1, n_res + 1):
        chain = chains[(r - 1) % len(chains)] if rng.random() < .85 else rng.choice(chains)
        for name in rng.sample(NAMES, rng.randint(4, 12)):
            xyz = tuple(rng.uniform(-9, 9) + 0.0 for _ in range(3)) if rng.random() < .3 else \
                (r + rng.uniform(0, 1.6), rng.uniform(0, 1.6), rng.uniform(0, 1.6))
            rec = rng.choice(["ATOM  ", "ATOM  ", "HETATM"])
            out.append(_line(serial, name, r, chain, rng.choice(TYPES), xyz, rec,
                             icode=rng.choice(" A")))
            serial += 1
    if junk:
        out += [_line(9001, "CB", 3, "A")[:30] + "  xx.xxx   1.000   2.000  0.00  0.00    +0.0 C",
                _line(9002, "CB", 3, "A").replace("9002", "  zz", 1),
                *(["ATOM  short", "HETATM"] if short else []), "", "TER", "ENDROOT", "TORSDOF 4",
                _line(9003, "CA", 3, " "), _line(9004, "CB", 45, "A", xyz=(1, 1, 1))]
    rng.shuffle(out)
    return "\n".join(out) + rng.choice(["\n", ""])


def _outcome(fn, *a, **k):
    try:
        return ("ok", fn(*a, **k))
    except BaseException as e:
        return ("err", type(e).__name__, str(e))


def _logs(caplog, *paths):
    out = []
    for r in caplog.records:
        m = r.getMessage()
        for p in paths:
            m = m.replace(str(p), "<P>")
        out.append((r.levelname, m))
    return out


def _both(tmp_path, caplog, fn, content=None, **kw):
    """fn(module, workdir) on identical fresh dirs; returns per-module (result, files, logs)."""
    res = []
    for mod in (old, new):
        d = tmp_path / mod.__name__
        d.mkdir()
        if content is not None:
            data = content if isinstance(content, bytes) else content.encode("utf-8")
            (d / "rec.pdbqt").write_bytes(data)
        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            r = _outcome(fn, mod, d)
        files = {p.name: p.read_bytes() for p in sorted(d.iterdir())}
        r = tuple(str(x).replace(str(d), "<P>") for x in r)  # paths differ per module
        res.append((r, files, _logs(caplog, d)))
    return res


def _seeded_contents():
    for seed in range(12):
        yield _receptor(random.Random(seed), short=seed % 6 == 5)
    yield _receptor(random.Random(99), junk=False)
    yield ""
    yield "REMARK only\n"
    yield _receptor(random.Random(5)).replace("\n", "\r\n")


KEYS = [["A1"], ["A1", "B2", "C3"], ["a3", "A03", "A3"], ["A45"], ["A1", "A1"], ["bad"],
        ["A45X", "A1"], ["", " A2 ", "B 7"], ["AB5"], ["Z9"], ["A1", "bad", "B2", "zz"],
        ["A3", "C4", "B5", "A6", "B7", "C8", "A9", "B10", "C11", "A12"]]


def _fresh(tmp_path, name):
    d = tmp_path / name
    d.mkdir()
    return d


@pytest.mark.parametrize("keys", KEYS)
def test_build_and_remove_match(tmp_path, caplog, keys):
    kinds = set()
    for i, content in enumerate(_seeded_contents()):
        sub = _fresh(tmp_path, str(i))
        b = _both(sub, caplog, lambda m, d: m.build_flexible_residue_pdbqt(
            str(d / "rec.pdbqt"), keys, str(d)), content)
        assert b[0] == b[1], (i, keys)
        kinds.add(b[0][0][0] + str(bool(b[0][0][1:])))
        r = _both(_fresh(sub, "r"), caplog, lambda m, d: m._remove_residues_from_pdbqt(
            str(d / "rec.pdbqt"), keys, str(d / "out.pdbqt")), content)
        assert r[0] == r[1], (i, keys)


def test_missing_receptor(tmp_path, caplog):
    for n, keys in enumerate((["A1"], ["bad"], ["bad", "A1"], [])):
        b = _both(_fresh(tmp_path, str(n)), caplog, lambda m, d: m.build_flexible_residue_pdbqt(
            str(d / "nope.pdbqt"), keys, str(d)))
        assert b[0] == b[1]
    b = _both(_fresh(tmp_path, "rm"), caplog, lambda m, d: m._remove_residues_from_pdbqt(
        str(d / "nope"), ["A1"], str(d / "o")))
    assert b[0] == b[1]


def test_malformed_records_raise_at_same_point(tmp_path, caplog):
    good = _line(1, "CA", 1) + "\n" + _line(2, "CB", 1, xyz=(1.5, 0, 0)) + "\n"
    bad = _line(3, "CA", 2).replace("   0.000", "   x.xxx", 1) + "\n"
    short = "ATOM  short\n"
    tail = _line(4, "CB", 2) + "\n"
    errors = set()
    for n, content in enumerate([good + bad + tail, good + bad + short, good + short + bad,
                                 short + good, good + short]):
        for m, keys in enumerate((["A1", "A2"], ["A2", "A1"], ["A1"], ["bad", "A2"])):
            b = _both(_fresh(tmp_path, f"{n}_{m}"), caplog, lambda mod, d: mod.build_flexible_residue_pdbqt(
                str(d / "rec.pdbqt"), keys, str(d)), content)
            assert b[0] == b[1], (n, keys)
            errors.add(b[0][0][1])
    assert {"ValueError", "IndexError"} <= errors


def test_residue_atoms_match(tmp_path, caplog):
    for i, content in enumerate(_seeded_contents()):
        for key in ["A1", "A3", "b2", "C09", "bad", "A45", "Z1", "AB1"]:
            sub = tmp_path / f"{i}{key}"
            sub.mkdir()
            b = _both(sub, caplog, lambda m, d: m._residue_atoms_from_pdbqt(str(d / "rec.pdbqt"), key),
                      content)
            assert b[0] == b[1]


def test_detect_matches(tmp_path, caplog):
    for i, content in enumerate(_seeded_contents()):
        for center in [(0, 0, 0), (5.5, 1.0, 1.0), (50, 50, 50)]:
            for radius, mx in [(8.0, 10), (3.0, 2), (100.0, 0), (100.0, -1), (0.0, 10), (100, 3)]:
                sub = tmp_path / f"{i}{center}{radius}{mx}"
                sub.mkdir()
                b = _both(sub, caplog, lambda m, d: m.detect_flexible_residues(
                    str(d / "rec.pdbqt"), center, radius, mx), content)
                assert b[0] == b[1]


def test_detect_edge_inputs(tmp_path, caplog):
    for args in [("nope", (0, 0, 0)), (None, (0, 0, 0))]:
        o, n = (_outcome(m.detect_flexible_residues, *args) for m in (old, new))
        assert o == n
    p = tmp_path / "r.pdbqt"
    p.write_text(_receptor(random.Random(1)))
    for bad_center in [(0, 0), None, "abc", (0, 0, 0, 0)]:
        assert _outcome(old.detect_flexible_residues, str(p), bad_center) == \
               _outcome(new.detect_flexible_residues, str(p), bad_center)
    p.write_bytes(b"ATOM \xff\xfe\n")
    assert _outcome(old.detect_flexible_residues, str(p), (0, 0, 0)) == \
           _outcome(new.detect_flexible_residues, str(p), (0, 0, 0))


def _fuzz_atoms(rng):
    n = rng.randint(1, 18)
    serials = [rng.randint(1, 30) for _ in range(n)] if rng.random() < .3 else rng.sample(range(1, 60), n)
    atoms = []
    for s in serials:
        name = rng.choice(NAMES)
        typ = rng.choice(TYPES)
        atoms.append({"serial": s, "name": name, "atom_type": typ,
                      "element": rng.choice([old._pdbqt_atom_element(typ)] * 4 + ["Q", ""]),
                      "coords": tuple(round(rng.uniform(0, 4), rng.choice([1, 3])) for _ in range(3)),
                      "line": f"L{s}-{name}\n"})
    if rng.random() < .85 and not any(a["name"] == "CA" for a in atoms):
        atoms[0]["name"] = "CA"
    return atoms


@pytest.mark.parametrize("tol", [0.45, 0.0, 1.5])
def test_block_fuzz(caplog, monkeypatch, tol):
    monkeypatch.setattr(old, "_BOND_TOLERANCE", tol)
    monkeypatch.setattr(new, "_BOND_TOLERANCE", tol)
    rng = random.Random(3)
    built = 0
    for _ in range(600):
        atoms = _fuzz_atoms(rng)
        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            o = _outcome(old._build_flex_residue_block, atoms)
            lo = _logs(caplog)
            caplog.clear()
            n = _outcome(new._build_flex_residue_block, atoms)
            ln = _logs(caplog)
        assert (o, lo) == (n, ln), atoms
        built += bool(o[1])
    assert built > 50, "fuzz must exercise real trees"


def test_block_bond_distance_boundary():
    """Atoms placed exactly at and just beyond the bonding cutoff."""
    cutoff = 0.76 + 0.76 + 0.45
    for d in (cutoff - 1e-9, cutoff, cutoff + 1e-9, 1.97, 1.969, 1.971):
        atoms = [{"serial": 1, "name": "CA", "atom_type": "C", "element": "C",
                  "coords": (0.0, 0.0, 0.0), "line": "CA\n"},
                 {"serial": 2, "name": "CB", "atom_type": "C", "element": "C",
                  "coords": (d, 0.0, 0.0), "line": "CB\n"}]
        assert old._build_flex_residue_block(atoms) == new._build_flex_residue_block(atoms)


def test_block_chain_and_branches():
    def a(s, n, x):
        return {"serial": s, "name": n, "atom_type": "C", "element": "C",
                "coords": (x, 0.0, 0.0), "line": f"{n}\n"}
    atoms = [a(1, "N", -1.5), a(2, "CA", 0.0), a(3, "CB", 1.5), a(4, "CG", 3.0)]
    assert new._build_flex_residue_block(atoms) == [
        "BEGIN_RES\n", "ROOT\n", "N\n", "CA\n", "ENDROOT\n", "BRANCH 2 3\n", "CB\n",
        "BRANCH 3 4\n", "CG\n", "ENDBRANCH 3 4\n", "ENDBRANCH 2 3\n", "END_RES\n"]


def test_element_and_key_helpers():
    for t in TYPES + ["", "c", "ca", "Na", "hd", "Oa", "a", "Br", "k", "?", "zn"]:
        assert old._pdbqt_atom_element(t) == new._pdbqt_atom_element(t), t
    for k in ["A45", " b12 ", "AB7", "45", "A", "A4 5", "a045", "A45\n", "١", "A١٢", ""]:
        assert old._parse_residue_key(k) == new._parse_residue_key(k), k
    for x, y in [("45", "45"), ("045", "45"), ("45A", "45"), ("", "1"), ("-1", "1"), ("1", "01")]:
        assert old._resnum_matches(x, y) == new._resnum_matches(x, y)


def test_utf8_header_fix(tmp_path):
    """Fixed: files are written as UTF-8 regardless of the locale codec."""
    p = tmp_path / "rec.pdbqt"
    p.write_text(_line(1, "CA", 1) + "\n" + _line(2, "CB", 1, xyz=(1.5, 0, 0)) + "\n", encoding="utf-8")
    out = new.build_flexible_residue_pdbqt(str(p), ["A1", "é"], str(tmp_path))
    assert open(out, "rb").read().startswith("REMARK flexible residues: A1, é\n".encode("utf-8"))


def test_superscript_resnum_only_matters_for_wanted_chains(tmp_path, caplog):
    """int('\u00b2') raises; it must be reached only for a chain the keys name."""
    content = (_line(1, "CA", "\u00b2", "B") + "\n" + _line(2, "CA", 1) + "\n"
               + _line(3, "CB", 1, xyz=(1.5, 0, 0)) + "\n")
    for n, keys in enumerate((["A1"], ["B1"], ["A1", "B1"], ["B1", "A1"])):
        b = _both(_fresh(tmp_path, f"b{n}"), caplog, lambda m, d: m.build_flexible_residue_pdbqt(
            str(d / "rec.pdbqt"), keys, str(d)), content)
        r = _both(_fresh(tmp_path, f"r{n}"), caplog, lambda m, d: m._remove_residues_from_pdbqt(
            str(d / "rec.pdbqt"), keys, str(d / "o")), content)
        assert b[0] == b[1] and r[0] == r[1]


@pytest.fixture(autouse=True)
def _logging_enabled():
    # test_e2e disables logging process-wide; without this the log assertions here go vacuous
    prev = logging.root.manager.disable
    logging.disable(logging.NOTSET)
    yield
    logging.disable(prev)
