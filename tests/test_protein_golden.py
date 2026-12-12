"""Pins the rewritten protein.py against the frozen pre-rewrite copy.

Both versions run the same inputs in separate output dirs; return values,
written files (byte-for-byte), log messages and subprocess argv must match.
"""
import itertools
import logging
import os
import re
import shutil

import pytest

import protein_reference as old
import runner
from vspipeline import protein as new
from tests.test_pocket import _het


def _atom(i, chain, x, y, z, name="C", res="ALA", resnum=1, rec="ATOM  "):
    return (f"{rec}{i:5d} {name:<4s} {res:3s} {chain}{resnum:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C")


def _pdb_lines():
    lines = [_atom(i + 1, "A" if i < 60 else "B", i * 0.5, 2.0 - i, i % 7)
             for i in range(120)]
    lines.insert(60, "TER")
    lines += [_het("ZN", "ZN", "A", "200", 1.0, 2.0, 3.0, element="ZN", serial=500),
              _het("O", "HOH", "B", "201", 4.0, 5.0, 6.0, serial=501),
              "REMARK ü non-ascii", "END"]
    # blank chain column and a short ATOM line
    lines.append(_atom(900, " ", 9.0, 9.0, 9.0))
    lines.append("ATOM      1")
    lines.append("ATOM" + " " * 17)   # 21 chars: chain column missing, line[21] is the newline
    lines.append("ATOM" + " " * 16)   # 20 chars: too short to have a chain
    return lines


def _write_pocket(path, pts):
    with open(path, "w") as f:
        for i, (x, y, z) in enumerate(pts):
            f.write(_atom(i + 1, "A", x, y, z) + "\n")


def _fake_run_factory(calls, fpocket_mode="ok", charges=True):
    def fake_run(cmd, *a, **k):
        calls.append([str(c) for c in cmd])
        if cmd[0] == runner.OBABEL:
            src = cmd[cmd.index("-ipdb") + 1]
            out = cmd[cmd.index("-O") + 1]
            with open(out, "w") as f:
                for n, line in enumerate(open(src)):
                    if line.startswith(("ATOM", "HETATM")):
                        q = "+0.100" if charges else "+0.000"
                        f.write(f"{line[:30]}{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00    {q} C \n")
            return
        if cmd[0] == "fpocket":
            if fpocket_mode == "fail":
                raise RuntimeError("fpocket missing")
            if fpocket_mode == "nodir":
                return
            target = cmd[2]
            root = target.replace(".pdb", "_out")
            os.makedirs(os.path.join(root, "pockets"), exist_ok=True)
            for n, pts in ((1, [(0, 0, 0), (4, 5, 6)]), (2, [(1, 1, 1), (3, 9, 2)]),
                           (3, [(5, 5, 5), (6, 6, 8)]), (10, [(2, 2, 2), (9, 9, 9)]),
                           (5, [(7, 7, 7), (8, 8, 9)])):
                _write_pocket(os.path.join(root, "pockets", f"pocket{n}_atm.pdb"), pts)
            if fpocket_mode == "badpocket":
                open(os.path.join(root, "pockets", "pocket11_atm.pdb"), "w").write("REMARK\n")
                open(os.path.join(root, "pockets", "pocket_x.pdb"), "w").write("x")
            stem = os.path.basename(target)[:-4]
            with open(os.path.join(root, f"{stem}_info.txt"), "w") as f:
                f.write("Header : x\nPocket 1 :\n\tScore : 0.0\n\tDruggability Score : 0.5\n"
                        "\tVolume : 100.5\n\tBad : n/a\nPocket 2 :\n\tScore :  0.4 x\n"
                        "\tDruggability Score : 0.12\n\tVolume : 50\nPocket 3 :\n"
                        "\tScore : 0.4\n\tDruggability Score : 0.15\n\tVolume : 50\n"
                        "Pocket 5 :\n\tDruggability Score : 0.9\n"
                        "Pocket 10 :\n\tScore : 0.9\n\tDruggability Score : 0.0\n")
    return fake_run


@pytest.fixture
def harness(tmp_path, monkeypatch, caplog):
    caplog.set_level(logging.DEBUG)
    counter = itertools.count()

    def go(fn, **fake):
        """fn(mod, prep) -> value; returns (value|exception repr, files, logs, argv)."""
        results = []
        for tag, mod in (("old", old), ("new", new)):
            d = tmp_path / f"{tag}{next(counter)}"
            d.mkdir()
            pdb = d / "in.pdb"
            pdb.write_text("\n".join(_pdb_lines()) + "\n", encoding="utf-8")
            calls = []
            monkeypatch.setattr(runner, "run", _fake_run_factory(calls, **fake))
            caplog.clear()
            prep = mod.ProteinPreparation(str(pdb), str(d))
            try:
                val = fn(mod, prep)
            except Exception as e:  # compared by type and message
                val = (type(e).__name__, str(e))
            files = {os.path.relpath(os.path.join(r, f), d): open(os.path.join(r, f), "rb").read()
                     for r, _, fs in os.walk(d) for f in fs}
            norm = lambda s: s.replace(str(d), "<D>")
            files = {k: v.replace(str(d).encode(), b"<D>") for k, v in files.items()}
            logs = [norm(r.getMessage()) for r in caplog.records]
            results.append((repr(val).replace(str(d), "<D>"), files, logs,
                            [[norm(c) for c in cmd] for cmd in calls]))
        assert results[0] == results[1]
        return results[1]
    return go


def test_validate_variants(harness, tmp_path):
    out = harness(lambda m, p: p.validate())
    assert any("validated: 124" in l for l in out[2])
    harness(lambda m, p: (open(p.pdb_file, "w").write("ATOM\n"), p.validate()))
    harness(lambda m, p: (os.remove(p.pdb_file), p.validate()))


def test_select_chain(harness):
    harness(lambda m, p: p.select_chain())


@pytest.mark.parametrize("chain", ["A", "B", "A,B", "all", "Z"])
@pytest.mark.parametrize("keep", [False, True])
def test_prepare_receptor(harness, chain, keep):
    out = harness(lambda m, p: p.prepare_receptor(chain, keep_hetero=keep))
    if chain == "A":
        assert not keep or b"HETATM" in out[1]["protein_clean.pdb"]


def test_prepare_receptor_zero_charges(harness):
    harness(lambda m, p: p.prepare_receptor("A"), charges=False)


@pytest.mark.parametrize("pad", [6.0, 0.0, 20.5])
def test_centroid_grid_and_alias(harness, pad):
    out = harness(lambda m, p: (p.centroid_grid(pad), p._protein_centroid_grid(pad)))
    harness(lambda m, p: (p.prepare_receptor("A"), p.centroid_grid(pad)))
    harness(lambda m, p: (os.remove(p.pdb_file), p.centroid_grid(pad)))
    harness(lambda m, p: (open(p.pdb_file, "w").write("REMARK\n"), p.centroid_grid(pad)))
    assert out[0]


@pytest.mark.parametrize("mode", ["ok", "fail", "nodir", "badpocket"])
@pytest.mark.parametrize("spec", [None, "auto", "2", "2,1", "3 1", "1,1", "2,1,2", "7", "x", ",", ""])
def test_detect_pocket(harness, mode, spec):
    out = harness(lambda m, p: (p.prepare_receptor("A"), p.detect_pocket(spec, 4.5))[1],
                  fpocket_mode=mode)
    if mode == "ok" and spec in (None, "auto"):
        assert "pocket_summary.csv" in out[1]


def test_detect_pocket_without_clean_copy(harness):
    harness(lambda m, p: p.detect_pocket(None))


def test_frame_offset_and_write_grid(harness):
    def scenario(m, p):
        p.prepare_receptor("A", keep_hetero=True)
        p.rebuild_receptor_keep_hetatm([("A", "200", "ZN")])
        p.write_grid(1.5, -2.0, 0.0, 24.0, 30.25, 0.1)
        return p.frame_offset(), p.write_frame_offset()
    out = harness(scenario)
    assert "grid.conf" in out[1] and "grid_box.pml" in out[1] and "frame_offset.txt" in out[1]


def test_write_grid_variants(harness):
    for args in ((0, 0, 0, 24, 24, 24), (1e-7, 1e22, -0.0, 24.0, 1 / 3, 7)):
        harness(lambda m, p: p.write_grid(*args))
    harness(lambda m, p: (os.remove(p.pdb_file), p.write_grid(0, 0, 0, 1, 1, 1)))
    harness(lambda m, p: p.write_grid_box_script(0, 0, 0, 1, 1, 1))


def test_rebuild_errors(harness):
    harness(lambda m, p: p.rebuild_receptor_keep_hetatm([("A", "200", "ZN")]))
    harness(lambda m, p: (p.prepare_receptor("A", keep_hetero=True),
                          p.rebuild_receptor_keep_hetatm([("Q", "1", "NOPE")])))
    harness(lambda m, p: (p.prepare_receptor("B", keep_hetero=True),
                          p.rebuild_receptor_keep_hetatm([("B", "201", "HOH")])))


def test_parse_fpocket_info_missing_and_empty(harness, tmp_path):
    for content in (None, "", "Score : 1\nPocket 1 :\n Score : 1\n"):
        def f(m, p, c=content):
            path = os.path.join(p.outdir, "i.txt")
            if c is not None:
                open(path, "w").write(c)
            return p._parse_fpocket_info(path)
        harness(f)


def test_pocket_summary_unwritable(harness):
    harness(lambda m, p: p._write_pocket_summary(
        [{"number": 2, "file": "b"}, {"number": 1, "file": "a", "score": 0.0,
                                       "druggability_score": 0.0, "volume": 0.0}]))
    harness(lambda m, p: (setattr(p, "pocket_summary_file", "/nonexistent/x.csv"),
                          p._write_pocket_summary([{"number": 1, "file": "a"}])))


def test_every_write_open_is_utf8(tmp_path, monkeypatch):
    import builtins
    real, seen = builtins.open, []

    def spy(file, mode="r", *a, **k):
        if set(mode) & set("wa"):
            seen.append((os.path.basename(str(file)), k.get("encoding")))
        return real(file, mode, *a, **k)

    pdb = tmp_path / "in.pdb"
    pdb.write_text("\n".join(_pdb_lines()) + "\n")
    monkeypatch.setattr(runner, "run", _fake_run_factory([]))
    p = new.ProteinPreparation(str(pdb), str(tmp_path))
    monkeypatch.setattr(builtins, "open", spy)
    p.prepare_receptor("A", keep_hetero=True)
    p.detect_pocket()
    p.write_grid(0, 0, 0, 24, 24, 24)
    # fake obabel/fpocket writes are the test's own; ours are the named outputs
    ours = {"protein_clean.pdb", "pocket_summary.csv", "grid.conf",
            "grid_box.pml", "frame_offset.txt"}
    mine = [s for s in seen if s[0] in ours]
    assert {n for n, _ in mine} == ours
    assert all(enc == "utf-8" for _, enc in mine)
