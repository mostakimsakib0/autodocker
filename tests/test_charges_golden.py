"""Pins the rewritten charges.py against the frozen pre-rewrite copy."""
import logging
import random

import pytest

import charges_reference as old
import runner
from vspipeline import charges as new


def _outcome(fn, *a, **k):
    try:
        return ("ok", fn(*a, **k))
    except BaseException as e:
        return ("err", type(e).__name__, str(e))


def _logs(caplog):
    return [(r.levelname, r.getMessage()) for r in caplog.records]


def _atom(charge, typ, rec="ATOM  ", name="C", tail=True):
    line = f"{rec}{1:5d}  {name:<3s} ALA A   1    {1.0:8.3f}{2.0:8.3f}{3.0:8.3f}{0.0:6.2f}{0.0:6.2f}    {charge:6.3f} {typ:<2s}"
    return line


def _random_line(rng):
    rec = rng.choice(["ATOM  ", "HETATM", "REMARK", "ROOT", "  BRANCH 1 2", "TER", "ENDROOT",
                      "ENDMDL", "TORSDOF 3", "", "   ", "MODEL 1", "ünï"])
    body = "".join(rng.choice("0123456789. -+ABCNOSHDP") for _ in range(rng.randint(0, 90)))
    return rec + body


CHARGE_LINES = [
    _atom(0.0, "C"), _atom(0.0, "N"), _atom(0.0, "OA"), _atom(0.0, "HD"), _atom(0.0, "P"),
    _atom(0.0, "SA"), _atom(0.0, "Cl"), _atom(-0.12, "N"), _atom(0.0, "N", rec="HETATM"),
    _atom(0.0, "N")[:77], _atom(0.0, "N")[:78], _atom(0.0, "N")[:79], _atom(0.0, "N")[:80],
    _atom(0.0, "OA") + "  trailing", _atom(0.0, "OA")[:70] + "  x.xx " + "N",
    _atom(0.0, "OA")[:70] + "   nan " + "N", _atom(0.0, "OA")[:70] + "-0.000 NA",
    _atom(0.0, "N")[:70], "ATOM", "REMARK 0.5", "ROOT", "TER", "",
    _atom(0.0, "N").replace("ALA", "ÄLA"),
]


def _both(tmp_path, caplog, content, call, newline="\n", mode="w"):
    """Run `call(module, path)` on identical copies; return (results, file bytes, logs)."""
    out = []
    for mod in (old, new):
        p = tmp_path / f"{mod.__name__}.pdbqt"
        if content is not None:
            p.write_bytes(content if isinstance(content, bytes)
                          else content.encode("utf-8"))
        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            r = _outcome(call, mod, str(p))
        r = r[:2] + (tuple(x.replace(str(p), "<P>") for x in r[2:]),) if r[0] == "err" else r
        logs = [(lv, m.replace(str(p), "<P>").replace(p.name, "<N>")) for lv, m in _logs(caplog)]
        out.append((r, p.read_bytes() if p.exists() else None, logs))
    return out


@pytest.mark.parametrize("line", CHARGE_LINES)
def test_extract_charge(line):
    assert repr(old._extract_pdbqt_charge(line)) == repr(new._extract_pdbqt_charge(line))


def test_extract_charge_fuzz():
    rng = random.Random(1)
    for _ in range(500):
        line = _random_line(rng)
        assert repr(old._extract_pdbqt_charge(line)) == repr(new._extract_pdbqt_charge(line))


def _files():
    rng = random.Random(7)
    yield "\n".join(CHARGE_LINES) + "\n"
    yield "\n".join(CHARGE_LINES)  # no trailing newline
    yield "\r\n".join(CHARGE_LINES) + "\r\n"
    yield ""
    yield "\n"
    for _ in range(40):
        yield "\n".join(_random_line(rng) for _ in range(rng.randint(1, 15))) + rng.choice(["", "\n"])
    for line in CHARGE_LINES:
        yield line
    yield b"\xff\xfe bad bytes\nATOM x 1.0\n"


FUNCS = {
    "ensure": lambda m, p: m._ensure_pdbqt_has_charges(p),
    "has_atoms": lambda m, p: m._pdbqt_has_atoms(p),
    "sanitize": lambda m, p: m._sanitize_receptor_pdbqt(p),
    "simple": lambda m, p: m._assign_simple_charges(p),
}


@pytest.mark.parametrize("fn", FUNCS)
def test_file_functions_match(tmp_path, caplog, fn):
    for content in _files():
        o, n = _both(tmp_path, caplog, content, FUNCS[fn])
        assert o == n, content


@pytest.mark.parametrize("fn", FUNCS)
def test_missing_file(tmp_path, caplog, fn):
    o, n = _both(tmp_path, caplog, None, FUNCS[fn])
    assert o == n


def test_utf8_fix_under_ascii_locale(tmp_path):
    """Fixed: under an ASCII locale the old code failed on non-ASCII text in a receptor/ligand PDBQT."""
    import os
    import subprocess
    import sys
    code = ("import sys; sys.path[:0] = sys.argv[1:3]\n"
            "import runner, {mod} as m\n"
            "m.{fn}(sys.argv[3])\n")
    env = {**os.environ, "LC_ALL": "C", "PYTHONUTF8": "0", "PYTHONCOERCECLOCALE": "0"}
    heads = {"_sanitize_receptor_pdbqt": "HEADER caf\u00e9\nROOT\n",
             "_assign_simple_charges": _atom(0.0, "OA").replace("ALA", "\u00c4LA") + "\n"}
    for fn, text in heads.items():
        outs = {}
        for name, mod in (("old", "charges_reference"), ("new", "vspipeline.charges")):
            p = tmp_path / f"{fn}_{name}.pdbqt"
            p.write_bytes(text.encode("utf-8"))
            r = subprocess.run(
                [sys.executable, "-c", code.format(mod=mod, fn=fn), os.path.dirname(__file__),
                 os.path.join(os.path.dirname(__file__), "..", "autodocker"), str(p)],
                env=env, capture_output=True, text=True)
            outs[name] = (r, p.read_bytes())
        # old fails or silently skips (the helper swallows the error); new rewrites the file
        assert outs["old"][1] == text.encode("utf-8")
        assert outs["new"][1] != text.encode("utf-8"), fn
        assert outs["new"][1].decode("utf-8")


def test_simple_charges_changes_file(tmp_path):
    p = tmp_path / "s.pdbqt"
    p.write_text(_atom(0.0, "OA") + "\n")
    new._assign_simple_charges(str(p))
    assert p.read_text() == _atom(0.0, "OA")[:70] + " -0.700" + _atom(0.0, "OA")[77:] + "\n"


@pytest.mark.parametrize("source", ["a.sdf", "a.pdb", "x"])
@pytest.mark.parametrize("scenario", ["good", "zero", "raise", "missing"])
def test_fix_charges(tmp_path, caplog, monkeypatch, source, scenario):
    results = []
    for mod in (old, new):
        calls = []
        p = tmp_path / "t.pdbqt"
        p.unlink(missing_ok=True)

        def fake_run(cmd, capture=False, **kw):
            calls.append((list(cmd), capture, kw))
            if scenario == "raise":
                raise RuntimeError("obabel died")
            if scenario != "missing":
                p.write_text(_atom(-0.2 if scenario == "good" else 0.0, "C") + "\n")

        monkeypatch.setattr(runner, "run", fake_run)
        monkeypatch.setattr(runner, "OBABEL", "/opt/obabel")
        caplog.clear()
        r = _outcome(mod._fix_pdbqt_charges, str(p), source)
        results.append((calls,
                        (r[0], r[1:2] if r[0] == "err" else None),
                        _logs(caplog)))
    assert results[0] == results[1]
    assert results[0][0], "obabel was invoked"


def test_fix_charges_none_source(tmp_path, caplog, monkeypatch):
    monkeypatch.setattr(runner, "run", lambda *a, **k: None)
    res = []
    for mod in (old, new):
        caplog.clear()
        res.append((_outcome(mod._fix_pdbqt_charges, str(tmp_path / "x"), None)[:2],
                    [m for _, m in _logs(caplog) if "None" in m]))
    assert res[0] == res[1]


@pytest.fixture(autouse=True)
def _logging_enabled():
    # test_e2e disables logging process-wide; without this the log assertions here go vacuous
    prev = logging.root.manager.disable
    logging.disable(logging.NOTSET)
    yield
    logging.disable(prev)
