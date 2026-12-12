"""Pins the rewritten docking.py against the frozen pre-rewrite copy.

Same inputs go through both modules; return values, written files (byte for
byte), log records and the argv handed to runner.run must be identical. The
only approved difference (stderr=None from runner.run) is asserted separately.
"""
import json
import os
import random
import re
import subprocess

import pytest

import docking_reference as old
import runner
from vspipeline import docking as new

ATOM = ("ATOM  {i:5d}  C1  LIG L   1    {x:8.3f}{y:8.3f}{z:8.3f}"
        "  1.00  0.00    {q:6.3f} C\n")
TABLE = ("mode |   affinity | dist from best mode\n"
         "     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n"
         "-----+------------+----------+----------\n"
         "   1       -8.40      0.000      0.000\n"
         "   2       -7.90      1.200      2.100\n"
         "   3       -7.10      2.500      4.000\n")
POSES = "".join(f"MODEL {m}\n" + ATOM.format(i=1, x=m, y=0, z=0, q=0.1)
                + ATOM.format(i=2, x=m, y=1, z=0, q=0.2) + "ENDMDL\n" for m in (1, 2, 3))
GRID = "center_x=1.0\ncenter_y=2.0\ncenter_z=3.0\nsize_x=20\nsize_y=20.5\nsize_z=20\n"


def both(fn, *args, **kw):
    out = []
    for mod in (old, new):
        try:
            out.append(("ok", getattr(mod, fn)(*args, **kw)))
        except Exception as e:
            out.append(("err", type(e), str(e)))
    return out


def same(fn, *args, **kw):
    a, b = both(fn, *args, **kw)
    assert repr(a) == repr(b)  # repr so NaN results compare equal
    return a


@pytest.fixture(autouse=True)
def fresh(monkeypatch):
    for mod in (old, new):
        for c in (mod._VINA_THREADS_CACHE, mod._VINA_TYPE_CACHE, mod._GRID_CACHE,
                  mod._RECEPTOR_CACHE):
            c.clear()
    monkeypatch.setattr(runner, "VINA_PRIMARY", "/fake/qvina2")
    monkeypatch.setattr(runner, "VINA_FALLBACK", "/fake/vina")
    monkeypatch.setattr(runner, "_vina_supports_threads", lambda p: "vina" in p)


def test_text_parsers_agree_on_random_output():
    rng = random.Random(7)
    toks = ["1", "2", "x", "-8.4", "0.0", "nan", "inf", "²", "3.2", "-", "1.6", "abc", "٣"]
    texts = ["", TABLE, "REMARK VINA RESULT:  -7.5  0 0\n", "REMARK VINA RESULT: -\n",
             "REMARK VINA RESULT: 0.0 0 0\n", "1 -3\n", "1 nan\n2 -3\n", "0 0.0 0 0\n"]
    for _ in range(300):
        texts.append("\n".join(" ".join(rng.choice(toks) for _ in range(rng.randint(0, 5)))
                               for _ in range(rng.randint(0, 6))))
    for t in texts:
        same("_extract_score", t)
        same("_parse_vina_modes", t)
        same("_calculate_protocol_simscore", old._parse_vina_modes(t))


def test_protocol_simscore_boundaries_and_zero():
    mk = lambda m, lb, ub: {"mode": m, "affinity": -1.0, "rmsd_lb": lb, "rmsd_ub": ub}
    for modes in ([], [mk(1, 0, 0)], [mk(1, 0, 0), mk(2, 1.6, 3.2)],
                  [mk(2, 1.59, 3.19), mk(3, 0.0, 0.0)], [mk(2, 0.0, 9.0)]):
        same("_calculate_protocol_simscore", modes)
    assert new._calculate_protocol_simscore([mk(1, 0, 0), mk(2, 0.0, 0.0)]) == (1.0, 1.0, 1.0)


def test_rmsd_matches_including_mismatch():
    rng = random.Random(3)
    for n1, n2 in [(0, 0), (1, 1), (5, 5), (5, 4), (0, 3), (40, 40)]:
        c1 = [tuple(rng.uniform(-9, 9) for _ in range(3)) for _ in range(n1)]
        c2 = [tuple(rng.uniform(-9, 9) for _ in range(3)) for _ in range(n2)]
        if n1 == n2 == 0:
            with pytest.raises(ZeroDivisionError):
                new._calculate_rmsd(c1, c2)
            continue
        assert new._calculate_rmsd(c1, c2) == old._calculate_rmsd(c1, c2)
    assert new._calculate_rmsd([(0, 0, 0)], [(0, 0, 0), (1, 1, 1)]) == 999.0


def _write(path, text):
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return str(path)


def test_coordinate_simscore_and_metrics_agree(tmp_path):
    rng = random.Random(11)
    files = ["", "REMARK x\n", POSES, POSES.replace("ENDMDL", "") ,
             "ATOM  bad\nMODEL 1\nENDMDL\n", "ENDMDL\nENDMDL\n",
             ATOM.format(i=1, x=0, y=0, z=0, q=0) + "ENDMDL\nENDMDL\n"]
    for k in range(40):  # random pose sets, some with a mismatched atom count
        body = ""
        for m in range(rng.randint(1, 6)):
            n = rng.choice([3, 3, 3, 4])
            body += "MODEL %d\n" % m + "".join(
                ATOM.format(i=i, x=rng.uniform(0, 3), y=rng.uniform(0, 3), z=0, q=0.1)
                for i in range(n)) + "ENDMDL\n"
        files.append(body)
    for k, text in enumerate(files):
        p = _write(tmp_path / f"p{k}.pdbqt", text)
        same("_calculate_coordinate_simscore", p)
        for vo in ("", TABLE, "junk"):
            for exp in (None, 0, 9, 2):
                same("_calculate_metrics", p, p, vo, expected_modes=exp)
    same("_calculate_metrics", "l", str(tmp_path / "missing"), "", expected_modes=9)
    same("_calculate_coordinate_simscore", str(tmp_path / "missing"))


GRIDS = [GRID, GRID.replace("size_x=20", "size_x=80"), GRID.replace("size_y=20.5", "size_y=80.5"),
         GRID.replace("size_x=20", "size_x=-1"), "", "# c\ncenter_x = 1\nCENTER_Y=2\ncenter_z=3\nsize_x=1\nsize_y=2\nsize_z=3\n",
         GRID.replace("size_x=20", "size_x=0"), GRID.replace("size_z=20", "size_z=81"),
         GRID.replace("size_z=20", "size_z=80"), GRID.replace("size_y=20.5\n", ""),
         GRID.replace("size_y=20.5", "size_y=abc"), GRID + "center_x=0.0\n",
         GRID.replace("center_x=1.0", "center_x=0.0")]


def test_grid_config_agrees(tmp_path):
    for k, g in enumerate(GRIDS):
        p = _write(tmp_path / f"g{k}.conf", g)
        a = same("_parse_grid_config", p)
        same("_parse_grid_config", p)  # cached path
    same("_parse_grid_config", str(tmp_path / "nope.conf"))
    # 0.0 is a real centre and must survive
    assert new._parse_grid_config(str(tmp_path / "g12.conf"))["center_x"] == 0.0


def test_grid_cache_refreshes_on_mtime(tmp_path):
    p = tmp_path / "g.conf"
    p.write_text(GRID)
    assert new._parse_grid_config(str(p))["size_x"] == 20.0
    p.write_text(GRID.replace("size_x=20", "size_x=30"))
    os.utime(p, (1, 1))
    assert new._parse_grid_config(str(p))["size_x"] == 30.0


@pytest.mark.parametrize("v", ["1,2,3", " 1 , 2.5,-3", "1,2", "1,2,3,4", "a,b,c", "1,nan,3",
                               "", "inf,0,0", "0,0,0"])
def test_grid_triplet(v):
    same("_parse_grid_triplet", v, "grid-center")


@pytest.mark.parametrize("path,flex,params,cfg", [
    ("/x/qvina2", None, {}, {"center_x": 0.0}),
    ("/x/vina", None, {}, {k: 1.0 for k in new._GRID_KEYS}),
    ("/x/vina", "flex.pdbqt", {"threads": 4, "seed": 0, "exhaustiveness": 16}, {"size_z": 2}),
    ("/x/qvina2", "flex.pdbqt", {"threads": 4}, {"center_x": 1}),
    ("/x/other", None, {"threads": 2}, {}),
    ("/x/vina", "", {"threads": 0, "energy_range": 0.0}, {"size_y": 0.0}),
])
@pytest.mark.parametrize("grid_file", [None, "g.conf"])
def test_build_command_agrees(caplog, path, flex, params, cfg, grid_file):
    caplog.set_level("DEBUG")
    same("_build_vina_command", path, "r", "l", "o", cfg, params, grid_file, flex)


def test_detect_type_and_threads_probe(monkeypatch):
    class R:
        def __init__(s, o, e): s.stdout, s.stderr = o, e
    helps = {"/a/x": ("QuickVina-GPU", ""), "/a/y": ("", "AutoDock Vina 1.2"),
             "/a/qvina": ("nothing", ""), "/a/z": (None, None)}
    calls = []

    def fake(cmd, **kw):
        calls.append(cmd)
        if cmd[0] == "/a/boom":
            raise OSError("no")
        return R(*helps[cmd[0]])
    monkeypatch.setattr(subprocess, "run", fake)
    for p in list(helps) + ["/a/boom", "/a/quickvina_x"]:
        for _ in range(2):
            same("_detect_vina_type", p)
            same("_vina_supports_threads", p)
    # each probe is issued once by the reference and once by the rewrite
    assert calls.count(["/a/x", "--help_advanced"]) == 2 and calls.count(["/a/x", "--help"]) == 4


def _lig(tmp, name="lig"):
    return _write(tmp / f"{name}.pdbqt",
                  ATOM.format(i=1, x=0, y=0, z=0, q=0.12) * 3)


class Rec:
    def __init__(self, script):
        self.script, self.cmds = script, []

    def __call__(self, cmd, capture=False, **kw):
        self.cmds.append(list(cmd))
        return self.script(cmd)


def _ok(stdout=TABLE, stderr="", poses=POSES):
    def f(cmd):
        _write(cmd[cmd.index("--out") + 1], poses)
        return stdout, stderr, 0
    return f


def _per_tool(**tools):
    def f(cmd):
        return tools[os.path.basename(cmd[0])](cmd)
    return f


def _raise(exc):
    def f(cmd):
        raise exc
    return f


SCRIPTS = {
    "ok": _ok(),
    "ok_stderr_table": _ok(stdout="REMARK VINA RESULT: -6.0\n1 -6.0 0 0\n", stderr=TABLE),
    "ok_nonascii": _ok(stdout="1 -6.5 0.0 0.0\nnote: café ✓\n"),
    "ok_weak": _ok(stdout="1 -3.5 0.0 0.0\n"),
    "edge_ok": _ok(stdout="1 -4.0 0.0 0.0\n"),
    "edge_low": _ok(stdout="1 -20.0 0.0 0.0\n"),
    "edge_min": _ok(stdout="1 -1.0 0.0 0.0\n"),
    "unrealistic": _ok(stdout="1 -0.5 0 0\n"),
    "too_strong": _ok(stdout="1 -21.0 0 0\n"),
    "nan": _ok(stdout="1 nan 0 0\n"),
    "no_score": _ok(stdout="hello\n"),
    "empty_stdout": _ok(stdout=""),
    "remark_only": _ok(stdout="REMARK VINA RESULT: -9.1 0 0\n"),
    "no_model": _ok(poses="ATOM  1\n"),
    "empty_out": _ok(poses=""),
    "no_out": lambda cmd: ("1 -9.0 0 0\n", "", 0),
    "timeout": _raise(subprocess.TimeoutExpired(["v"], 5)),
    "called": _raise(subprocess.CalledProcessError(2, ["v"], output="so\n", stderr="se\n")),
    "called_quiet": _raise(subprocess.CalledProcessError(1, ["v"], output=None, stderr=None)),
    "boom": _raise(RuntimeError("kaput é")),
    "fallback_ok": _per_tool(qvina2=_raise(RuntimeError("x")), vina=_ok()),
    "fallback_timeout_then_called": _per_tool(
        qvina2=_raise(subprocess.TimeoutExpired(["v"], 5)),
        vina=_raise(subprocess.CalledProcessError(3, ["v"], output="o", stderr="e"))),
}
PARAMS = [{"extra_args": []}, {"extra_args": ["--cpu 3", "--foo 'a b'"], "threads": 2},
          {"extra_args": [], "min_valid_affinity": -5.0, "binding_modes": 2},
          {"extra_args": [], "min_valid_affinity": 0.0, "binding_modes": 0},
          {"extra_args": [], "min_valid_affinity": "abc"}]


def _norm(text, root):
    return text.replace(root, "ROOT")


def _snapshot(root):
    snap = {}
    for dp, _, fns in os.walk(root):
        for fn in fns:
            with open(os.path.join(dp, fn), "rb") as f:
                data = f.read().replace(root.encode(), b"ROOT")
                # checkpoint timestamps are the only nondeterministic bytes
                snap[os.path.relpath(os.path.join(dp, fn), root)] = re.sub(
                    rb'"timestamp": "[^"]*"', b'"timestamp": "T"', data)
    return snap


def _dock(mod, tmp, script, params, caplog, monkeypatch, **mut):
    root = str(tmp)
    os.makedirs(os.path.join(root, "docked"))
    lig, rec = _lig(tmp), _lig(tmp, "rec")
    grid = _write(tmp / "grid.conf", GRID)
    flex = _write(tmp / "flex.pdbqt", "x")
    rc = Rec(script)
    monkeypatch.setattr(runner, "run", rc)
    caplog.clear()
    caplog.set_level("DEBUG")
    try:
        res = mod.dock_ligand((rec, lig, grid, os.path.join(root, "docked"), params, flex))
    except Exception as e:
        res = ("raised", type(e), str(e))
    logs = [(r.levelname, _norm(r.getMessage(), root)) for r in caplog.records
            if r.name == "vspipeline.docking" or r.name.endswith("docking_reference")]
    cmds = [[_norm(a, root) for a in c] for c in rc.cmds]
    if isinstance(res, tuple) and len(res) == 3 and isinstance(res[2], dict):
        res = (res[0], res[1], {k: (_norm(v, root) if isinstance(v, str) else v)
                                for k, v in res[2].items()})
    return res, logs, cmds, _snapshot(root)


@pytest.mark.parametrize("params", PARAMS, ids=range(len(PARAMS)))
@pytest.mark.parametrize("scenario", sorted(SCRIPTS))
def test_dock_ligand_agrees(tmp_path, caplog, monkeypatch, scenario, params):
    _mk(tmp_path)
    out = [_dock(m, tmp_path / n, SCRIPTS[scenario], params, caplog, monkeypatch)
           for m, n in ((old, "old"), (new, "new"))]
    assert repr(out[0]) == repr(out[1])


def _mk(tmp_path):
    for n in ("old", "new"):
        os.makedirs(tmp_path / n)


def test_dock_ligand_success_values(tmp_path, caplog, monkeypatch):
    _mk(tmp_path)
    res, logs, cmds, snap = _dock(new, tmp_path / "new", SCRIPTS["ok"], PARAMS[0], caplog,
                                  monkeypatch)
    assert res[0] == "lig" and res[1] == -8.4 and res[2]["status"] == "OK"
    assert res[2]["vina_tool"] == "QuickVina (primary)" and res[2]["binding_modes"] == 3
    assert "docked/lig_vina.log" in snap and snap["docked/lig_vina.log"].startswith(
        b"# Attempt: QuickVina (primary)\n# Command: ")
    assert len(cmds) == 1 and "--config" in cmds[0] and "--flex" not in cmds[0]


@pytest.mark.parametrize("size", [148, 149, 150, 151])
def test_ligand_size_threshold(tmp_path, caplog, monkeypatch, size):
    outs = []
    for mod, n in ((old, "old"), (new, "new")):
        d = tmp_path / n
        os.makedirs(d / "docked")
        rec, lig = _lig(d, "rec"), str(d / "lig.pdbqt")
        _write(lig, ATOM.format(i=1, x=0, y=0, z=0, q=0.1))
        pad = size - os.path.getsize(lig)
        with open(lig, "a") as f:
            f.write("R" * (pad - 1) + "\n")
        assert os.path.getsize(lig) == size
        monkeypatch.setattr(runner, "run", Rec(SCRIPTS["ok"]))
        res = mod.dock_ligand((rec, lig, _write(d / "g", GRID), str(d / "docked"),
                               {"extra_args": []}, None))
        outs.append((res[1], res[2].get("status"), res[2].get("error", "").replace(str(d), "R")))
    assert outs[0] == outs[1]
    assert (outs[0][1] == "FAILED") == (size < 150)


@pytest.mark.parametrize("variant", ["missing_rec", "missing_lig", "missing_flex", "empty_lig",
                                     "zero_charge", "small_lig", "zero_rec", "empty_rec"])
def test_dock_ligand_preflight_agrees(tmp_path, caplog, monkeypatch, variant):
    outs = []
    for mod, n in ((old, "old"), (new, "new")):
        d = tmp_path / n
        os.makedirs(d / "docked")
        lig, rec = _lig(d), _lig(d, "rec")
        grid, flex = _write(d / "g.conf", GRID), _write(d / "f.pdbqt", "x")
        zero = ATOM.format(i=1, x=0, y=0, z=0, q=0.0) * 3
        if variant == "missing_rec": os.remove(rec)
        if variant == "missing_lig": os.remove(lig)
        if variant == "missing_flex": os.remove(flex)
        if variant == "empty_lig": _write(lig, "END\n")
        if variant == "zero_charge": _write(lig, zero)
        if variant == "small_lig": _write(lig, ATOM.format(i=1, x=0, y=0, z=0, q=0.1))
        if variant == "zero_rec": _write(rec, zero)
        if variant == "empty_rec": _write(rec, "END\n")
        monkeypatch.setattr(runner, "run", Rec(SCRIPTS["ok"]))
        caplog.clear(); caplog.set_level("DEBUG")
        res = mod.dock_ligand((rec, lig, grid, str(d / "docked"), {"extra_args": []}, flex))
        outs.append((res[0], res[1], {k: str(v).replace(str(d), "R") for k, v in res[2].items()},
                     [(r.levelname, r.getMessage().replace(str(d), "R")) for r in caplog.records],
                     sorted(os.listdir(d / "docked"))))
    assert outs[0] == outs[1]
    assert outs[0][2]["status"] == "FAILED"


def test_stderr_none_is_tolerated_but_was_a_failure(tmp_path, caplog, monkeypatch):
    """Approved fix: runner.run returning stderr=None no longer fails a good dock."""
    _mk(tmp_path)
    script = _ok(stdout=TABLE, stderr=None)
    o = _dock(old, tmp_path / "old", script, PARAMS[0], caplog, monkeypatch)
    n = _dock(new, tmp_path / "new", script, PARAMS[0], caplog, monkeypatch)
    assert o[0][1] is None and "can only concatenate" in o[0][2]["error"]
    assert n[0][1] == -8.4 and n[0][2]["status"] == "OK"
    assert n[0][2]["binding_modes"] == 3


def test_log_written_as_utf8_regardless_of_locale(tmp_path, caplog, monkeypatch):
    import builtins
    _mk(tmp_path)
    real = builtins.open
    seen = []

    def spy(file, mode="r", *a, **kw):
        if "w" in mode and str(file).endswith("_vina.log"):
            seen.append(kw.get("encoding"))
        return real(file, mode, *a, **kw)
    monkeypatch.setattr(builtins, "open", spy)
    _dock(new, tmp_path / "new", SCRIPTS["ok_nonascii"], PARAMS[0], caplog, monkeypatch)
    os.makedirs(tmp_path / "new2")
    _dock(new, tmp_path / "new2", SCRIPTS["boom"], PARAMS[0], caplog, monkeypatch)
    assert seen == ["utf-8", "utf-8"]


def test_tool_label_and_version_log(caplog, monkeypatch):
    for p in ("/a/qvina2", "/a/QuickVina", "/a/vina", ""):
        same("_tool_label", p)
    caplog.set_level("INFO")
    for ret in [("Vina 1.2\nx", ""), ("", "err\nz"), ("", ""), None, RuntimeError("no")]:
        recs = []
        for mod in (old, new):
            caplog.clear()
            def run(cmd, capture=False, ret=ret):
                if isinstance(ret, Exception):
                    raise ret
                return ret if ret is None else (ret[0], ret[1], 0)
            monkeypatch.setattr(runner, "run", run)
            mod._log_tool_version("/a/vina", "Primary")
            recs.append([(r.levelname, r.getMessage()) for r in caplog.records])
        assert recs[0] == recs[1] and recs[0]


def _dock_all(mod, d, ligs, monkeypatch, caplog, script=None, **kw):
    os.makedirs(d, exist_ok=True)
    rec = _lig(d, "rec")
    paths = []
    for n in ligs:
        os.makedirs(d / "src", exist_ok=True)
        paths.append(_lig(d / "src", n) if "/" not in n else n)
    grid = _write(d / "g.conf", GRID)
    out = str(d / "out")
    os.makedirs(out, exist_ok=True)
    for f, text in kw.pop("seed", {}).items():
        _write(os.path.join(out, f), text)
    rc = Rec(script or SCRIPTS["ok"])
    monkeypatch.setattr(runner, "run", rc)
    caplog.clear(); caplog.set_level("DEBUG")
    try:
        res = mod.dock_all(rec, paths, grid, out, **kw)
        ret = repr((sorted(res[0], key=str), sorted(res[1].completed), sorted(res[2].items()))).replace(
            str(d), "R")
    except Exception as e:
        ret = ("raised", type(e), str(e).replace(str(d), "R"))
    logs = [(r.levelname, r.getMessage().replace(str(d), "R")) for r in caplog.records
            if "docking" in r.name]
    logs = [(lv, m.split("(")[0] if m.startswith("[*] Progress") else m) for lv, m in logs]
    snap = {k: v for k, v in _snapshot(str(d)).items()
            if not k.endswith(".pdbqt") or "docked" in k}
    cmds = sorted(" ".join(c).replace(str(d), "R") for c in rc.cmds)
    return ret, logs, snap, cmds


@pytest.mark.parametrize("kw", [
    dict(), dict(resume=False), dict(vina_params={"seed": 1, "extra_args": []}),
    dict(vina_params={"extra_args": [], "min_valid_affinity": -9.0}),
    dict(vina_params={}), dict(num_processes=2),
])
@pytest.mark.parametrize("scenario", ["ok", "unrealistic", "boom", "fallback_ok"])
def test_dock_all_agrees(tmp_path, caplog, monkeypatch, kw, scenario):
    names = ["a", "b", "c.x"]
    o = _dock_all(old, tmp_path / "old", names, monkeypatch, caplog, SCRIPTS[scenario], **kw)
    n = _dock_all(new, tmp_path / "new", names, monkeypatch, caplog, SCRIPTS[scenario], **kw)
    if kw.get("num_processes", 1) > 1:  # worker completion order is not deterministic
        def canon(r):
            snap = dict(r[2])
            ck = snap.pop("out/.docking_checkpoint.json", b"{}")
            snap.pop("out/.docking_checkpoint.jsonl", None)
            return r[0], sorted(r[1]), snap, json.loads(ck), r[3]
        o, n = canon(o), canon(n)
    assert o == n


def test_dock_all_env_defaults_and_resume(tmp_path, caplog, monkeypatch):
    monkeypatch.setenv("VS_EXHAUSTIVENESS", "4")
    monkeypatch.setenv("VS_THREADS", "2")
    monkeypatch.setenv("VS_MIN_VALID_AFFINITY", "-2.5")
    for i, kw in enumerate((dict(), dict(vina_params={"binding_modes": 3, "extra_args": []}))):
        o = _dock_all(old, tmp_path / f"old{i}", ["a", "b"], monkeypatch, caplog, **kw)
        n = _dock_all(new, tmp_path / f"new{i}", ["a", "b"], monkeypatch, caplog, **kw)
        assert o == n
        assert any("--exhaustiveness 4" in c and "--threads 2" in c for c in n[3])
        # second pass resumes from the checkpoint written by the first
        o = _dock_all(old, tmp_path / f"old{i}", ["a", "b"], monkeypatch, caplog, **kw)
        n = _dock_all(new, tmp_path / f"new{i}", ["a", "b"], monkeypatch, caplog, **kw)
        assert o == n and n[3] == [] and any("already docked" in m for _, m in n[1])


def test_dock_all_duplicate_and_empty(tmp_path):
    for mod in (old, new):
        with pytest.raises(ValueError) as e:
            mod.dock_all("r", ["/x/a.pdbqt", "/y/a.pdbqt", "/x/b.pdbqt", "/y/b.pdbqt",
                               "/z/c.pdbqt", "/z/a.txt.pdbqt"],
                         "g", str(tmp_path / mod.__name__), resume=False)
        assert str(e.value) == "Duplicate ligand names detected (would overwrite outputs): a, b"
        assert mod.dock_all("r", [], "g", str(tmp_path / (mod.__name__ + "e")))[0] == []


def test_dock_all_stale_checkpoint_removed_without_resume(tmp_path, caplog, monkeypatch):
    seed = {".docking_checkpoint.json": json.dumps(
        {"completed": {"a": {"score": -8.0, "metrics": {}}}}),
        ".docking_checkpoint.jsonl": ""}
    o = _dock_all(old, tmp_path / "old", ["a"], monkeypatch, caplog, resume=False, seed=seed)
    n = _dock_all(new, tmp_path / "new", ["a"], monkeypatch, caplog, resume=False, seed=seed)
    assert o == n and n[3]  # docked again, not served from the stale checkpoint
