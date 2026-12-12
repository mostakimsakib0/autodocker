"""Pins the rewritten utils.py against the frozen pre-rewrite copy."""
import logging
import subprocess
from pathlib import Path

import pytest

import runner
import utils_reference as old
from vspipeline import utils as new


def _outcome(fn, *a, **k):
    try:
        return ("ok", fn(*a, **k))
    except BaseException as e:
        return ("err", type(e).__name__, str(e))


def _logs(caplog):
    return [(r.levelname, r.getMessage()) for r in caplog.records]


@pytest.fixture
def argv(monkeypatch):
    seen = []

    def fake(cmd, **kw):
        seen.append((list(cmd), kw))
        return fake.result(cmd, kw)
    fake.result = None
    monkeypatch.setattr(subprocess, "run", fake)
    return seen, fake


def _results():
    return {
        "ok": lambda c, kw: subprocess.CompletedProcess(c, 0, "o", "e"),
        "fail": lambda c, kw: subprocess.CompletedProcess(c, 3, "o", "e"),
        "timeout": lambda c, kw: (_ for _ in ()).throw(subprocess.TimeoutExpired(c, 5)),
        "calledproc": lambda c, kw: (_ for _ in ()).throw(subprocess.CalledProcessError(2, c)),
        "missing": lambda c, kw: (_ for _ in ()).throw(FileNotFoundError("x")),
        "other": lambda c, kw: (_ for _ in ()).throw(PermissionError("p")),
    }


@pytest.mark.parametrize("kind", list(_results()))
@pytest.mark.parametrize("capture", [False, True])
@pytest.mark.parametrize("extra", [None, {}, {"FOO": "1"}])
def test_run_matches(argv, caplog, monkeypatch, kind, capture, extra):
    seen, fake = argv
    fake.result = _results()[kind]
    monkeypatch.setattr(runner, "COMMAND_TIMEOUT", 17)
    out = []
    for mod in (old, new):
        seen.clear()
        caplog.clear()
        r = _outcome(mod.run, ["tool", "--a", "ü"], capture=capture, extra_env=extra)
        calls = [(c, {k: v for k, v in kw.items() if k != "env"},
                  None if kw.get("env") is None else kw["env"].get("FOO"))
                 for c, kw in seen]
        out.append((r if r[0] == "err" else ("ok", repr(r[1])), calls, _logs(caplog)))
    assert out[0] == out[1]


def test_run_timeout_is_read_from_runner_at_call_time(argv, monkeypatch):
    seen, fake = argv
    fake.result = _results()["ok"]
    for t in (3, 99):
        monkeypatch.setattr(runner, "COMMAND_TIMEOUT", t)
        new.run(["x"])
        assert seen[-1][1]["timeout"] == t


def test_run_path_argument_fix(argv, caplog):
    """Fixed: a Path in argv used to turn the failure log into a TypeError."""
    seen, fake = argv
    fake.result = _results()["fail"]
    with pytest.raises(TypeError):
        old.run(["tool", Path("/a")], capture=True)
    with pytest.raises(subprocess.CalledProcessError):
        new.run(["tool", Path("/a")], capture=True)
    assert "Command failed with return code 3: tool /a" in _logs(caplog)[-1][1]


PDB = [
    "ATOM      1  N   ALA A   1       1.000   2.000   3.000",
    "HETATM    2  O   HOH B   2       4.000   5.000   6.000",
    "ATOM      3  N   ALA C   1       1.000   xx.xxx   3.000",   # bad y: partial append
    "ATOM      4  N   ALA D   1       zzzzzzz 2.000   3.000",
    "ATOM  short",
    "REMARK ATOM 9",
    "ATOM      5  N   ALA     1       7.000   8.000   9.000",    # blank chain
    "ATOM      6 ü   ALA E   1       7.000   8.000   9.000",
    "",
]


FULL = [l + "  1.00  0.00" for l in PDB[:2] + PDB[6:8]] + [PDB[0][:21] + "C" + PDB[0][22:]]


# digits hugging each side of the coordinate columns catch an off-by-one slice
PACKED = ["ATOM  " + "7" * 24 + "   1.000   2.000   3.000" + "9" * 6]


@pytest.mark.parametrize("lines", [PDB, PDB[:2], FULL, PACKED, [], ["REMARK x"], ["ATOM  short"],
                                   ["ATOM  " + " " * 20]])
def test_pdb_helpers_match(tmp_path, caplog, lines):
    p = tmp_path / "x.pdb"
    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    for fn in ("parse_pdb_coords", "get_chains"):
        res = []
        for mod in (old, new):
            caplog.clear()
            res.append((_outcome(getattr(mod, fn), str(p)), _logs(caplog)))
        assert res[0] == res[1]


def test_pdb_missing_file(tmp_path, caplog):
    res = []
    for mod in (old, new):
        caplog.clear()
        res.append((_outcome(mod.parse_pdb_coords, str(tmp_path / "no")),
                    _outcome(mod.get_chains, str(tmp_path / "no")), _logs(caplog)))
    assert res[0] == res[1]
    assert res[0][1] == ("ok", ["A"])


def test_partial_append_preserved(tmp_path):
    p = tmp_path / "x.pdb"
    p.write_text(PDB[0] + "\n" + PDB[2] + "\n")
    xs, ys, zs = new.parse_pdb_coords(str(p))
    assert (len(xs), len(ys), len(zs)) == (2, 1, 1)


@pytest.mark.parametrize("name", ["Aspirin 123!!", "  ", "", "Caffeine-1.0", "ÀB c/d", "A\tB"])
def test_safe_ligand_id(name):
    assert old._safe_ligand_id(name) == new._safe_ligand_id(name)


@pytest.mark.parametrize("chain", ["", None, " ", "all", "ALL", "*", "a", "a,b", " a  b ",
                                   ",a,", "z", "a,z,y", "B,,A", "all,a"])
@pytest.mark.parametrize("avail", [["A", "B"], [], ["A"]])
def test_chain_selection(chain, avail):
    assert _outcome(old._parse_chain_selection, chain, avail) == \
           _outcome(new._parse_chain_selection, chain, avail)



@pytest.fixture(autouse=True)
def _logging_enabled():
    # test_e2e disables logging process-wide; without this the log assertions here go vacuous
    prev = logging.root.manager.disable
    logging.disable(logging.NOTSET)
    yield
    logging.disable(prev)
