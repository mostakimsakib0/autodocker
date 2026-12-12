"""Pins the rewritten consensus.py against the frozen pre-rewrite copy."""
import logging
import math
import random

import pytest

import consensus_reference as old
import runner
from vspipeline import consensus as new


def _same(a, b):
    if isinstance(a, float) and isinstance(b, float) and math.isnan(a) and math.isnan(b):
        return True
    return a == b and type(a) is type(b)


@pytest.mark.parametrize("v,s", [(-7.0, None), (-7.0, -7.5), (0.0, 0.0), (-1.0, -20.0),
                                 (0.0, None), (-5, -6)])
def test_consensus_rank(v, s):
    assert new.consensus_rank(v, s) == old.consensus_rank(v, s)
    assert list(new.consensus_rank(v, s)) == list(old.consensus_rank(v, s))


def test_rankdata_pearson_bit_identical():
    rng = random.Random(7)
    for n in (0, 1, 2, 3, 10, 57):
        for _ in range(20):
            a = [float(rng.randint(-5, 5)) for _ in range(n)]
            b = [rng.uniform(-10, 0) for _ in range(n)]
            assert new._rankdata(a) == old._rankdata(a)
            assert _same(new._pearson(a, b), old._pearson(a, b))


def test_spearman_matches_reference_including_ties_none_and_tiny_n():
    rng = random.Random(11)
    cases = [([], []), ([1.0], [2.0]), ([None, 1.0], [1.0, None]),
             ([1, 1, 1], [1, 2, 3]), ([1, 2, 3], [5, 5, 5]),
             ([-7.0, -7.0, -6.0, -6.0], [-1.0, -2.0, -2.0, -3.0]),
             ([1, 2, 3, 4], [1, 2])]  # mismatched lengths truncate
    for _ in range(100):
        n = rng.randint(0, 30)
        cases.append(([rng.choice([None, round(rng.uniform(-9, 0), 1)]) for _ in range(n)],
                      [rng.choice([None, round(rng.uniform(-9, 0), 1)]) for _ in range(n)]))
    for v, s in cases:
        got, want = new.scorer_agreement_spearman(v, s), old.scorer_agreement_spearman(v, s)
        assert got[1] == want[1]
        assert (got[0] is None) == (want[0] is None)
        if got[0] is not None:
            assert got[0] == want[0]


def test_spearman_known_values():
    for v, s, rho in (([1, 2, 3], [3, 2, 1], -1.0), ([1, 2, 3], [10, 20, 30], 1.0),
                      ([1, 2], [1, 2], 1.0)):
        got = new.scorer_agreement_spearman(v, s)
        assert got[0] == pytest.approx(rho) and got[1] == len(v)
    assert new.scorer_agreement_spearman([1], [1]) == (None, 1)


STDOUTS = [
    "mode |   affinity | dist\n-----+------------+----\n    1       -7.5      0.0\n",
    "mode | affinity\n-----+--------\n0 | -7.5 | 0.0\n",
    "mode | affinity\n\n   | -3.0 | 1\n",
    "mode | affinity\nx | notnum\n1 -2.0\n",
    "mode | affinity\n-----\n",
    "1 -4.5\n2 -3.0\n",
    "0 abc\n1 -2.5\n", "abc -1.0\n",
    "", "nothing here\n", "mode | affinity\n0.0 | 0.0 | 0.0\n",
]


@pytest.mark.parametrize("out", STDOUTS)
def test_parse_smina_affinity(out):
    assert new._parse_smina_affinity(out) == old._parse_smina_affinity(out)


class _Res:
    def __init__(self, rc=0, stdout="", stderr=""):
        self.returncode, self.stdout, self.stderr = rc, stdout, stderr


def _run(mod, monkeypatch, tmp_path, *, smina="/bin/smina", rc=0,
         stdout="mode | affinity\n0 | -7.5 | 0\n", write="MODEL 1\n", seed=None):
    calls = []

    def fake_run(cmd, **kw):
        calls.append((list(cmd), kw))
        if write is not None:
            open(cmd[cmd.index("-o") + 1], "w").write(write)
        return _Res(rc, stdout, "ERR")

    monkeypatch.setattr(runner, "SMINA", smina)
    monkeypatch.setattr(runner, "COMMAND_TIMEOUT", 123)
    monkeypatch.setattr(mod.subprocess, "run", fake_run)
    out = tmp_path / "o.pdbqt"
    out.unlink(missing_ok=True)
    try:
        r = mod.run_smina_docking("r", "l", str(out), 1.5, 0, -3, 20, 20, 20,
                                  exhaustiveness=4, seed=seed)
    except RuntimeError as e:
        r = ("raise", str(e))
    return r, calls


@pytest.mark.parametrize("kw", [
    {}, {"seed": 0}, {"seed": 42}, {"smina": None}, {"rc": 1}, {"write": None},
    {"write": "ATOM\n"}, {"stdout": "garbage"}])
def test_run_smina_docking(monkeypatch, tmp_path, kw):
    a, ca = _run(old, monkeypatch, tmp_path, **kw)
    b, cb = _run(new, monkeypatch, tmp_path, **kw)
    assert a == b and ca == cb


def _scoring(mod, monkeypatch, tmp_path, caplog, procs, behavior):
    def fake(task):
        return behavior(task)

    monkeypatch.setattr(mod, "_smina_score_one", fake)
    caplog.clear()
    with caplog.at_level(logging.DEBUG):
        r = mod._run_smina_scoring("rec", ["/x/a.pdbqt", "/x/b.pdbqt", "/x/c.pdbqt"],
                                   str(tmp_path / mod.__name__), (1, 2, 3, 4, 5, 6),
                                   {"exhaustiveness": "12", "seed": 0}, procs)
    return r, [(x.levelname, x.getMessage()) for x in caplog.records], dict(r)


def test_run_smina_scoring_serial_and_tasks(monkeypatch, tmp_path, caplog):
    seen = {}

    def beh(mod):
        def f(task):
            seen.setdefault(mod, []).append(task)
            n = task[1].split("/")[-1]
            return (n[0], None, "boom") if n == "b.pdbqt" else (n[0], 0.0, None)
        return f

    ra = _scoring(old, monkeypatch, tmp_path, caplog, 1, beh("o"))
    rb = _scoring(new, monkeypatch, tmp_path, caplog, 1, beh("n"))
    assert ra[0] == rb[0] == {"a": 0.0, "c": 0.0}
    assert ra[1] == rb[1]
    norm = lambda ts: [t[:2] + (t[2].rsplit("/", 1)[1],) + t[3:] for t in ts]
    assert norm(seen["o"]) == norm(seen["n"])
    assert seen["n"][0][-2:] == (12, 0)


def test_run_smina_scoring_pool_failure_falls_back(monkeypatch, tmp_path, caplog):
    class Boom:
        def __init__(self, n):
            raise OSError("no pool")

    monkeypatch.setattr(old, "Pool", Boom)
    monkeypatch.setattr(new, "Pool", Boom)
    beh = lambda t: ("n", -1.0, None)
    ra = _scoring(old, monkeypatch, tmp_path, caplog, 4, beh)
    rb = _scoring(new, monkeypatch, tmp_path, caplog, 4, beh)
    assert ra[0] == rb[0] and ra[1] == rb[1]
    assert any("retrying serially" in m for _, m in rb[1])


def test_smina_score_one_empty_error_message_is_reported(monkeypatch, tmp_path, caplog):
    # Fixed: an exception whose str() is "" used to be dropped silently.
    for mod in (old, new):
        monkeypatch.setattr(mod, "run_smina_docking",
                            lambda *a, **k: (_ for _ in ()).throw(RuntimeError()))
    ra = _scoring(old, monkeypatch, tmp_path, caplog, 1, old._smina_score_one)
    rb = _scoring(new, monkeypatch, tmp_path, caplog, 1, new._smina_score_one)
    assert ra[0] == rb[0] == {}
    assert ra[1] == [("INFO", "[*] SMINA scored 0/3 ligands")]
    assert rb[1] == [("WARNING", f"  [!] SMINA failed for {n}: ") for n in "abc"] + ra[1]
