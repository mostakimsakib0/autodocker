"""Pins the rewritten checkpoint.py against the frozen pre-rewrite copy."""
import logging
import os
from datetime import datetime

import pytest

import checkpoint_reference as old
from vspipeline import checkpoint as new


class _Clock(datetime):
    n = 0

    @classmethod
    def now(cls, tz=None):
        cls.n += 1
        return datetime(2026, 1, 1, 12, 0, cls.n % 60)


@pytest.fixture(autouse=True)
def _clock(monkeypatch):
    for m in (old, new):
        monkeypatch.setattr(m, "datetime", _Clock)
    _Clock.n = 0


def _snap(d):
    paths = {n: os.path.join(d, n) for n in sorted(os.listdir(d))}
    return {n: None if os.path.isdir(p) else open(p, "rb").read() for n, p in paths.items()}


def _scenario(mod, d, caplog, setup, steps):
    os.makedirs(d)
    setup(d)
    _Clock.n = 0
    caplog.clear()
    with caplog.at_level(logging.DEBUG):
        cp = mod.DockingCheckpoint(d)
        out = steps(cp, d)
    logs = [(r.levelname, r.getMessage().replace(d, "<D>")) for r in caplog.records]
    return cp.completed, out, _snap(d), logs


def _both(tmp_path, caplog, setup=lambda d: None, steps=lambda cp, d: None):
    a = _scenario(old, str(tmp_path / "old"), caplog, setup, steps)
    b = _scenario(new, str(tmp_path / "new"), caplog, setup, steps)
    assert a == b
    return b


def _w(name, data, mode="w"):
    def f(d):
        with open(os.path.join(d, name), mode) as fh:
            fh.write(data)
    return f


JSON = ".docking_checkpoint.json"
JRN = ".docking_checkpoint.jsonl"


def test_saves_and_resume(tmp_path, caplog):
    def steps(cp, d):
        cp.save_result("a", -7.5, {"status": "OK", "simscore": 0.0})
        cp.save_result("b", 0.0)
        cp.save_result("a", -1.0, {})
        cp.save_result("é☃", None, {"x": "é"})
        out = (cp.is_completed("a"), cp.is_completed("zz"), cp.get_results(), cp.get_metrics())
        cp.flush()
        cp2 = type(cp)(d)
        return out, cp2.completed, cp2.get_results()
    completed, out, files, logs = _both(tmp_path, caplog, steps=steps)
    assert out[0][2] == [("a", -1.0), ("b", 0.0), ("é☃", None)]
    assert files[JRN].count(b"\n") == 4
    assert files[JRN].splitlines()[0].startswith(b'{"name": "a", "score": -7.5, "timestamp"')
    assert any("Loaded checkpoint: 3" in m for _, m in logs)


def test_json_seeded_on_first_save_only(tmp_path, caplog):
    def steps(cp, d):
        cp.save_result("a", -1.0)
        first = open(cp.checkpoint_file, "rb").read()
        cp.save_result("b", -2.0)
        return first, open(cp.checkpoint_file, "rb").read()
    _, (first, second), _, _ = _both(tmp_path, caplog, steps=steps)
    assert first == second and b'"b"' not in second


JOURNAL_CASES = {
    "torn_last_line": _w(JRN, '{"name":"a","score":-1,"timestamp":"t","metrics":{"m":1}}\n{"name":"b","sc'),
    "blank_and_bad": _w(JRN, '\n  \nnot json\n{"name":"a"}\n{"score":1}\n[1]\n{"name":"c","score":0.0}\n'),
    "journal_overrides_json": lambda d: (_w(JSON, '{"a": {"score": -9, "metrics": {}}}')(d),
                                         _w(JRN, '{"name":"a","score":-1}\n')(d)),
    "corrupt_json_good_journal": lambda d: (_w(JSON, "{nope")(d), _w(JRN, '{"name":"a","score":-1}\n')(d)),
    "empty_json_obj": _w(JSON, "{}"),
    "bad_utf8_journal": _w(JRN, b'{"name":"a","score":1}\n\xff\xfe\n', "wb"),
}


@pytest.mark.parametrize("case", JOURNAL_CASES)
def test_load_cases(tmp_path, caplog, case):
    _both(tmp_path, caplog, setup=JOURNAL_CASES[case],
          steps=lambda cp, d: (cp.get_results(), cp.get_metrics()))


def test_metrics_missing_key_default(tmp_path, caplog):
    _both(tmp_path, caplog, setup=_w(JSON, '{"a": {"score": 1.5}}'),
          steps=lambda cp, d: (cp.get_metrics(), cp.get_results()))


def test_journal_failure_falls_back_to_persist(tmp_path, caplog, monkeypatch):
    def steps(cp, d):
        os.mkdir(cp.journal_file)  # open(..., "a") on a directory fails
        cp.save_result("a", -1.0)
        return open(cp.checkpoint_file, "rb").read()
    _, out, _, logs = _both(tmp_path, caplog, steps=steps)
    assert any(m.startswith("Failed to journal checkpoint") for _, m in logs)


def test_persist_failure_logged(tmp_path, caplog):
    def steps(cp, d):
        os.mkdir(cp.checkpoint_file)
        cp.save_result("a", -1.0)
        cp.flush()
    _, _, _, logs = _both(tmp_path, caplog, steps=steps)
    assert sum(m.startswith("Failed to save checkpoint") for _, m in logs) == 1


def test_explicit_utf8_leaves_bytes_unchanged_under_ascii_default(tmp_path, monkeypatch):
    # json escapes non-ASCII, so both files were always ASCII: no input failed before.
    def ascii_open(*a, **k):
        k.setdefault("encoding", "ascii")
        return open(*a, **k)

    monkeypatch.setattr(new, "open", ascii_open, raising=False)
    _both_snaps = []
    for mod, d in ((old, tmp_path / "o"), (new, tmp_path / "n")):
        d.mkdir()
        _Clock.n = 0
        cp = mod.DockingCheckpoint(str(d))
        cp.save_result("é", -1.0, {"n": "☃"})
        cp.flush()
        _both_snaps.append({k: v.replace(str(d).encode(), b"") for k, v in _snap(str(d)).items()})
    assert _both_snaps[0] == _both_snaps[1]
