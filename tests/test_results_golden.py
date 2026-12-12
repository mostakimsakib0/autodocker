"""Pins the rewritten results.py against the frozen pre-rewrite copy.

Written files must match byte-for-byte; the only approved differences are the
crash fixes asserted explicitly below.
"""
import json
import logging
import os
import random
from datetime import datetime

import pytest

import results_reference as old
from vspipeline import results as new


class _Clock(datetime):
    @classmethod
    def now(cls, tz=None):
        return datetime(2026, 1, 1, 12, 0, 0)


FILES = ["ranking.csv", "Results_full.txt", "Top_hits.txt", "metrics.txt"]


@pytest.fixture(autouse=True)
def _clock(monkeypatch):
    for m in (old, new):
        monkeypatch.setattr(m, "datetime", _Clock)


def _run(mod, root, results, metrics, meta, top_n, caplog, label, report=True):
    d = root / label
    d.mkdir()
    if meta is not None:
        (d / "ligand_metadata.json").write_text(json.dumps(meta))
    caplog.clear()
    with caplog.at_level(logging.DEBUG):
        a = mod.ResultsAnalyzer(str(d), top_n=top_n)
        a.save_ranking(results, mode="extended", metrics_dict=metrics)
        if report:
            a.save_metrics_report(results, metrics or {})
    files = {n: (d / n).read_bytes().replace(str(d).encode(), b"<D>")
             for n in FILES if (d / n).exists()}
    logs = [(r.levelname, r.getMessage().replace(str(d), "<D>")) for r in caplog.records]
    return files, logs


def _both(tmp_path, caplog, results, metrics=None, meta=None, top_n=20, report=True):
    a = _run(old, tmp_path, results, metrics, meta, top_n, caplog, "old", report)
    b = _run(new, tmp_path, results, metrics, meta, top_n, caplog, "new", report)
    return a, b


def _assert_same(tmp_path, caplog, *args, **kw):
    a, b = _both(tmp_path, caplog, *args, **kw)
    assert a == b
    return b


CASES = {
    "empty": ([], None, None),
    "empty_metrics": ([], {"x": {}}, {}),
    "simple": ([("b", -5.0), ("a", -8.1), ("c", None), ("d", 0.0)], None, None),
    "zero_affinity": ([("z", 0.0), ("y", -0.0), ("w", 0)], {"z": {"simscore": 0.0}}, None),
    "all_failed": ([("a", None), ("b", None)], {"a": {}, "b": {"status": "TIMEOUT"}}, None),
    "unicode": ([("lig_é☃", -6.25), ("配体", -7.5)],
                {"lig_é☃": {"simscore": 0.5, "binding_modes": 3, "mode_coverage": 0.0,
                            "dock_file": "/tmp/é.pdbqt"}},
                {"lig_é☃": {"mw": 300.456, "logp": 0.0, "hba": 2, "source_url": "http://x/é"},
                 "配体": {"mw": 0, "logp": -1.5}}),
    "mode_coverage_blank": ([("a", -5.5)], {"a": {"mode_coverage": "", "simscore": 1}}, {"a": {"mw": 1}}),
    "meta_empty": ([("a", -7.01), ("b", -7.0), ("c", -5.0), ("d", -4.99)],
                   {"a": {}, "b": {}, "c": {}, "d": {}}, {"a": {}}),
    "ties": ([("b", -5.0), ("a", -5.0), ("c", -5.0)], {"a": {}}, None),
}


@pytest.mark.parametrize("name", CASES)
@pytest.mark.parametrize("top_n", [0, 1, 20])
def test_outputs_identical(tmp_path, caplog, name, top_n):
    results, metrics, meta = CASES[name]
    _assert_same(tmp_path, caplog, results, metrics, meta, top_n)


def test_random_inputs_identical(tmp_path_factory, caplog):
    rng = random.Random(3)
    for i in range(15):
        n = rng.randint(0, 40)
        names = [f"L{k}" for k in range(n)]
        results = [(x, rng.choice([None, round(rng.uniform(-11, 1), 2), 0.0])) for x in names]
        metrics = {x: {"simscore": rng.random(), "binding_modes": rng.randint(1, 9),
                       "mode_coverage": rng.choice(["", 0.0, 0.5, 1.0])}
                   for x in names if rng.random() < .8}
        meta = {x: {"mw": rng.choice([0, 250.123, 400]), "logp": rng.choice([0.0, 2.345, -1])}
                for x in names if rng.random() < .5}
        root = tmp_path_factory.mktemp(f"r{i}")
        _assert_same(root, caplog, results, metrics or None, meta, rng.choice([0, 3, 20]))


def test_csv_header_and_columns(tmp_path, caplog):
    files, _ = _assert_same(tmp_path, caplog, [("a", -1.0)], {"a": {}}, {"a": {"mw": 5}})
    lines = files["ranking.csv"].decode().split("\r\n")
    assert lines[0] == ("Ligand,Binding_Affinity,SimScore,Binding_Modes,Mode_Coverage,MW,LogP,"
                        "HBA,HBD,TPSA,Rotors,ZINC_URL,Docked_File,Status")
    assert lines[1] == "a,-1.0,0.0,1,,5,,,,,,,<D>/docked/a_out.pdbqt,OK"


def test_no_metrics_header(tmp_path, caplog):
    files, _ = _assert_same(tmp_path, caplog, [("a", None)], None, None, report=False)
    assert files["ranking.csv"] == b"Ligand,Binding_Affinity,Status\r\na,FAILED,FAILED\r\n"


def test_malformed_metadata_logged_identically(tmp_path, caplog):
    for m in (old, new):
        d = tmp_path / m.__name__
        d.mkdir()
        (d / "ligand_metadata.json").write_text("{not json")
    caplog.clear()
    with caplog.at_level(logging.DEBUG):
        ma = old.ResultsAnalyzer(str(tmp_path / old.__name__)).metadata
        mb = new.ResultsAnalyzer(str(tmp_path / new.__name__)).metadata
    assert ma == mb == {}
    assert len({r.getMessage().split(":")[0] for r in caplog.records}) == 1


@pytest.mark.parametrize("fn", ["save_ranking", "_save_full_results", "_save_top_hits",
                                "save_metrics_report"])
def test_io_error_logged_and_reraised(tmp_path, caplog, fn):
    msgs = []
    for mod, label in ((old, "old"), (new, "new")):
        d = tmp_path / label
        d.mkdir()
        a = mod.ResultsAnalyzer(str(d))
        for att in ("csv_file", "results_file", "top_hits_file", "metrics_file"):
            setattr(a, att, str(d / "missing" / "x"))
        caplog.clear()
        args = {"save_ranking": ([("a", -1.0)],), "_save_full_results": ([("a", -1.0)],),
                "_save_top_hits": ([("a", -1.0)],),
                "save_metrics_report": ([("a", -1.0)], {})}[fn]
        with pytest.raises(OSError), caplog.at_level(logging.DEBUG):
            getattr(a, fn)(*args)
        msgs.append([(r.levelname, r.getMessage().replace(str(d), "<D>")) for r in caplog.records])
    assert msgs[0] == msgs[1] and msgs[0][0][0] == "ERROR"


# --- approved crash fixes: reference raises, new renders 0.00 ----------------

@pytest.mark.parametrize("metrics,meta,needle", [
    ({"a": {"simscore": None}}, None, "SimScore (pose consistency): 0.00"),
    ({"a": {"mode_coverage": None}}, None, "Mode Coverage: 0.00"),
    ({"a": {}}, {"a": {"mw": "", "logp": 1.0}}, "MW: 0.00; LogP: 1.00"),
    ({"a": {}}, {"a": {"mw": 3.0, "logp": None}}, "MW: 3.00; LogP: 0.00"),
])
def test_top_hits_none_or_blank_numbers(tmp_path, caplog, metrics, meta, needle):
    with pytest.raises((TypeError, ValueError)):
        _run(old, tmp_path, [("a", -1.0)], metrics, meta, 20, caplog, "old", False)
    files, _ = _run(new, tmp_path, [("a", -1.0)], metrics, meta, 20, caplog, "new", False)
    assert needle in files["Top_hits.txt"].decode()


def test_metrics_report_none_simscore(tmp_path, caplog):
    m = {"a": {"simscore": None}}
    with pytest.raises(TypeError):
        _run(old, tmp_path, [("a", -1.0)], m, None, 20, caplog, "old")
    files, _ = _run(new, tmp_path, [("a", -1.0)], m, None, 20, caplog, "new")
    assert b"      0.00" in files["metrics.txt"]


def _ascii_open(*a, **k):
    # Stand-in for a C/POSIX locale, where open() without encoding is ASCII.
    if "b" not in (a[1] if len(a) > 1 else k.get("mode", "r")):
        k.setdefault("encoding", "ascii")
    return open(*a, **k)


def test_utf8_fix_under_ascii_default_encoding(tmp_path, monkeypatch):
    # Fixed: the old code raised UnicodeEncodeError for any Top_hits.txt.
    monkeypatch.setattr(old, "open", _ascii_open, raising=False)
    monkeypatch.setattr(new, "open", _ascii_open, raising=False)
    (tmp_path / "o").mkdir()
    with pytest.raises(UnicodeEncodeError):
        old.ResultsAnalyzer(str(tmp_path / "o")).save_ranking([("é", -8.0)], metrics_dict={"é": {}})
    a = new.ResultsAnalyzer(str(tmp_path))
    a.save_ranking([("é", -8.0)], metrics_dict={"é": {}})
    assert "é" in (tmp_path / "ranking.csv").read_text(encoding="utf-8")
    assert "─" in (tmp_path / "Top_hits.txt").read_text(encoding="utf-8")


def test_metrics_report_none_binding_modes(tmp_path, caplog):
    m = {"a": {"binding_modes": None}}
    with pytest.raises(TypeError):
        _run(old, tmp_path, [("a", -1.0)], m, None, 20, caplog, "old")
    ra, _ = _run(new, tmp_path, [("a", -1.0)], m, None, 20, caplog, "new")
    rb, _ = _run(new, tmp_path, [("a", -1.0)], {"a": {}}, None, 20, caplog, "new2")
    assert ra["metrics.txt"] == rb["metrics.txt"]
