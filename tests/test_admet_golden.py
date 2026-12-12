"""Pins the rewritten admet.py against the frozen pre-rewrite copy.

Return values and log records must match the original except for the one
approved fix asserted in test_zero_hba_is_not_unset.
"""
import logging
import subprocess
from types import SimpleNamespace

import pytest

import admet_reference as old
import runner
from vspipeline import admet as new

COORD = "    0.0000    1.2000   -0.5000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"
BODY = "name\n  prog\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n" + COORD + "M  END\n"
PAD = "> <x>\n" + "z" * 100 + "\n\n$$$$\n"


def _sdf(tmp_path, text, name="a.sdf", encoding="utf-8"):
    p = tmp_path / name
    p.write_bytes(text.encode(encoding))
    return str(p)


def _both(caplog, fn, *args):
    out = []
    for mod in (old, new):
        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            try:
                res = ("ok", getattr(mod, fn)(*args))
            except Exception as e:  # noqa: BLE001 - compare exception types too
                res = ("err", type(e).__name__)
        out.append((res, [(r.levelno, r.getMessage()) for r in caplog.records]))
    return out


def _same(caplog, fn, *args):
    o, n = _both(caplog, fn, *args)
    assert o == n
    return n[0]


SDF_CASES = {
    "valid": BODY + PAD,
    "no_mend": BODY.replace("M  END", "M  EN") + PAD,
    "error_short": "404 NotFound\n" * 10,
    "error_long": BODY + "Status: x\n" + PAD * 10,
    "no_coords": "a\nb\n\n" + "short line\n" * 30 + "M  END\n" + PAD,
    "coords_after_100": "a\nb\n\n" + "short\n" * 98 + COORD + "M  END\n" + PAD,
    "coords_at_line_100": "a\nb\n\n" + "short\n" * 96 + COORD + "M  END\n" + PAD,
    "coords_line3": "a\nb\n" + COORD + "M  END\n" + PAD,
    "coords_line2_only": "a\n" + COORD + "b\nM  END\n" + PAD * 2,
    "non_ascii": "näme ☃\n  prog\n\n  1  0  0  0\n" + COORD + "M  END\n" + PAD,
    "error_len_499": "404 " + "x" * 495 + "\n",
    "error_len_500": "404 " + "x" * 495 + "\n\n",
    "error_len_501": "404 " + "x" * 495 + "\n\n\n",
    "coords_exactly_30_chars": "a\nb\n" + COORD[:30] + "\nM  END\n" + PAD,
    "tiny": "x\n",
    "empty": "",
    "crlf": (BODY + PAD).replace("\n", "\r\n"),
}


@pytest.mark.parametrize("case", sorted(SDF_CASES))
def test_is_valid_sdf(tmp_path, caplog, case):
    _same(caplog, "_is_valid_sdf", _sdf(tmp_path, SDF_CASES[case]))


def test_is_valid_sdf_missing_and_dir(tmp_path, caplog):
    _same(caplog, "_is_valid_sdf", str(tmp_path / "nope.sdf"))
    _same(caplog, "_is_valid_sdf", str(tmp_path))


def test_is_valid_sdf_latin1_bytes(tmp_path, caplog):
    p = tmp_path / "l.sdf"
    p.write_bytes((BODY + PAD).encode("utf-8").replace(b"name", b"n\xe9me"))
    _same(caplog, "_is_valid_sdf", str(p))


def _fake_obabel(monkeypatch, stdout="", returncode=0, stderr="", exc=None, calls=None):
    def fake(cmd, **kw):
        if calls is not None:
            calls.append((cmd, kw))
        if exc:
            raise exc
        return SimpleNamespace(returncode=returncode, stdout=stdout, stderr=stderr)
    monkeypatch.setattr(subprocess, "run", fake)


GOOD_OUT = "CCO\tname\t46.07\t-0.0014\t20.23\t0\t1\t1\n"
OBABEL_CASES = {
    "good": dict(stdout=GOOD_OUT),
    "good_zero_values": dict(stdout="C 0 0 0 0 0 0\n"),
    "nonzero_rc": dict(stdout="", returncode=1, stderr="boom é"),
    "empty": dict(stdout="  \n"),
    "short": dict(stdout="CCO 1 2 3 4 5\n"),
    "bad_float": dict(stdout="CCO a b c d e f\n"),
    "nan": dict(stdout="CCO 1e9 inf -inf 1 2 3\n"),
    "timeout": dict(exc=subprocess.TimeoutExpired("obabel", 1)),
    "oserror": dict(exc=OSError("no obabel")),
}


@pytest.mark.parametrize("case", sorted(OBABEL_CASES))
def test_obabel_descriptors(tmp_path, caplog, monkeypatch, case):
    _fake_obabel(monkeypatch, **OBABEL_CASES[case])
    r = _same(caplog, "_obabel_descriptors", _sdf(tmp_path, BODY + PAD))
    if case == "good":
        assert r[1] == {"mw": 46.07, "logp": -0.0014, "tpsa": 20.23,
                        "rotors": 0.0, "hbd": 1.0, "hba": 1.0}


def test_obabel_command_and_timeout_read_from_runner_at_call_time(tmp_path, monkeypatch):
    p = _sdf(tmp_path, BODY + PAD)
    seen = []
    _fake_obabel(monkeypatch, stdout=GOOD_OUT, calls=seen)
    monkeypatch.setattr(runner, "OBABEL", "/x/obabel")
    monkeypatch.setattr(runner, "COMMAND_TIMEOUT", 7)
    for mod in (old, new):
        mod._obabel_descriptors(p)
    assert seen[0] == seen[1]
    assert seen[1][0][0] == "/x/obabel" and seen[1][1]["timeout"] == 7


def _props(**kw):
    base = dict(mw=300.0, logp=2.0, hbd=1.0, hba=2.0)
    base.update(kw)
    return base


LIPINSKI = [
    None, {}, _props(), _props(mw=500), _props(mw=500.04), _props(mw=900.55),
    _props(logp=5), _props(logp=5.001), _props(hbd=5), _props(hbd=5.4),
    _props(hba=10), _props(hba=10.5), _props(mw=None), _props(logp=None),
    _props(hbd=None), _props(hba=None), _props(mw=0.0, logp=0.0, hbd=0.0, hba=0.0),
    _props(mw=600, logp=6, hbd=6, hba=11), _props(logp=-3),
]


@pytest.mark.parametrize("props", LIPINSKI, ids=range(len(LIPINSKI)))
def test_check_lipinski(props):
    assert old.ADMETFilter.check_lipinski(props) == new.ADMETFilter.check_lipinski(props)


FALLBACK_TEXTS = {
    "all_props": BODY + "MW 300.5\nLogP: 2.5\nHBD 1\nHBA 4\n" + PAD,
    "molwt_logp_upper": BODY + "MolWt 12.5\nLOGP -1.25\nHBD 0\nHBCount 3\n" + PAD,
    "missing_field": BODY + "MW 300.5\nLogP 2.5\nHBD 1\n" + PAD,
    "malformed_value": BODY + "MW abc\nLogP 2.5\nHBD 1\nHBA 3\n" + PAD,
    "later_overrides": BODY + "MW 1\nMW 2\nHBA 3\nHBA 4\nLogP 1\nHBD 1\n" + PAD,
    "header_name": "  mol name \n" + BODY.split("\n", 1)[1] + "MW 1\nLogP 1\nHBD 1\nHBA 1\n" + PAD,
    "blank_title": "\n  prog\n\n  1  0\n" + COORD + "M  END\nMW 1\nLogP 1\nHBD 1\nHBA 1\n" + PAD,
    "non_ascii": "näme\n  prog\n\n  1  0\n" + COORD + "M  END\nMW 1\nLogP 1\nHBD 1\nHBA 1 é\nHBA 7\n" + PAD,
    "data_block_style": BODY + "> <MolWt>\n180.16\n> <LogP>\n1.2\n" + PAD,
    "no_props": BODY + PAD,
}


@pytest.mark.parametrize("case", sorted(FALLBACK_TEXTS))
def test_parse_fallback_matches_reference(tmp_path, caplog, monkeypatch, case):
    _fake_obabel(monkeypatch, returncode=1)
    p = _sdf(tmp_path, FALLBACK_TEXTS[case])
    o, n = [], []
    for mod, sink in ((old, o), (new, n)):
        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            sink.append(mod.ADMETFilter.parse_sdf_properties(p))
        sink.append([(r.levelno, r.getMessage()) for r in caplog.records])
    assert o == n


def test_parse_fallback_unreadable_encoding(tmp_path, caplog, monkeypatch):
    _fake_obabel(monkeypatch, returncode=1)
    p = tmp_path / "l.sdf"
    p.write_bytes((BODY + "MW 1\nLogP 1\nHBD 1\nHBA 1\n" + PAD).replace("name", "n\xe9me").encode("latin-1"))
    res = []
    for mod in (old, new):
        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            res.append((mod.ADMETFilter.parse_sdf_properties(str(p)),
                        [r.getMessage() for r in caplog.records]))
    assert res[0] == res[1]


@pytest.mark.parametrize("case", sorted(set(SDF_CASES) - {"valid"}))
def test_parse_invalid_sdf_logs_match(tmp_path, caplog, monkeypatch, case):
    _fake_obabel(monkeypatch, stdout=GOOD_OUT)
    p = _sdf(tmp_path, SDF_CASES[case])
    res = []
    for mod in (old, new):
        caplog.clear()
        with caplog.at_level(logging.DEBUG):
            res.append((mod.ADMETFilter.parse_sdf_properties(p),
                        [(r.levelno, r.getMessage()) for r in caplog.records]))
    assert res[0] == res[1]


def test_parse_with_obabel_matches_reference(tmp_path, caplog, monkeypatch):
    _fake_obabel(monkeypatch, stdout=GOOD_OUT)
    p = _sdf(tmp_path, BODY + PAD)
    assert old.ADMETFilter.parse_sdf_properties(p) == new.ADMETFilter.parse_sdf_properties(p)


def test_zero_hba_is_not_unset(tmp_path, monkeypatch):
    # Approved fix: the original treated a first HBA of 0.0 as unset and let a
    # later HBA line overwrite it. Everything else about the result is equal.
    _fake_obabel(monkeypatch, returncode=1)
    p = _sdf(tmp_path, BODY + "MW 1\nLogP 1\nHBD 1\nHBA 0\nHBCount 5\n" + PAD)
    o = old.ADMETFilter.parse_sdf_properties(p)
    n = new.ADMETFilter.parse_sdf_properties(p)
    assert o["hba"] == 5.0 and n["hba"] == 0.0
    assert {**o, "hba": 0.0} == n
