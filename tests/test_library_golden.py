"""Pins the rewritten library.py against the frozen pre-rewrite copy.

Both versions run the same inputs in sibling directories; return values,
every written file, INFO+ log records, and the argv of every external command
must match. The only differences are the approved ones asserted explicitly:
fewer descriptor runs, the utf-8 marker-file write, and the PubChem JSON
shape guards.
"""
import json
import logging
import os
import subprocess
from types import SimpleNamespace
from urllib.parse import quote

import pytest

import library_reference as old
import runner
from vspipeline import library as new

ATOM = "ATOM      1  C   LIG A   1       0.000   0.000   0.000  0.00  0.00    -0.100 C\n"
PDBQT_OK = ("ROOT\n" + ATOM + "ENDROOT\nTORSDOF 0\n").encode()


def _mol(z=0.5, extra=""):
    return (f"mol\n  prog\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n"
            f"    0.0000    0.0000{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0\n"
            f"M  END\n{extra}$$$$\n")


class Env:
    def __init__(self, tmp_path, monkeypatch, caplog):
        self.tmp, self.mp, self.caplog = tmp_path, monkeypatch, caplog
        self.desc_calls = []
        self.http = {}
        self.side = None
        self.calls = []

        def fake_desc(cmd, **kw):
            text = open(cmd[1], errors="ignore").read()
            self.desc_calls.append(self._n(cmd[1]))
            if "OBFAIL" in text:
                return SimpleNamespace(returncode=1, stdout="", stderr="x")
            mw = 600 if "MWHIGH" in text else 300
            return SimpleNamespace(returncode=0, stderr="",
                                   stdout=f"CCO\tn\t{mw}\t2.0\t60.0\t3\t1\t2\n")

        def fake_run(cmd, capture=False, extra_env=None):
            self.calls.append((self._n(cmd), extra_env))
            inp = cmd[2]
            src = os.path.basename(inp)
            if "failconv" in src and "-opdbqt" in cmd:
                raise RuntimeError("conv boom é")
            if "failmin" in src and "--minimize" in cmd:
                raise RuntimeError("min boom")
            out = cmd[cmd.index("-O") + 1]
            with open(out, "w", encoding="utf-8") as f:
                if "emptyout" not in src:
                    f.write(open(inp, errors="ignore").read()
                            if out.endswith(".sdf") else ATOM)

        def fake_http(url):
            for key, val in self.http.items():
                if key in url:
                    if isinstance(val, Exception):
                        raise val
                    return val
            raise IOError("404")

        monkeypatch.setattr(subprocess, "run", fake_desc)
        monkeypatch.setattr(runner, "run", fake_run)
        monkeypatch.setattr(runner, "_http_get_bytes", fake_http)
        monkeypatch.setattr(
            runner, "_ensure_pdbqt_has_charges",
            lambda p: self.calls.append(("ensure", self._n(p))) or "nocharge" not in p)
        monkeypatch.setattr(
            runner, "_fix_pdbqt_charges",
            lambda p, s: self.calls.append(("fix", self._n(p), self._n(s))))

    def _n(self, v):
        if isinstance(v, (list, tuple)):
            return [self._n(x) for x in v]
        return v.replace(str(self.side), "<T>") if isinstance(v, str) else v

    def _tree(self, root):
        out = {}
        for d, _, fs in os.walk(root):
            for f in fs:
                p = os.path.join(d, f)
                out[os.path.relpath(p, self.side)] = open(p, "rb").read().replace(
                    str(self.side).encode(), b"<T>")
        return dict(sorted(out.items()))

    def drive(self, mod, name, files, call, mgr_kw=None):
        self.n = getattr(self, "n", 0) + 1
        self.side = self.tmp / f"{name}{self.n}"
        (self.side / "in").mkdir(parents=True)
        for rel, data in files.items():
            p = self.side / "in" / rel
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(data if isinstance(data, bytes) else data.encode())
        self.calls, self.desc_calls = [], []
        self.caplog.clear()
        lm = mod.LibraryManager(str(self.side / "out"), str(self.side / "in"),
                                **(mgr_kw or {}))
        with self.caplog.at_level(logging.DEBUG):
            try:
                res = ("ok", self._n(call(lm)))
            except Exception as e:  # noqa: BLE001
                res = ("exc", type(e).__name__, self._n(str(e)))
        logs = [(r.levelno, self._n(r.getMessage())) for r in self.caplog.records
                if r.levelno >= logging.INFO or r.name.endswith("library")
                or r.name.endswith("library_reference")]
        return dict(res=res, logs=logs, calls=list(self.calls),
                    tree=self._tree(self.side / "out"), inputs=self._tree(self.side / "in"),
                    desc=len(self.desc_calls),
                    meta=json.loads(json.dumps(lm.metadata).replace(str(self.side), "<T>")))

    def both(self, files, call, **kw):
        return (self.drive(old, "old", files, call, **kw),
                self.drive(new, "new", files, call, **kw))


@pytest.fixture
def env(tmp_path, monkeypatch, caplog):
    return Env(tmp_path, monkeypatch, caplog)


def _same(o, n, desc_delta=0):
    assert o["desc"] - n["desc"] == desc_delta
    o, n = dict(o), dict(n)
    o.pop("desc"), n.pop("desc")
    assert o == n


def _reused(o):
    """SDFs converted after an ADMET parse: the rewrite skips their second parse."""
    return sum(1 for c in o["calls"] if "-isdf" in c[0] and "-opdbqt" in c[0])


def _local(**kw):
    return lambda lm: lm.prepare_local(**kw)


LOCAL_FILES = {
    "a.sdf": _mol(), "flat.sdf": _mol(0.0), "dir/b.SDF": _mol(),
    "ligand.pdbqt": PDBQT_OK, "rec.pdbqt": ATOM.encode(),
    "m.mol2": "@<TRIPOS>MOLECULE\n", "nocharge_m.mol2": "x", "p.pdb": ATOM,
    "failconv_p.pdb": ATOM, "emptyout_q.pdb": ATOM, "notes.txt": "x",
    "a.mol2": "dup of a.sdf stem",
    "high.sdf": _mol(extra="MWHIGH\n"), "bad.sdf": "garbage",
    "obfail.sdf": _mol(extra="OBFAIL\nMW 300\nLogP 2\nHBD 1\nHBA 2\n"),
    "obfail_incomplete.sdf": _mol(extra="OBFAIL\nMW 300\n"),
    "failmin.sdf": _mol(), "failconv.sdf": _mol(), "nocharge.sdf": _mol(),
    "ünï.sdf": _mol(),
}


@pytest.mark.parametrize("apply_admet", [True, False])
@pytest.mark.parametrize("minimize", [True, False])
def test_prepare_local_mixed_everything(env, apply_admet, minimize):
    o, n = env.both(LOCAL_FILES, _local(apply_admet=apply_admet),
                    mgr_kw=dict(minimize=minimize, minimize_steps=7))
    assert o["res"][0] == "ok"
    assert o["meta"], "scenario must exercise metadata"
    # The rewrite reuses the descriptors parsed for the ADMET check instead of
    # running Open Babel a second time on every SDF that passed it.
    reused = sum(1 for c in o["calls"] if "-isdf" in c[0] and "-opdbqt" in c[0]) if apply_admet else 0
    _same(o, n, desc_delta=reused if apply_admet else 0)


@pytest.mark.parametrize("files", [
    {}, {"x.txt": "x"}, {"a.pdbqt": PDBQT_OK}, {"a.pdbqt": b""},
    {"a.mol2": "x"}, {"a.pdb": ATOM}, {"a.sdf": "garbage"},
    {"a.pdbqt": PDBQT_OK, "sub/a.pdbqt": PDBQT_OK},
    {"a.pdbqt": b"\xff\xfe\x00bad bytes\n", "b.pdbqt": b"   \n\n"},
    {"A.PDBQT": PDBQT_OK, "B.Mol2": "x"},
    {".sdf": _mol(), "x.tar.sdf": _mol()},
    {"sdf": _mol(), "pdbqt": PDBQT_OK, "x.sdf.bak": _mol(), "mol2": "x", "pdb": ATOM},
], ids=range(12))
def test_prepare_local_small_cases(env, files):
    o, n = env.both(files, _local())
    _same(o, n, desc_delta=sum(1 for c in o["calls"] if "-isdf" in c[0] and "-opdbqt" in c[0]))


def test_prepare_local_single_file_inputs(env):
    for fname, data in (("one.sdf", _mol()), ("one.pdbqt", PDBQT_OK), ("one.mol2", "x"),
                        ("one.pdb", ATOM), ("one.txt", "x")):
        def call(lm, f=fname):
            lm.ligands_input_dir = os.path.join(lm.ligands_input_dir, f)
            return lm.prepare_local()
        o, n = env.both({fname: data}, call)
        _same(o, n, desc_delta=1 if fname == "one.sdf" else 0)


def test_prepare_local_missing_dir(env):
    def call(lm):
        lm.ligands_input_dir = lm.ligands_input_dir + "_nope"
        return lm.prepare_local()
    o, n = env.both({}, call)
    _same(o, n)
    assert o["res"][0] == "exc"


def test_prepare_local_sdf_aliases(env):
    assert new.LibraryManager._prepare_local_sdf is new.LibraryManager.prepare_local


def test_prepare_sdf_to_pdbqt_direct_calls(env):
    files = {"s.sdf": _mol(), "emptyout.sdf": _mol(), "failconv.sdf": _mol(),
             "nocharge.sdf": _mol(), "failmin.sdf": _mol(), "s3.sdf": _mol(extra="OBFAIL\n")}
    for name in files:
        stem = name[:-4]

        def call(lm, name=name, stem=stem):
            sdf = os.path.join(lm.ligands_input_dir, name)
            return lm._prepare_sdf_to_pdbqt(sdf, os.path.join(lm.lib_dir, stem + ".pdbqt"), stem)
        for minimize in (True, False):
            o, n = env.both(files, call, mgr_kw=dict(minimize=minimize))
            _same(o, n)


def test_prepare_sdf_to_pdbqt_props_hint_skips_second_parse(env):
    seen = []
    orig = runner.ADMETFilter.parse_sdf_properties
    env.mp.setattr(runner.ADMETFilter, "parse_sdf_properties",
                   staticmethod(lambda f: seen.append(f) or orig(f)))
    env.drive(new, "new", {"a.sdf": _mol()}, _local())
    assert len(seen) == 1
    seen.clear()
    env.drive(old, "old", {"a.sdf": _mol()}, _local())
    assert len(seen) == 2


def test_prepare_sdf_to_pdbqt_metadata_values(env):
    props = {"mw": 0.0, "logp": 0.0, "tpsa": 0.0, "rotors": 0, "hbd": 0, "hba": 0}
    env.mp.setattr(runner.ADMETFilter, "parse_sdf_properties", staticmethod(lambda f: dict(props)))
    for p in (props, None, {}, {"mw": None, "tpsa": None}):
        env.mp.setattr(runner.ADMETFilter, "parse_sdf_properties",
                       staticmethod(lambda f, p=p: None if p is None else dict(p)))
        o, n = env.both({"a.sdf": _mol()}, lambda lm: lm._prepare_sdf_to_pdbqt(
            os.path.join(lm.ligands_input_dir, "a.sdf"),
            os.path.join(lm.lib_dir, "a.pdbqt"), "a"))
        _same(o, n)


def test_failure_marker_is_written_as_utf8(env):
    # Approved fix: the marker file is written with encoding="utf-8". Under an
    # ASCII locale the original raised UnicodeEncodeError from the handler,
    # hiding the real conversion error.
    def ascii_open(file, mode="r", *a, **kw):
        if "b" not in mode:
            kw.setdefault("encoding", "ascii")
        return open(file, mode, *a, **kw)
    for mod in (old, new):
        env.mp.setattr(mod, "open", ascii_open, raising=False)
    files = {"failconv.sdf": _mol()}

    def call(lm):
        return lm._prepare_sdf_to_pdbqt(os.path.join(lm.ligands_input_dir, "failconv.sdf"),
                                        os.path.join(lm.lib_dir, "failconv.pdbqt"), "failconv")
    o, n = env.both(files, call, mgr_kw=dict(minimize=False))
    assert o["res"][:2] == ("exc", "UnicodeEncodeError")
    assert n["res"] == ("exc", "RuntimeError", "conv boom é")
    assert n["tree"]["out/ligands/failconv.pdbqt"] == \
        "# Error converting failconv: conv boom é\n".encode()


def test_save_metadata(env):
    def call(lm):
        lm.metadata = {"é": {"mw": 0.0, "x": None, "n": "ü☃"}}
        lm._save_metadata()
        lm.metadata_file = os.path.join(lm.outdir, "no", "such", "dir", "m.json")
        lm._save_metadata()
    o, n = env.both({}, call)
    _same(o, n)
    assert json.loads(n["tree"]["out/ligand_metadata.json"])["é"]["n"] == "ü☃"


SDF_FILES = {
    "ok.sdf": _mol(), "flat.sdf": _mol(0.0), "ü.sdf": _mol(0.0001), "tiny.sdf": "x",
    "neg.sdf": _mol(-0.3), "z005.sdf": _mol(0.005), "z2e4.sdf": _mol(0.0002), "trunc.sdf": "a\nb\nc\n  3", "short.sdf": "a\nb\nc\n  2  0\n 0 0 0\n",
    "blank.sdf": "", "latin.sdf": b"\xe9\n\n\n  1\n" + b"x" * 40,
}


def test_sdf_has_3d_coords(tmp_path):
    for name, data in SDF_FILES.items():
        p = tmp_path / name
        p.write_bytes(data if isinstance(data, bytes) else data.encode())
        assert old._sdf_has_3d_coords(str(p)) == new._sdf_has_3d_coords(str(p)), name
    assert new._sdf_has_3d_coords(str(tmp_path / "missing")) is False
    assert new._sdf_has_3d_coords(str(tmp_path)) is False


PDBQT_FILES = {
    "ok": PDBQT_OK, "receptor": ATOM.encode(), "no_atoms": b"ROOT\nTORSDOF 0\n",
    "no_root": (ATOM + "TORSDOF 0\n").encode(), "no_tors": ("ROOT\n" + ATOM).encode(),
    "het": b"ROOT\nHETATM x\nTORSDOF 1\n", "empty": b"", "blank": b"\n  \n\t\n",
    "binary": b"\xff\xfe\x00ATOM\n\x80\x81", "crlf": b"ROOT\r\nATOM x\r\nTORSDOF 0\r\n",
    "lower": b"root\natom\ntorsdof 0\n",
}


def test_ligand_pdbqt_problem(tmp_path):
    for name, data in PDBQT_FILES.items():
        p = tmp_path / name
        p.write_bytes(data)
        assert old._ligand_pdbqt_problem(str(p)) == new._ligand_pdbqt_problem(str(p)), name
    assert new._ligand_pdbqt_problem(str(tmp_path / "nope")).startswith("Unreadable PDBQT")
    assert old._ligand_pdbqt_problem(str(tmp_path / "nope")) == \
        new._ligand_pdbqt_problem(str(tmp_path / "nope"))
    assert old._ligand_pdbqt_problem(str(tmp_path)) == new._ligand_pdbqt_problem(str(tmp_path))


def _cid_payload(*cids):
    return json.dumps({"IdentifierList": {"CID": list(cids)}}).encode()


def _prop_payload(**props):
    return json.dumps({"PropertyTable": {"Properties": [props]}}).encode()


CID_PAYLOADS = {
    "ok": _cid_payload(2244, 5), "empty": _cid_payload(), "no_list": b"{}",
    "list_none": b'{"IdentifierList": null}', "no_cid": b'{"IdentifierList": {}}',
    "bad_json": b"<html>", "invalid_utf8": b"\xff\xfe", "cid_zero": _cid_payload(0),
    "str_cids": _cid_payload("12", "13"), "http_error": IOError("500"),
}


@pytest.mark.parametrize("case", sorted(CID_PAYLOADS))
def test_pubchem_cid_for_name(env, case):
    env.http = {"/compound/name/": CID_PAYLOADS[case]}
    o, n = env.both({}, lambda lm: lm._pubchem_cid_for_name("a b/ü"))
    _same(o, n)


@pytest.mark.parametrize("payload", [b"[]", b"null", b"5", b'{"IdentifierList": {"CID": 5}}'])
def test_pubchem_cid_for_name_wrong_shape_no_longer_crashes(env, payload):
    # Approved fix: a reply that is valid JSON but not the expected shape used
    # to raise AttributeError/TypeError out of the lookup; it now yields [].
    env.http = {"/compound/name/": payload}
    o, n = env.both({}, lambda lm: lm._pubchem_cid_for_name("x"))
    assert o["res"][0] == "exc" and n["res"] == ("ok", [])


PROP_PAYLOADS = {
    "ok": _prop_payload(MolecularWeight="180.16", XLogP=1.2),
    "no_xlogp": _prop_payload(MolecularWeight="180.16"), "empty_props": _prop_payload(),
    "no_table": b"{}", "empty_list": b'{"PropertyTable": {"Properties": []}}',
    "bad_json": b"nope", "http_error": IOError("x"),
}


@pytest.mark.parametrize("case", sorted(PROP_PAYLOADS))
def test_pubchem_properties(env, case):
    env.http = {"/property/": PROP_PAYLOADS[case]}
    o, n = env.both({}, lambda lm: lm._pubchem_properties("1"))
    _same(o, n)


@pytest.mark.parametrize("payload,old_result", [
    (b"null", "exc"), (b"[]", "exc"), (b'{"PropertyTable": null}', "exc"),
    (b'{"PropertyTable": {"Properties": null}}', "exc"),
    (b'{"PropertyTable": {"Properties": ["x"]}}', ("ok", "x")),
])
def test_pubchem_properties_wrong_shape(env, payload, old_result):
    # Approved fix: non-dict / null shapes return None instead of raising
    # TypeError or handing a non-dict to the MW/XLogP filter.
    env.http = {"/property/": payload}
    o, n = env.both({}, lambda lm: lm._pubchem_properties("1"))
    assert (o["res"][0] if old_result == "exc" else o["res"]) == old_result
    assert n["res"] == ("ok", None)


def test_pubchem_download_sdf_writes_bytes(env):
    env.http = {"/SDF": b"\x00\xffraw"}
    o, n = env.both({}, lambda lm: lm._pubchem_download_sdf("9", os.path.join(lm.lib_dir, "x.sdf")))
    _same(o, n)
    env.http = {"/SDF": IOError("x")}
    _same(*env.both({}, lambda lm: lm._pubchem_download_sdf("9", os.path.join(lm.lib_dir, "x.sdf"))))


def _catalogue(env, names, mw=None, valid=True, **sdf_kw):
    """Name -> CID 1000+i and per-CID SDF/properties for the given names."""
    http = {}
    for i, name in enumerate(names):
        cid = 1000 + i
        http[f"/compound/name/{quote(name)}/cids"] = _cid_payload(cid, 7)
        http[f"/compound/cid/{cid}/SDF"] = (_mol(**sdf_kw) if valid else "x").encode()
        http[f"/compound/cid/{cid}/property/"] = _prop_payload(
            **(mw(name) if mw else {"MolecularWeight": "300", "XLogP": 2}))
    env.http = http


FDA = old.LibraryManager.FDA_DRUG_NAMES


def test_fda_names_unchanged():
    assert new.LibraryManager.FDA_DRUG_NAMES == FDA
    assert new.LibraryManager.FALLBACK_LIBRARY_NAMES == FDA
    assert new.LibraryManager.MAX_COMPOUNDS == 20


@pytest.mark.parametrize("apply_admet", [True, False])
@pytest.mark.parametrize("minimize", [True, False])
def test_create_fda_library(env, apply_admet, minimize):
    _catalogue(env, FDA[:5] + FDA[6:30])
    o, n = env.both({}, lambda lm: lm.create_fda_library(apply_admet=apply_admet),
                    mgr_kw=dict(minimize=minimize))
    assert len(o["res"][1]) == 20 and any("Reached 20" in m for _, m in o["logs"])
    assert o["meta"]
    _same(o, n, desc_delta=20 if apply_admet else 0)


def test_create_fda_library_partial_failures(env):
    names = FDA[:6]
    _catalogue(env, names)
    env.http[f"/compound/cid/1001/SDF"] = IOError("x")
    env.http[f"/compound/cid/1002/SDF"] = b"404 not found " * 3
    env.http[f"/compound/cid/1003/SDF"] = _mol(extra="MWHIGH\n").encode()
    o, n = env.both({}, lambda lm: lm.create_fda_library())
    assert o["res"][0] == "ok"
    _same(o, n, desc_delta=len(o["res"][1]))


def test_create_fda_library_nothing_found_falls_back_to_local(env):
    o, n = env.both({"a.pdbqt": PDBQT_OK}, lambda lm: lm.create_fda_library())
    assert o["res"][0] == "ok"
    _same(o, n)
    o, n = env.both({}, lambda lm: lm.create_fda_library())
    assert o["res"][0] == "exc"
    _same(o, n)


@pytest.mark.parametrize("kwargs", [
    {}, dict(mw_min=0, mw_max=10), dict(logp_max=0), dict(logp_max=1.5),
    dict(mw_min=300, mw_max=300), dict(apply_admet=False),
])
def test_create_custom_library(env, kwargs):
    def mw(name):
        i = FDA.index(name)
        return {"MolecularWeight": str(100 + 30 * i), "XLogP": (i % 5) - 1.0 if i % 7 else None}
    _catalogue(env, FDA[:30], mw=mw)
    env.http["/compound/cid/1003/property/"] = b"junk"
    env.http["/compound/cid/1004/property/"] = _prop_payload(XLogP=1)
    env.http["/compound/cid/1005/property/"] = _prop_payload(MolecularWeight="abc")
    env.http["/compound/cid/1006/property/"] = _prop_payload(MolecularWeight=None, XLogP=2)
    env.http["/compound/cid/1007/property/"] = _prop_payload(MolecularWeight=300, XLogP="x")
    o, n = env.both({"fallback.pdbqt": PDBQT_OK}, lambda lm: lm.create_custom_library(**kwargs))
    _same(o, n, desc_delta=_reused(o) if kwargs.get("apply_admet", True) else 0)


def test_create_custom_library_zero_valued_logp_is_kept(env):
    _catalogue(env, FDA[:2], mw=lambda n: {"MolecularWeight": 300.0, "XLogP": 0.0})
    o, n = env.both({}, lambda lm: lm.create_custom_library(logp_max=0))
    assert len(o["res"][1]) == 2
    _same(o, n, desc_delta=2)


def test_create_custom_library_cap_and_log_order(env):
    _catalogue(env, FDA[:30])
    o, n = env.both({}, lambda lm: lm.create_custom_library(apply_admet=False))
    assert any("Reached 20" in m for _, m in o["logs"])
    _same(o, n)


def test_pubchem_rest_override(env):
    env.mp.setenv("PUBCHEM_REST", "https://mirror.example/pug")
    urls = []
    env.mp.setattr(runner, "_http_get_bytes", lambda u: urls.append(u) or _cid_payload(1))
    for mod in (old, new):
        mod.LibraryManager(str(env.tmp / "o"), str(env.tmp))._pubchem_cid_for_name("aspirin")
    assert urls[0] == urls[1] == "https://mirror.example/pug/compound/name/aspirin/cids/JSON"
