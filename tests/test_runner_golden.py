"""Pins runner.main() against the frozen pre-rewrite copy.

Both modules run the same scenario with every heavy collaborator stubbed
(main() reads them from its own module namespace at call time). The log
transcript, the stub call sequence, the files written and the exit code must
be identical. The only approved difference is the encoding of the files
runner writes itself, asserted separately.
"""
import builtins
import logging
import os
import shutil

import pytest

import runner
import runner_reference as reference

GRID = (1.5, 2.5, 3.5, 20.0, 22.0, 24.0)


class _Recorder:
    def __init__(self, scenario, out):
        self.calls, self.scenario, self.out = [], scenario, out

    def stubs(self):
        calls, sc, out = self.calls, self.scenario, self.out

        class Library:
            metadata_file = os.path.join(out, "ligand_metadata.json")

            def __init__(self, *args, **kwargs):
                calls.append(("LibraryManager", args, kwargs))

            def _ligands(self, kind, **kwargs):
                calls.append((kind, kwargs))
                return sc.get("ligands", ["ligA", "ligB", "ligC"])

            def prepare_local(self, **kw):
                return self._ligands("prepare_local", **kw)

            def create_fda_library(self, **kw):
                return self._ligands("create_fda_library", **kw)

            def create_custom_library(self, **kw):
                return self._ligands("create_custom_library", **kw)

        class Protein:
            pocket_summary_file = os.path.join(out, "pocket_summary.txt")
            grid_box_script = os.path.join(out, "grid_box.pml")
            grid_conf = os.path.join(out, "grid.conf")
            receptor_pdbqt = os.path.join(out, "receptor.pdbqt")
            pdb_file = os.path.join(out, "input.pdb")

            def __init__(self, *args):
                calls.append(("ProteinPreparation", args))
                for name in sc.get("create", []):
                    open(os.path.join(out, name), "w").close()

            def validate(self):
                calls.append(("validate",))

            def select_chain(self):
                calls.append(("select_chain",))
                return "A"

            def prepare_receptor(self, chain, keep_hetero=False):
                calls.append(("prepare_receptor", chain, keep_hetero))

            def centroid_grid(self, padding):
                calls.append(("centroid_grid", padding))
                return GRID

            def detect_pocket(self, pocket_spec=None, padding=None):
                calls.append(("detect_pocket", pocket_spec, padding))
                return GRID

            def frame_offset(self):
                return (10.0, 20.0, 30.0)

            def write_grid(self, *grid):
                calls.append(("write_grid", grid))

            def rebuild_receptor_keep_hetatm(self, residues):
                calls.append(("rebuild_receptor_keep_hetatm", residues))

        class Analyzer:
            csv_file = os.path.join(out, "ranking.csv")
            results_file = os.path.join(out, "results.txt")
            top_hits_file = os.path.join(out, "Top_hits.txt")
            metrics_file = os.path.join(out, "metrics.txt")

            def __init__(self, *args, **kwargs):
                calls.append(("ResultsAnalyzer", args, kwargs))

            def save_ranking(self, results, **kwargs):
                calls.append(("save_ranking", results, kwargs))

            def save_metrics_report(self, *args):
                calls.append(("save_metrics_report", args))

        class Checkpoint:
            completed = sc.get("completed", ["ligA"])

        def record(name, result):
            def stub(*args, **kwargs):
                calls.append((name, args, kwargs))
                if isinstance(result, BaseException):
                    raise result
                return result
            return stub

        results = sc.get("results", [("ligA", -7.5), ("ligB", None), ("ligC", -6.1)])
        return {
            "LibraryManager": Library, "ProteinPreparation": Protein,
            "ResultsAnalyzer": Analyzer,
            "detect_water_molecules": record("detect_water_molecules", sc.get("waters", [])),
            "detect_metal_ions": record("detect_metal_ions", sc.get("metals", [])),
            "detect_cofactors": record("detect_cofactors", sc.get("cofactors", [])),
            "detect_flexible_residues": record("detect_flexible_residues", sc.get("auto_flex", [])),
            "build_flexible_residue_pdbqt": record("build_flexible_residue_pdbqt", sc.get("flex_file", "flex.pdbqt")),
            "_remove_residues_from_pdbqt": record("_remove_residues_from_pdbqt", "rigid.pdbqt"),
            "dock_all": record("dock_all", sc["dock_error"] if "dock_error" in sc
                               else (results, Checkpoint(), {"ligA": {"status": "OK"}})),
            "_run_smina_scoring": record("_run_smina_scoring", sc.get("smina_scores", {})),
            "cluster_poses": record("cluster_poses", sc.get("clusters", {})),
            "generate_html_report": record("generate_html_report", None),
            "_log_tool_version": record("_log_tool_version", None),
            "mp_cpu_count": lambda: 8,
            "SMINA": sc.get("smina", "smina"),
        }


def _run(module, scenario, tmp_path, monkeypatch, caplog):
    out = str(tmp_path / "out")
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    recorder = _Recorder(scenario, out)
    for name, value in recorder.stubs().items():
        monkeypatch.setattr(module, name, value)
    monkeypatch.setattr("sys.argv", ["runner", "-r", "rec.pdb", "-l", "lib.sdf",
                                     "-o", out, *scenario["argv"]])
    caplog.clear()
    caplog.set_level(logging.DEBUG)
    try:
        module.main()
        code = None
    except SystemExit as exc:
        code = exc.code
    files = {}
    for root, _, names in os.walk(out):
        for name in names:
            path = os.path.join(root, name)
            with open(path, "rb") as f:
                files[os.path.relpath(path, out)] = f.read()
    logs = [(r.levelname, r.getMessage()) for r in caplog.records
            if r.name in ("runner", "runner_reference")]
    state = (module.VINA, module.VINA_PRIMARY, module.VINA_FALLBACK, module.COMMAND_TIMEOUT)
    return {"logs": logs, "calls": recorder.calls, "files": files, "code": code, "state": state}


SMINA_SCORES = {"ligA": -8.0, "ligC": -5.9, "ligZ": -9.9}
CLUSTERS = {"ligA": [{"id": 0, "poses": [1, 2, 3]}, {"id": 1, "poses": [4]}]}
METALS = [{"name": "ZN", "element": "ZN", "chain": "A", "resnum": 301, "resname": "ZN"}]
COFACTORS = [{"name": "NAD", "chain": "B", "resnum": 500}]
WATERS = [{"chain": "A", "resnum": 12, "resname": "HOH"}, {"chain": "A", "resnum": 12, "resname": "HOH"}]

SCENARIOS = {
    "defaults": {"argv": []},
    "defaults_all_outputs_exist": {
        "argv": [], "create": ["pocket_summary.txt", "grid_box.pml", "ligand_metadata.json"]},
    "fda_library_no_admet": {"argv": ["--library", "fda", "--no-admet", "--no-minimize",
                                      "--minimize-steps", "10", "--chain", "B", "--keep-hetero"]},
    "custom_library_centroid": {"argv": ["--library", "custom", "--mw-min", "150", "--no-fpocket",
                                         "--padding", "4", "--pockets", "2,3"]},
    "explicit_grid_and_odd_size": {"argv": ["--grid-center", "1,2,3", "--grid-size", "10,45,20"]},
    "phase2_everything": {
        "argv": ["--keep-waters", "--detect-metals", "--detect-cofactors", "--water-distance", "3.5"],
        "waters": WATERS, "metals": METALS, "cofactors": COFACTORS},
    "phase2_nothing_found": {
        "argv": ["--keep-waters", "--detect-metals", "--detect-cofactors"]},
    "flexible_listed": {"argv": ["--flexibility", "5", "--flexible-residues", "A45, B7,,"]},
    "flexible_auto": {"argv": ["--flexibility", "3", "--auto-flexible", "4"],
                      "auto_flex": ["A1", "A2"]},
    "flexible_no_residues": {"argv": ["--flexibility", "2"]},
    "flexible_build_fails": {"argv": ["--flexibility", "5", "--flexible-residues", "A45"],
                             "flex_file": None},
    "flexibility_zero": {"argv": ["--flexibility", "0", "--flexible-residues", "A45"]},
    "consensus": {"argv": ["--consensus"], "smina_scores": SMINA_SCORES,
                  "results": [("ligA", -7.5), ("ligB", None), ("ligC", -6.1), ("ligéα", -5.0)]},
    "consensus_unicode_pair": {
        "argv": ["--consensus"], "smina_scores": {"ligéα": -5.5, "ligA": -7.9},
        "results": [("ligA", -7.5), ("ligéα", -5.0)]},
    "consensus_without_smina": {"argv": ["--consensus"], "smina": None},
    "smina_only": {"argv": ["--smina-only"], "smina_scores": SMINA_SCORES},
    "smina_only_empty": {"argv": ["--smina-only"], "smina_scores": {}},
    "smina_only_missing_binary": {"argv": ["--smina-only"], "smina": None},
    "cluster_poses": {"argv": ["--cluster-poses", "--rmsd-threshold", "1.5", "--no-html-report"],
                      "clusters": CLUSTERS},
    "cluster_and_report": {"argv": ["--cluster-poses"], "clusters": CLUSTERS},
    "no_html_no_cluster": {"argv": ["--no-html-report"]},
    "resume_off": {"argv": ["--no-resume", "--seed", "7", "--threads", "2", "--top-n", "5",
                            "--vina-extra=--a=1", "--vina-extra=--b"]},
    "processes_all_cores": {"argv": ["-p", "0"]},
    "processes_fraction": {"argv": ["-p", "-4"]},
    "processes_minus_one": {"argv": ["-p", "-1"]},
    "grid_size_on_the_bounds": {"argv": ["--grid-size", "15,40,40.5"]},
    "processes_fraction_to_zero": {"argv": ["-p", "-64"]},
    "vina_bin_and_timeout": {"argv": ["--vina-bin", "/opt/vina", "--timeout", "77"]},
    "no_ligands_fails": {"argv": [], "ligands": []},
    "docking_fails": {"argv": [], "dock_error": RuntimeError("vina exploded")},
    "interrupted": {"argv": [], "dock_error": KeyboardInterrupt()},
}


@pytest.mark.parametrize("name", sorted(SCENARIOS))
def test_main_matches_reference(name, tmp_path, monkeypatch, caplog):
    scenario = SCENARIOS[name]
    before = _run(reference, scenario, tmp_path, monkeypatch, caplog)
    after = _run(runner, scenario, tmp_path, monkeypatch, caplog)
    assert after["logs"] == before["logs"]
    assert after["calls"] == before["calls"]
    assert after["files"] == before["files"]
    assert after["code"] == before["code"]
    assert after["state"] == before["state"]
    assert before["logs"], "scenario produced no log output"


def test_scenarios_exercise_the_branches_that_matter(tmp_path, monkeypatch, caplog):
    """Guards the harness itself: the pinned transcripts must contain the output paths."""
    def logs(name):
        return [m for _, m in _run(runner, SCENARIOS[name], tmp_path, monkeypatch, caplog)["logs"]]
    assert any("Consensus ranking saved" in m for m in logs("consensus"))
    assert any("SMINA-only ranking saved" in m for m in logs("smina_only"))
    assert any("Clustering saved to" in m for m in logs("cluster_poses"))
    assert any("outside typical range" in m for m in logs("explicit_grid_and_odd_size"))
    assert any("Pipeline failed" in m for m in logs("docking_fails"))
    assert any("Pipeline interrupted" in m for m in logs("interrupted"))
    run = _run(runner, SCENARIOS["consensus_unicode_pair"], tmp_path, monkeypatch, caplog)
    assert "ligéα".encode("utf-8") in run["files"]["consensus_ranking.csv"]


def test_rmsd_threshold_reaches_the_report(tmp_path, monkeypatch, caplog):
    run = _run(runner, {"argv": ["--rmsd-threshold", "1.25"]}, tmp_path, monkeypatch, caplog)
    report_call = next(c for c in run["calls"] if c[0] == "generate_html_report")
    assert report_call[2]["rmsd_threshold"] == 1.25


@pytest.mark.parametrize("module", [reference, runner], ids=["reference", "rewrite"])
def test_verbose_failure_logs_a_traceback(module, tmp_path, monkeypatch, caplog):
    run = _run(module, {"argv": ["-v"], "ligands": []}, tmp_path, monkeypatch, caplog)
    assert run["code"] == 1
    assert any("Traceback" in m for _, m in run["logs"])


def test_runner_writes_its_own_files_as_utf8(tmp_path, monkeypatch, caplog):
    opened = []
    real_open = builtins.open

    def spy(file, mode="r", *args, **kwargs):
        if "w" in mode or "a" in mode:
            opened.append((os.path.basename(str(file)), kwargs.get("encoding")))
        return real_open(file, mode, *args, **kwargs)

    monkeypatch.setattr(builtins, "open", spy)
    for name in ("smina_only", "consensus", "cluster_poses"):
        _run(runner, SCENARIOS[name], tmp_path, monkeypatch, caplog)
    written = {f: enc for f, enc in opened
               if f in ("smina_ranking.csv", "consensus_ranking.csv", "pose_clusters.json")}
    assert set(written) == {"smina_ranking.csv", "consensus_ranking.csv", "pose_clusters.json"}
    assert set(written.values()) == {"utf-8"}


@pytest.mark.parametrize("flag", ["--help", "--version"])
def test_cli_text_is_unchanged(flag, monkeypatch, capsys):
    texts = []
    for module in (reference, runner):
        monkeypatch.setattr("sys.argv", ["runner", flag])
        with pytest.raises(SystemExit) as exit_info:
            module.main()
        assert exit_info.value.code == 0
        texts.append(capsys.readouterr().out)
    assert texts[0] == texts[1] and texts[0]
