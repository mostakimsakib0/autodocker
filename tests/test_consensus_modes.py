"""Consensus modes: SMINA re-dock vs score-only, scoring function choice, scale-free consensus, wording."""
import logging
import os
from types import SimpleNamespace

import pytest

import runner
from vspipeline import consensus, report

TABLE = "mode | affinity\n-----+--------\n1 -7.5 0.0\n"


@pytest.fixture
def smina(monkeypatch):
    """Fake smina: records each command; a search run also writes its -o file."""
    monkeypatch.setattr(runner, "SMINA", "smina")
    seen = []

    def fake_run(cmd, **kwargs):
        record = {"cmd": list(cmd)}
        ligand = cmd[cmd.index("-l") + 1] if "-l" in cmd else None
        if ligand and os.path.exists(ligand):      # score-only poses live in a temp dir
            with open(ligand) as f:
                record["ligand_text"] = f.read()
        seen.append(record)
        if "-o" in cmd:
            with open(cmd[cmd.index("-o") + 1], "w") as f:
                f.write("MODEL 1\nENDMDL\n")
        stdout = "Affinity: -7.12345 (kcal/mol)\n" if "--score_only" in cmd else TABLE
        return SimpleNamespace(returncode=0, stdout=stdout, stderr="")

    monkeypatch.setattr(consensus.subprocess, "run", fake_run)
    return seen


def test_score_only_command_has_no_search_and_names_the_function(smina, tmp_path):
    pose = str(tmp_path / "pose.pdbqt")
    open(pose, "w").close()
    assert consensus.smina_rescore_pose("rec.pdbqt", pose) == -7.12345
    assert consensus.smina_rescore_pose("rec.pdbqt", pose, "vinardo") == -7.12345
    assert smina[0]["cmd"] == ["smina", "-r", "rec.pdbqt", "-l", pose, "--score_only"]
    assert smina[1]["cmd"] == ["smina", "-r", "rec.pdbqt", "-l", pose, "--score_only",
                               "--scoring", "vinardo"]


def test_score_only_reports_failures(monkeypatch):
    monkeypatch.setattr(runner, "SMINA", "smina")
    monkeypatch.setattr(consensus.subprocess, "run", lambda *a, **k: SimpleNamespace(
        returncode=1, stdout="out", stderr="boom"))
    with pytest.raises(RuntimeError, match="SMINA scoring failed"):
        consensus.smina_rescore_pose("r", "p")
    monkeypatch.setattr(consensus.subprocess, "run", lambda *a, **k: SimpleNamespace(
        returncode=0, stdout="no numbers here", stderr=""))
    with pytest.raises(RuntimeError, match="Could not extract affinity"):
        consensus.smina_rescore_pose("r", "p")
    monkeypatch.setattr(runner, "SMINA", None)
    with pytest.raises(RuntimeError, match="not available"):
        consensus.smina_rescore_pose("r", "p")


def test_redock_adds_the_scoring_flag_only_when_asked(smina, tmp_path):
    args = ("rec.pdbqt", "lig.pdbqt", str(tmp_path / "o.pdbqt"), 0, 0, 0, 20, 20, 20)
    consensus.run_smina_docking(*args, seed=42)
    consensus.run_smina_docking(*args, seed=42, scoring="default")
    consensus.run_smina_docking(*args, seed=42, scoring="vinardo")
    plain, default, vinardo = (r["cmd"] for r in smina)
    assert "--scoring" not in plain and plain == default
    assert vinardo == plain + ["--scoring", "vinardo"]


def _docked(tmp_path, names):
    dock_dir = tmp_path / "docked"
    dock_dir.mkdir(exist_ok=True)
    for name in names:
        (dock_dir / f"{name}_out.pdbqt").write_text(
            "MODEL 1\nATOM best\nENDMDL\nMODEL 2\nATOM second\nENDMDL\n")
    return str(tmp_path)


def test_score_mode_scores_only_model_one_of_each_vina_output(smina, tmp_path):
    outdir = _docked(tmp_path, ["ligA", "ligB"])
    scores = consensus._run_smina_scoring(
        "rec.pdbqt", ["/in/ligA.pdbqt", "/in/ligB.pdbqt"], outdir, (0,) * 6, {},
        num_processes=4, mode="score", scoring="vinardo")
    assert scores == {"ligA": -7.12345, "ligB": -7.12345}
    assert [r["ligand_text"] for r in smina] == ["ATOM best\n", "ATOM best\n"]
    assert all(r["cmd"][-2:] == ["--scoring", "vinardo"] for r in smina)
    # nothing is left behind next to the Vina poses
    assert sorted(os.listdir(tmp_path / "docked")) == ["ligA_out.pdbqt", "ligB_out.pdbqt"]


def test_score_mode_skips_a_ligand_without_a_vina_pose(smina, tmp_path, caplog):
    outdir = _docked(tmp_path, ["ligA"])
    caplog.set_level(logging.WARNING)
    scores = consensus._run_smina_scoring(
        "rec.pdbqt", ["/in/ligA.pdbqt", "/in/ligMissing.pdbqt"], outdir, (0,) * 6, {},
        mode="score")
    assert scores == {"ligA": -7.12345}
    assert any("SMINA failed for ligMissing" in r.getMessage() for r in caplog.records)


def test_redock_mode_with_a_scoring_function_reaches_every_search(smina, tmp_path):
    consensus._run_smina_scoring("rec.pdbqt", ["/in/ligA.pdbqt"], str(tmp_path), (1, 2, 3, 4, 5, 6),
                                 {"exhaustiveness": 8, "seed": 42}, scoring="vinardo")
    cmd = smina[0]["cmd"]
    assert cmd[cmd.index("--scoring") + 1] == "vinardo" and "--score_only" not in cmd


PAIRS = [("a", -9.0, -6.0), ("b", -8.0, -7.5), ("c", -7.0, -9.0), ("d", -6.0, -5.0)]


def test_raw_consensus_is_exactly_consensus_rank():
    assert consensus.consensus_scores(PAIRS) == [consensus.consensus_rank(v, s) for _, v, s in PAIRS]


def test_rank_consensus_ignores_the_scale_of_each_scorer():
    base = [r["consensus"] for r in consensus.consensus_scores(PAIRS, rank_normalize=True)]
    # vinardo-like scores on another scale (stretched and shifted) rank the same
    rescaled = [(n, v, s * 3 + 40) for n, v, s in PAIRS]
    assert [r["consensus"] for r in consensus.consensus_scores(rescaled, rank_normalize=True)] == base
    # the raw mean is NOT scale-free: this is the bug the rank form fixes
    raw = [r["consensus"] for r in consensus.consensus_scores(rescaled)]
    order = lambda values: sorted(range(len(values)), key=values.__getitem__)
    assert order(raw) != order(base)


def test_rank_consensus_values():
    rows = consensus.consensus_scores(PAIRS, rank_normalize=True)
    # vina ranks 1,2,3,4 and smina ranks 3,2,1,4 -> fractions averaged
    assert [r["consensus"] for r in rows] == [(0.25 + 0.75) / 2, 0.5, (0.75 + 0.25) / 2, 1.0]
    assert [r["agreement"] for r in rows] == [50.0, 100.0, 50.0, 100.0]
    assert rows[0]["vina"] == -9.0 and rows[0]["smina"] == -6.0


def test_rank_consensus_ties_share_the_mean_rank_and_one_ligand_is_fine():
    tied = consensus.consensus_scores([("a", -5.0, -1.0), ("b", -5.0, -2.0), ("c", -4.0, -3.0)],
                                      rank_normalize=True)
    assert [r["consensus"] for r in tied] == [(1.5 / 3 + 3 / 3) / 2, (1.5 / 3 + 2 / 3) / 2,
                                              (3 / 3 + 1 / 3) / 2]
    assert consensus.consensus_scores([("a", -5.0, -1.0)], rank_normalize=True) == [
        {"vina": -5.0, "smina": -1.0, "consensus": 1.0, "agreement": 100.0}]


@pytest.mark.parametrize("mode,scoring,label,caveat", [
    ("score", "vinardo", "Vina vs SMINA-vinardo scoring of the same pose",
     "Both functions evaluate the same Vina pose: this compares two scoring functions, not two independent searches."),
    ("redock", "vinardo", "Vina vs SMINA-vinardo independent re-dock",
     "Independent pose search and a different scoring function."),
    ("redock", "default", "Vina vs SMINA (default scoring) independent re-dock",
     "mostly reflects search reproducibility"),
    ("score", "default", "Vina vs SMINA (default scoring) scoring of the same pose",
     "is close to 1 by construction"),
])
def test_agreement_wording(mode, scoring, label, caveat):
    got_label, got_caveat = consensus.agreement_basis(mode, scoring)
    assert got_label == label and caveat in got_caveat
    if scoring == "default":
        assert "not independent agreement" in got_caveat


def test_report_section_states_what_was_compared():
    html = report._agreement_section({"rho": 0.508, "n": 40, "mode": "score", "scoring": "vinardo"})
    assert "Scorer Agreement (Vina vs SMINA-vinardo scoring of the same pose)" in html
    assert "this compares two scoring functions, not two independent searches" in html
    assert "may be reported as" not in html
    default = report._agreement_section({"rho": 0.77, "n": 40, "mode": "redock", "scoring": "default"})
    assert "not independent agreement between two scoring functions" in default
    assert "may be reported as" not in default


def test_report_section_without_a_mode_keeps_the_original_text():
    html = report._agreement_section({"rho": 0.5, "n": 3})
    assert "Scorer Agreement (Vina vs SMINA)" in html and "may be reported as" in html
