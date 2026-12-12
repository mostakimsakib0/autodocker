"""cluster_poses reads Vina's multi-model <name>_out.pdbqt, the only pose file the pipeline writes."""
import json
import os
from types import SimpleNamespace

import pytest

import runner
from vspipeline import report


def atom(x, y=0.0, z=0.0, serial=1):
    return f"ATOM  {serial:5d}  C   LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00    +0.000 C\n"


def model(index, affinity, *xs, extra=""):
    result = f"REMARK VINA RESULT:   {affinity:7.1f}      0.000      0.000\n" if affinity is not None else ""
    atoms = "".join(atom(x, serial=i + 1) for i, x in enumerate(xs))
    return f"MODEL {index}\n{result}{extra}{atoms}ENDMDL\n"


@pytest.fixture(autouse=True)
def fresh_cache(monkeypatch):
    monkeypatch.setattr(report, "_cluster_cache", {})


def write(directory, name, text):
    (directory / name).write_text(text)


def test_models_of_one_output_are_clustered_with_their_affinities(tmp_path):
    write(tmp_path, "ligA_out.pdbqt", model(1, -7.5, 0.0) + model(2, -7.4, 0.1)
          + model(3, -6.0, 9.0) + model(4, -5.0, 9.2))
    clusters = report.cluster_poses(str(tmp_path), 1.0)
    assert list(clusters) == ["ligA"]
    assert [[p["file"] for p in c["poses"]] for c in clusters["ligA"]] == [
        ["ligA_out.pdbqt#1", "ligA_out.pdbqt#2"], ["ligA_out.pdbqt#3", "ligA_out.pdbqt#4"]]
    assert [[p["affinity"] for p in c["poses"]] for c in clusters["ligA"]] == [[-7.5, -7.4], [-6.0, -5.0]]


def test_threshold_decides_whether_close_models_merge(tmp_path):
    write(tmp_path, "ligA_out.pdbqt", model(1, -7.0, 0.0) + model(2, -6.9, 0.5))
    assert len(report.cluster_poses(str(tmp_path), 0.4)["ligA"]) == 2
    assert len(report.cluster_poses(str(tmp_path), 0.5)["ligA"]) == 1      # RMSD equal to the threshold joins


def test_flexible_residue_atoms_are_not_part_of_the_ligand(tmp_path):
    flex = "BEGIN_RES LYS A  45\n" + atom(50.0) + "END_RES LYS A  45\n"
    write(tmp_path, "ligA_out.pdbqt", model(1, -7.0, 0.0, extra=flex) + model(2, -6.9, 0.1, extra=flex.replace("50.0", "80.0")))
    clusters = report.cluster_poses(str(tmp_path), 1.0)
    assert len(clusters["ligA"]) == 1 and all(len(p["coords"]) == 1 for p in clusters["ligA"][0]["poses"])


def test_a_model_without_vina_result_has_no_affinity_and_a_file_without_models_is_one_pose(tmp_path):
    write(tmp_path, "ligA_out.pdbqt", model(1, None, 0.0))
    write(tmp_path, "ligB_out.pdbqt", atom(1.0) + atom(2.0, serial=2))
    clusters = report.cluster_poses(str(tmp_path), 2.0)
    assert clusters["ligA"][0]["poses"][0]["affinity"] is None
    assert [p["file"] for p in clusters["ligB"][0]["poses"]] == ["ligB_out.pdbqt#1"]
    assert len(clusters["ligB"][0]["poses"][0]["coords"]) == 2


def test_per_pose_files_still_win_and_other_outputs_are_ignored(tmp_path):
    write(tmp_path, "ligA_out.pdbqt", model(1, -7.0, 0.0) + model(2, -6.0, 9.0))
    write(tmp_path, "ligA_pose_1.pdbqt", atom(0.0))
    write(tmp_path, "ligA_smina.pdbqt", model(1, -7.0, 0.0))
    write(tmp_path, "ligA_vina.log", "nothing")
    clusters = report.cluster_poses(str(tmp_path), 1.0)
    assert [[p["file"] for p in c["poses"]] for c in clusters["ligA"]] == [["ligA_pose_1.pdbqt"]]
    assert list(clusters) == ["ligA"]


def test_pose_clusters_json_and_report_are_filled_from_a_real_docked_directory(tmp_path):
    docked = tmp_path / "docked"
    docked.mkdir()
    write(docked, "ligA_out.pdbqt", model(1, -7.5, 0.0) + model(2, -7.4, 0.1) + model(3, -6.0, 9.0))
    runner._write_pose_clusters(SimpleNamespace(output=str(tmp_path), rmsd_threshold=1.0))
    assert json.load(open(tmp_path / "pose_clusters.json")) == {
        "ligA": [{"id": 0, "pose_count": 2}, {"id": 1, "pose_count": 1}]}
    html = report._clusters_html(report.cluster_poses(str(docked), 1.0))
    assert "Cluster 0: 2 poses (Affinity: -7.50 to -7.40)" in html
    assert "Cluster 1: 1 poses (Affinity: -6.00 to -6.00)" in html
