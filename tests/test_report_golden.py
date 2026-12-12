"""Pins the rewritten report.py against the frozen pre-rewrite copy.

Every section of the HTML must equal the original byte-for-byte except for
the approved changes, each asserted explicitly below. Anything else differing
is a regression.
"""
import csv
import os
import random
import re
import subprocess
import sys
from datetime import datetime

import pytest

import report_reference as old
import runner
from vspipeline import report as new

FIELDS = ["Ligand", "Binding_Affinity", "SimScore", "Binding_Modes", "MW",
          "LogP", "Status"]


class _FrozenClock(datetime):
    @classmethod
    def now(cls, tz=None):
        return datetime(2026, 1, 1, 12, 0, 0)


def _atom(x, y, z, serial=1):
    return (f"ATOM  {serial:5d}  C1  LIG L   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00      C\n")


def _row(name, affinity, mw="300.5"):
    return {"Ligand": name, "Binding_Affinity": affinity, "SimScore": "0.9",
            "Binding_Modes": "9", "MW": mw, "LogP": "2.1", "Status": "OK"}


@pytest.fixture
def render(tmp_path, monkeypatch):
    """render(rows, poses={filename: (x, y, z)}, **new_only_kwargs) -> (old, new)."""
    monkeypatch.setattr(runner, "_fetch_ngljs", lambda: b"/* ngl */")
    for module in (old, new):
        monkeypatch.setattr(module, "datetime", _FrozenClock)

    def _render(rows, poses=None, receptor=True, **kwargs):
        docked = tmp_path / "docked"
        docked.mkdir(exist_ok=True)
        for name, xyz in (poses or {}).items():
            (docked / name).write_text(_atom(*xyz))
        receptor_path = tmp_path / "receptor.pdbqt"
        receptor_path.write_text(_atom(1, 1, 1))
        csv_path = tmp_path / "ranking.csv"
        with open(csv_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=FIELDS, restval="")
            writer.writeheader()
            writer.writerows(rows)
        common = dict(receptor_pdbqt=str(receptor_path) if receptor else None,
                      meta={"Protein": "1abc", "Seed": 7},
                      scorer_agreement={"rho": 0.55, "n": 3})
        out = {}
        for label, module, extra in (("old", old, {}), ("new", new, kwargs)):
            target = tmp_path / f"{label}.html"
            module.generate_html_report(str(csv_path), str(docked), str(target),
                                        **common, **extra)
            out[label] = target.read_text(encoding="utf-8")
        return out["old"], out["new"]
    return _render


def sections(page):
    """Ordered (id, text) chunks; the first chunk is everything before the first section."""
    chunks = re.split(r'(?=<div class="section")', page)
    return [("head", chunks[0])] + [
        ((re.search(r'id="([^"]+)"', c) or [None, f"anon{i}"])[1], c)
        for i, c in enumerate(chunks[1:])]


def cards(section):
    found = re.findall(r'<div class="stat-box [^"]*"><div class="stat-value">(.*?)'
                       r'</div><div class="stat-label">(.*?)</div></div>', section)
    return {label: value for value, label in found}


def without_cards(section):
    stripped = re.sub(r'<div class="stat-box.*?</div></div>', "", section)
    return re.sub(r"\s+", " ", stripped)


def assert_only_sections_differ(old_page, new_page, allowed):
    old_sections, new_sections = sections(old_page), sections(new_page)
    assert [k for k, _ in old_sections] == [k for k, _ in new_sections]
    for (key, before), (_, after) in zip(old_sections, new_sections):
        if key not in allowed:
            assert before == after, f"section {key!r} changed unexpectedly"


PLAIN = [_row("ligA", "-9.1"), _row("ligB", "-7.2"), _row("ligC", "-5.1"),
         _row("ligD", "-3.0"), _row("lig<E>&é", "-8.4", mw="410.2"),
         _row("ligF", "-6.5")]
PLAIN_POSES = {"ligA_out.pdbqt": (0, 0, 0), "ligA_pose_1.pdbqt": (0, 0, 0),
               "ligA_pose_2.pdbqt": (0.1, 0, 0), "ligB_pose_1.pdbqt": (5, 5, 5)}


def test_plain_run_differs_only_in_summary_cards(render):
    before, after = render(PLAIN, PLAIN_POSES)
    assert_only_sections_differ(before, after, allowed={"summary"})
    old_summary = dict(sections(before))["summary"]
    new_summary = dict(sections(after))["summary"]
    assert without_cards(old_summary) == without_cards(new_summary)

    old_cards, new_cards = cards(old_summary), cards(new_summary)
    assert new_cards == {
        "Ligands Screened": "6", "Best Binder (kcal/mol)": "-9.10",
        "Average Affinity (binders)": "-6.55",
        "Strong Binders (&lt; -6.0)": "4/6", "Success Rate (docked)": "100.0%",
        "Docked (incl. non-binding)": "6", "Non-binding (&ge; 0)": "0",
        "Failed / Unparseable": "0"}
    assert old_cards["Average Affinity"] == new_cards["Average Affinity (binders)"]
    assert old_cards["Success Rate"] == new_cards["Success Rate (docked)"]
    assert old_cards["Failed / Invalid"] == new_cards["Failed / Unparseable"]
    for label in ("Ligands Screened", "Best Binder (kcal/mol)",
                  "Strong Binders (&lt; -6.0)"):
        assert old_cards[label] == new_cards[label]


def test_non_binding_and_failed_rows_are_counted_apart(render):
    rows = [_row("ligA", "-7.5"), _row("ligB", "0.8"), _row("ligC", "0.0"),
            _row("ligD", "FAILED"), _row("ligE", "abc"), _row("ligF", "")]
    before, after = render(rows)
    # ranking, histogram, scatter, table and viewer are unchanged: only binders feed them
    assert_only_sections_differ(before, after, allowed={"summary"})
    assert cards(dict(sections(after))["summary"]) == {
        "Ligands Screened": "6", "Best Binder (kcal/mol)": "-7.50",
        "Average Affinity (binders)": "-7.50", "Strong Binders (&lt; -6.0)": "1/1",
        "Success Rate (docked)": "50.0%", "Docked (incl. non-binding)": "3",
        "Non-binding (&ge; 0)": "2", "Failed / Unparseable": "3"}
    assert cards(dict(sections(before))["summary"])["Failed / Invalid"] == "5"


def test_no_valid_affinity_shows_dash_not_zero(render):
    before, after = render([_row("ligA", "FAILED"), _row("ligB", "")])
    assert_only_sections_differ(before, after, allowed={"summary"})
    old_cards = cards(dict(sections(before))["summary"])
    new_cards = cards(dict(sections(after))["summary"])
    assert old_cards["Best Binder (kcal/mol)"] == "0.00"
    assert new_cards["Best Binder (kcal/mol)"] == "—"
    assert new_cards["Average Affinity (binders)"] == "—"
    assert new_cards["Docked (incl. non-binding)"] == "0"


def test_pose_affinity_now_parsed_and_zero_survives(render):
    poses = {"ligA_pose_1_aff_-7.123.pdbqt": (0, 0, 0),
             "ligA_pose_2_aff_-6.5.pdbqt": (0.1, 0, 0),
             "ligA_pose_3_aff_0.0.pdbqt": (9, 9, 9),
             "ligB_pose_1.pdbqt": (5, 5, 5)}
    before, after = render(PLAIN, poses)
    assert_only_sections_differ(before, after, allowed={"summary", "clusters"})
    old_clusters = dict(sections(before))["clusters"]
    new_clusters = dict(sections(after))["clusters"]
    assert "(Affinity:" not in old_clusters
    assert re.findall(r"\(Affinity: ([^)]*)\)", new_clusters) == [
        "-7.12 to -6.50", "0.00 to 0.00"]
    assert re.sub(r" \(Affinity: [^)]*\)", "", new_clusters) == old_clusters


def test_threshold_flows_into_the_report(render):
    far_apart = {"ligA_pose_1.pdbqt": (0, 0, 0), "ligA_pose_2.pdbqt": (9, 9, 9)}
    before, after = render(PLAIN, far_apart, rmsd_threshold=1.5)
    new_clusters = dict(sections(after))["clusters"]
    assert "threshold: 1.5 Å" in new_clusters
    assert new_clusters == dict(sections(before))["clusters"].replace(
        "threshold: 2.0 Å", "threshold: 1.5 Å")


def test_threshold_changes_clustering(render):
    near = {"ligA_pose_1.pdbqt": (0, 0, 0), "ligA_pose_2.pdbqt": (0.1, 0, 0),
            "ligA_pose_3.pdbqt": (9, 9, 9)}
    _, loose = render(PLAIN, near)
    _, tight = render(PLAIN, near, rmsd_threshold=0.01)
    assert loose.count("<li>Cluster ") == 2
    assert tight.count("<li>Cluster ") == 3


def test_viewer_blob_cannot_open_a_script_context(render):
    name = "a<!--<ScRiPt>b"
    rows = [_row(name, "-7.0")]
    before, after = render(rows, {f"{name}_out.pdbqt": (0, 0, 0)})
    # "clusters" differs because a Vina output file is now clustered (approved change).
    assert_only_sections_differ(before, after, allowed={"summary", "viewer-log", "clusters"})
    assert "a&lt;!--&lt;ScRiPt&gt;b" in dict(sections(after))["clusters"]

    def blob_line(page):
        return next(l for l in page.splitlines() if l.lstrip().startswith("var data = "))
    assert "<!--" in blob_line(before)
    assert not re.search(r"<!--|<script|</", blob_line(after), re.I)
    without_blob = lambda page: [l for l in dict(sections(page))["viewer-log"].splitlines()
                                 if l != blob_line(page)]
    assert without_blob(before) == without_blob(after)


def test_short_csv_row_no_longer_crashes(tmp_path, monkeypatch):
    monkeypatch.setattr(runner, "_fetch_ngljs", lambda: b"/* ngl */")
    path = tmp_path / "ranking.csv"
    path.write_text("Ligand,Binding_Affinity,Status\nligA,-7.5,OK\nligB\n")
    with pytest.raises(AttributeError):
        old.generate_html_report(str(path), str(tmp_path / "d"), str(tmp_path / "o.html"))
    new.generate_html_report(str(path), str(tmp_path / "d"), str(tmp_path / "n.html"))
    assert "ligB" in (tmp_path / "n.html").read_text(encoding="utf-8")


def test_report_written_under_an_ascii_locale(tmp_path):
    csv_path = tmp_path / "ranking.csv"
    csv_path.write_text("Ligand,Binding_Affinity\nligA,-7.5\n")
    script = ("import sys; sys.path.insert(0, sys.argv[1]); import runner; "
              "runner.generate_html_report(sys.argv[2], sys.argv[3], sys.argv[4])")
    env = {**os.environ, "LC_ALL": "C", "PYTHONUTF8": "0",
           "PYTHONCOERCECLOCALE": "0"}
    autodocker_dir = os.path.dirname(os.path.dirname(os.path.abspath(new.__file__)))
    subprocess.run([sys.executable, "-c", script, autodocker_dir, str(csv_path),
                    str(tmp_path / "d"), str(tmp_path / "r.html")],
                   env=env, check=True, capture_output=True)
    assert "🖥".encode() in (tmp_path / "r.html").read_bytes()


def _write_random_poses(directory, seed=7):
    rng = random.Random(seed)
    for ligand in ("ligA", "ligB", "ligC"):
        base = [(rng.uniform(-9, 9), rng.uniform(-9, 9), rng.uniform(-9, 9))
                for _ in range(20)]
        for index in range(1, 9):
            jitter = rng.choice([0.05, 0.3, 1.2, 3.0])
            atoms = [(x + rng.gauss(0, jitter), y + rng.gauss(0, jitter),
                      z + rng.gauss(0, jitter)) for x, y, z in base]
            if index == 8:
                atoms = atoms[:19]
            body = "".join(_atom(*xyz, serial=i) for i, xyz in enumerate(atoms, 1))
            (directory / f"{ligand}_pose_{index}.pdbqt").write_text(body)


def _membership(result):
    return {lig: [[p["file"] for p in c["poses"]] for c in clusters]
            for lig, clusters in result.items()}


def test_vectorised_clustering_agrees_with_reference_and_fallback(tmp_path, monkeypatch):
    _write_random_poses(tmp_path)
    expected = _membership(old.cluster_poses(str(tmp_path), 1.5))
    assert any(len(c) > 1 for cs in expected.values() for c in cs)
    assert any(len(cs) > 1 for cs in expected.values())

    assert _membership(new.cluster_poses(str(tmp_path), 1.5)) == expected
    monkeypatch.setattr(new, "np", None)
    monkeypatch.setattr(new, "_cluster_cache", {})
    assert _membership(new.cluster_poses(str(tmp_path), 1.5)) == expected


def test_rmsd_numpy_path_matches_pure_python(monkeypatch):
    rng = random.Random(3)
    a = [(rng.uniform(-9, 9), rng.uniform(-9, 9), rng.uniform(-9, 9)) for _ in range(50)]
    b = [(x + rng.gauss(0, 1), y + rng.gauss(0, 1), z + rng.gauss(0, 1)) for x, y, z in a]
    fast = new.calculate_rmsd(a, b)
    monkeypatch.setattr(new, "np", None)
    assert new.calculate_rmsd(a, b) == pytest.approx(fast, rel=1e-12)
    assert new.calculate_rmsd(a, b[:-1]) == float("inf")
    assert new.calculate_rmsd([], []) == float("inf")


def test_cluster_cache_and_missing_directory(tmp_path):
    (tmp_path / "ligA_pose_1.pdbqt").write_text(_atom(0, 0, 0))
    first = new.cluster_poses(str(tmp_path))
    (tmp_path / "ligA_pose_1.pdbqt").unlink()
    assert new.cluster_poses(str(tmp_path)) == first
    assert new.cluster_poses(str(tmp_path / "missing")) == {}


def test_pose_exactly_at_the_threshold_clusters_together(tmp_path, monkeypatch):
    (tmp_path / "ligA_pose_1.pdbqt").write_text(_atom(0, 0, 0))
    (tmp_path / "ligA_pose_2.pdbqt").write_text(_atom(1.5, 0, 0))
    expected = _membership(old.cluster_poses(str(tmp_path), 1.5))
    assert expected == {"ligA": [["ligA_pose_1.pdbqt", "ligA_pose_2.pdbqt"]]}
    assert _membership(new.cluster_poses(str(tmp_path), 1.5)) == expected
    monkeypatch.setattr(new, "np", None)
    monkeypatch.setattr(new, "_cluster_cache", {})
    assert _membership(new.cluster_poses(str(tmp_path), 1.5)) == expected
