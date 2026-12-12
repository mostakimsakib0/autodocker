#!/usr/bin/env python3
"""PHASE 1: ADVANCED RESULT ANALYSIS.

Split out of runner.py (behavior-preserving refactor). All cross-module
references go through the ``runner`` namespace at call time so the public
entry point and its monkeypatch surface stay unchanged.
"""
import csv
import glob
import html
import json
import logging
import math
import os
import re
import statistics
import time
from collections import defaultdict
from datetime import datetime
from typing import Dict, List, Optional, Tuple

import runner  # noqa: E402  (owns the tool-path globals; read at call time)
from vspipeline.consensus import agreement_basis  # noqa: E402

logger = logging.getLogger(__name__)

try:
    import numpy as np
except ModuleNotFoundError:
    np = None

NGL_CDN_URL = "https://cdn.jsdelivr.net/npm/ngl@2.4.0/dist/ngl.min.js"
TOP_HITS = 10

# NGL's PDB parser chokes on PDBQT's ROOT/BRANCH bookkeeping records.
_PDBQT_STRIP_PREFIXES = ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")
_PDBQT_KEEP_PREFIXES = ("ATOM", "HETATM", "MODEL", "ENDMDL", "REMARK",
                        "CONECT", "HEADER", "TITLE", "COMPND", "TER",
                        "MASTER", "END")
_AFFINITY_IN_NAME = re.compile(r"_aff_(-?\d+(?:\.\d+)?)")
_VINA_RESULT = re.compile(r"REMARK VINA RESULT:\s+(-?\d+(?:\.\d+)?)")


def calculate_rmsd(pose1: List[Tuple[float, float, float]],
                   pose2: List[Tuple[float, float, float]]) -> float:
    if not pose1 or not pose2 or len(pose1) != len(pose2):
        return float('inf')
    if np is None:
        total = sum((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2
                    for (x1, y1, z1), (x2, y2, z2) in zip(pose1, pose2))
        return math.sqrt(total / len(pose1))
    return float(np.sqrt(np.mean(np.sum(
        (np.array(pose1) - np.array(pose2)) ** 2, axis=1))))


def extract_coordinates_from_pdbqt(pdbqt_file: str) -> Tuple[str, List[Tuple[float, float, float]]]:
    name = os.path.basename(pdbqt_file).replace('.pdbqt', '')
    coords = []
    try:
        with open(pdbqt_file, 'r') as f:
            for line in f:
                if line.startswith(('ATOM', 'HETATM')):
                    try:
                        coords.append((float(line[30:38]), float(line[38:46]),
                                       float(line[46:54])))
                    except ValueError:
                        pass
    except (OSError, UnicodeDecodeError) as e:
        logger.debug(f"Could not extract coords from {pdbqt_file}: {e}")
    return name, coords


_cluster_cache: Dict[Tuple[str, float], Dict] = {}


def _rmsd_to_rest(poses, arrays, seed, rest):
    if arrays is None:
        return [calculate_rmsd(poses[seed]['coords'], poses[j]['coords'])
                for j in rest]
    # Poses with a different atom count can't be stacked and never cluster.
    same = [j for j in rest if arrays[j].shape == arrays[seed].shape]
    dist = dict.fromkeys(rest, float('inf'))
    if same:
        diff = np.stack([arrays[j] for j in same]) - arrays[seed]
        dist.update(zip(same, np.sqrt((diff ** 2).sum(axis=2).mean(axis=1))))
    return [dist[j] for j in rest]


def _greedy_clusters(poses, threshold):
    arrays = [np.asarray(p['coords']) for p in poses] if np is not None else None
    clusters, unassigned = [], list(range(len(poses)))
    while unassigned:
        seed, rest = unassigned[0], unassigned[1:]
        near = {j for j, d in zip(rest, _rmsd_to_rest(poses, arrays, seed, rest))
                if d <= threshold}
        members = [seed] + [j for j in rest if j in near]
        clusters.append({'id': len(clusters),
                         'poses': [poses[j] for j in members]})
        unassigned = [j for j in rest if j not in near]
    return clusters


def _poses_from_vina_output(path):
    """One pose per MODEL of a Vina output file; flexible-residue blocks are not part of the ligand."""
    poses, coords, affinity, in_flex = [], [], None, False
    with open(path) as f:
        for line in f:
            if line.startswith('MODEL'):
                coords, affinity, in_flex = [], None, False
            elif line.startswith('BEGIN_RES'):
                in_flex = True
            elif line.startswith('END_RES'):
                in_flex = False
            elif line.startswith(('ATOM', 'HETATM')) and not in_flex:
                try:
                    coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                except ValueError:
                    pass
            elif line.startswith('REMARK VINA RESULT'):
                match = _VINA_RESULT.match(line)
                affinity = float(match.group(1)) if match else None
            elif line.startswith('ENDMDL'):
                if coords:
                    poses.append({'file': f"{os.path.basename(path)}#{len(poses) + 1}",
                                  'coords': coords, 'affinity': affinity})
                coords, affinity = [], None
    if coords:                                    # single-pose file without MODEL/ENDMDL
        poses.append({'file': f"{os.path.basename(path)}#1", 'coords': coords,
                      'affinity': affinity})
    return poses


def cluster_poses(poses_dir: str, rmsd_threshold: float = 2.0) -> Dict[str, List[Dict]]:
    key = (poses_dir, rmsd_threshold)
    if key in _cluster_cache:
        return _cluster_cache[key]
    if not os.path.isdir(poses_dir):
        return defaultdict(list)

    files_by_ligand, vina_outputs = defaultdict(list), {}
    for name in os.listdir(poses_dir):
        if '_pose_' in name and name.endswith('.pdbqt'):
            files_by_ligand[name.split('_pose_')[0]].append(name)
        elif name.endswith('_out.pdbqt'):
            vina_outputs[name[:-len('_out.pdbqt')]] = name

    # Files are tiny and float parsing is GIL-bound, so a thread or process
    # pool would cost more than the sequential read it replaces.
    clusters = {}
    for ligand, files in files_by_ligand.items():
        poses = []
        for name in sorted(files):
            coords = extract_coordinates_from_pdbqt(os.path.join(poses_dir, name))[1]
            match = _AFFINITY_IN_NAME.search(name)
            if coords:
                poses.append({'file': name, 'coords': coords,
                              'affinity': float(match.group(1)) if match else None})
        if poses:
            clusters[ligand] = _greedy_clusters(poses, rmsd_threshold)
    # The pipeline writes one multi-model <name>_out.pdbqt per ligand and no per-pose
    # files, so that is what gets clustered unless per-pose files were supplied.
    for ligand, name in vina_outputs.items():
        if ligand in files_by_ligand:
            continue
        poses = _poses_from_vina_output(os.path.join(poses_dir, name))
        if poses:
            clusters[ligand] = _greedy_clusters(poses, rmsd_threshold)
    _cluster_cache[key] = clusters
    return dict(clusters)


def _pdbqt_to_pdb_string(pdbqt_path: str) -> Optional[str]:
    lines = []
    try:
        with open(pdbqt_path) as src:
            for line in src:
                s = line.strip()
                if s.startswith(_PDBQT_KEEP_PREFIXES) and not s.startswith(_PDBQT_STRIP_PREFIXES):
                    lines.append(line)
    except (OSError, UnicodeDecodeError) as e:
        logger.warning(f"[!] Could not convert {pdbqt_path} for viewer: {e}")
        return None
    return "".join(lines) or None


def _fetch_ngljs() -> Optional[bytes]:
    repo_root = os.path.dirname(os.path.dirname(
        os.path.dirname(os.path.abspath(__file__))))
    local_dist = os.path.join(repo_root, "tools", "ngl", "node_modules", "ngl", "dist")
    # ngl.js is the standalone bundle (defines a global NGL); ngl.umd.js needs
    # external peer globals, so it is only a last resort within each directory.
    for directory in ("/ngl", local_dist):
        for name in ("ngl.js", "ngl.min.js", "ngl.umd.js"):
            path = os.path.join(directory, name)
            if not os.path.exists(path):
                continue
            try:
                with open(path, "rb") as f:
                    data = f.read()
            except OSError as e:
                logger.debug(f"Could not read NGL from {path}: {e}")
                continue
            if data:
                logger.info(f"[✔] Using local NGL viewer ({path}, "
                            f"{len(data) // 1024} KB) — no network needed")
                return data

    for attempt in (1, 2):
        try:
            return runner._http_get_bytes(NGL_CDN_URL, timeout=60)
        except Exception as e:
            logger.debug(f"NGL download attempt {attempt} failed: {e}")
            time.sleep(1)
    logger.warning(
        "[!] Could not bundle NGL viewer (no local copy and no network). "
        "The report will show a notice instead of the interactive viewer.")
    return None


def _confidence(affinity: float):
    """Map an affinity to a (css_class, label) for visual confidence."""
    if affinity < -8:
        return 'good', '✅ Excellent'
    if affinity < -6:
        return 'good', '✅ Good'
    if affinity < -4:
        return 'warning', '⚠️ Weak'
    return 'bad', '❌ Poor'


def _stat_card(value, label, cls=""):
    return (f'<div class="stat-box {cls}"><div class="stat-value">{value}'
            f'</div><div class="stat-label">{label}</div></div>')


def _svg_open(width, height, label):
    return (f'<svg class="chart-svg" viewBox="0 0 {width} {height}" role="img" '
            f'aria-label="{label}" xmlns="http://www.w3.org/2000/svg">')


def _svg_axes(left, bottom, width, height, margin):
    base = height - bottom
    return [f'<line x1="{left}" y1="{base}" x2="{width - margin}" y2="{base}" stroke="currentColor"/>',
            f'<line x1="{left}" y1="{margin}" x2="{left}" y2="{base}" stroke="currentColor"/>']


def _svg_histogram(values, bins=12, width=720, height=240):
    if not values:
        return '<p class="muted">No valid affinities to chart.</p>'
    low, high = min(values), max(values)
    if low == high:
        low, high = low - 0.5, high + 0.5
    step = (high - low) / bins
    counts = [0] * bins
    for v in values:
        counts[min(int((v - low) / step), bins - 1)] += 1
    peak = max(counts) or 1
    left, bottom, margin = 42, 28, 12
    plot_w, plot_h = width - left - margin, height - bottom - margin
    bar_w = plot_w / bins
    parts = [_svg_open(width, height, "Affinity histogram"),
             *_svg_axes(left, bottom, width, height, margin)]
    for i, count in enumerate(counts):
        bar_h = count / peak * plot_h
        bin_low = low + i * step
        parts.append(
            f'<rect class="chart-bar" x="{left + i * bar_w:.1f}" '
            f'y="{height - bottom - bar_h:.1f}" width="{bar_w - 1:.1f}" '
            f'height="{bar_h:.1f}" data-tip="Affinity {bin_low:.1f} to '
            f'{bin_low + step:.1f} kcal/mol: {count} ligand(s)" '
            f'fill="var(--accent)" rx="1"></rect>')
    for frac in (0.0, 0.5, 1.0):
        parts.append(
            f'<text class="chart-label" x="{left + frac * plot_w:.1f}" '
            f'y="{height - bottom + 16}" text-anchor="middle">'
            f'{low + frac * (high - low):.1f}</text>')
    parts.append('</svg>')
    return "".join(parts)


def _scatter_chart(points, width=720, height=260):
    """points: (name, mw, affinity) tuples."""
    if not points:
        return '<p class="muted">No ligand properties to chart.</p>'
    mws = [p[1] for p in points]
    affs = [p[2] for p in points]
    mw_low, mw_high = min(mws), max(mws)
    aff_low, aff_high = min(affs), max(affs)
    if mw_low == mw_high:
        mw_low, mw_high = mw_low - 1.0, mw_high + 1.0
    if aff_low == aff_high:
        aff_low, aff_high = aff_low - 0.5, aff_high + 0.5
    left, bottom, margin = 52, 34, 16
    plot_w, plot_h = width - left - margin, height - bottom - margin
    parts = [_svg_open(width, height, "Molecular weight versus affinity"),
             *_svg_axes(left, bottom, width, height, margin),
             f'<text class="chart-label" x="{width // 2}" y="{height - 4}" '
             f'text-anchor="middle">MW (Da)</text>',
             f'<text class="chart-label" x="14" y="{height // 2}" '
             f'transform="rotate(-90 14 {height // 2})" '
             f'text-anchor="middle">Affinity</text>']
    for name, mw, aff in points:
        x = left + (mw - mw_low) / (mw_high - mw_low) * plot_w
        y = height - bottom - (aff - aff_low) / (aff_high - aff_low) * plot_h
        tip = f"{name} — MW {mw:.1f} Da, {aff:.2f} kcal/mol"
        parts.append(
            f'<circle class="scatter-pt" cx="{x:.1f}" cy="{y:.1f}" r="5" '
            f'data-name="{_esc(name)}" data-tip="{_esc(tip)}" '
            f'fill="var(--accent)" style="cursor:pointer"></circle>')
    parts.append('</svg>')
    return "".join(parts)


def _esc(value) -> str:
    return html.escape(str(value))


def _cell(row, column) -> str:
    # DictReader yields None (not "") for columns a short row lacks.
    return (row.get(column) or '').strip()


def _field(row, column, default):
    value = row.get(column)
    return default if value is None else value


def _float(text) -> Optional[float]:
    try:
        return float(text)
    except ValueError:
        return None


def _affinity(row) -> Optional[float]:
    value = _float(_cell(row, 'Binding_Affinity'))
    return value if value is not None and math.isfinite(value) else None


def _viewer_hits(top, poses_dir):
    hits = []
    for lig, affinity in top:
        name = str(lig.get('Ligand', lig) if isinstance(lig, dict) else lig)
        # Docked output is <name>_out.pdbqt (multi-model); the first model is the best pose.
        candidates = (sorted(glob.glob(os.path.join(poses_dir, f"{name}_out.pdbqt")))
                      or sorted(glob.glob(os.path.join(poses_dir, f"{name}_pose_*.pdbqt"))))
        pose = _pdbqt_to_pdb_string(candidates[0]) if candidates else None
        if pose:
            hits.append({"name": name, "affinity": affinity, "pose": pose})
    return hits


def _build_viewer_section(ranked_ligands: List[Tuple], poses_dir: str,
                          receptor_pdbqt: Optional[str] = None,
                          output_file=None, grid_box=None) -> str:
    top = ranked_ligands[:TOP_HITS]
    if not top:
        return ""
    # Resolved through runner so test monkeypatches are honored.
    ngl_js = runner._fetch_ngljs()
    if ngl_js is None:
        return _NGL_MISSING

    hits = _viewer_hits(top, poses_dir) if os.path.isdir(poses_dir) else []
    if not hits:
        return _NO_POSES

    receptor_text = None
    if receptor_pdbqt and os.path.exists(receptor_pdbqt):
        receptor_text = _pdbqt_to_pdb_string(receptor_pdbqt)

    blob = json.dumps({"receptor": receptor_text or "", "hits": hits,
                       "gridBox": grid_box})
    # Names come from user libraries: nothing in the blob may close the
    # <script> element or open an HTML comment / nested script inside it.
    blob = re.sub(r"<(?=/|!--|script)", r"<\\", blob, flags=re.I)
    values = {"NGL": ngl_js.decode("utf-8", errors="replace"), "DATA": blob,
              "BOX": "checked" if grid_box else ""}
    return re.sub(r"__(NGL|DATA|BOX)__", lambda m: values[m.group(1)], _VIEWER_HTML)


def _agreement_section(scorer_agreement: Optional[Dict]) -> str:
    if not scorer_agreement or scorer_agreement.get("rho") is None:
        return ""
    rho = float(scorer_agreement["rho"])
    magnitude = abs(rho)
    strength = ("strong" if magnitude >= 0.7 else "moderate" if magnitude >= 0.4
                else "weak" if magnitude >= 0.2 else "negligible")
    direction = ("concordant" if rho > 0 else
                 "discordant" if rho < 0 else "uncorrelated")
    # Runs from runner.py say how the two scores were made; callers that pass
    # only rho and n keep the original text.
    if "mode" in scorer_agreement:
        label, caveat = agreement_basis(scorer_agreement["mode"], scorer_agreement["scoring"])
        title, lead, closing = _esc(label), "The two scorers are", _esc(caveat)
    else:
        title, lead = "Vina vs SMINA", "The two scoring functions are"
        closing = ("This &rho; is the\n                statistically grounded agreement "
                   "metric and may be reported as\n                such.")
    return _AGREEMENT.format(
        rho_card=_stat_card(f"{rho:.3f}", "Spearman &rho;"),
        n_card=_stat_card(int(scorer_agreement.get("n", 0)), "Paired ligands (n)"),
        strength=strength, direction=direction, magnitude=magnitude,
        title=title, lead=lead, closing=closing)


def _top_row(rank, lig, affinity):
    css_class, label = _confidence(affinity)
    return _TOP_ROW.format(
        rank=rank, name=_esc(_field(lig, 'Ligand', 'Unknown')), cls=css_class,
        affinity=affinity, modes=_esc(_field(lig, 'Binding_Modes', '0')),
        label=label)


def _result_row(lig, affinity, top_names):
    name = _field(lig, 'Ligand', 'Unknown')
    return _RESULT_ROW.format(
        row_cls="top-row" if name in top_names else "", name=_esc(name),
        cls=_confidence(affinity)[0] if affinity is not None else "bad",
        raw=_esc(_cell(lig, 'Binding_Affinity')),
        modes=_esc(_field(lig, 'Binding_Modes', '-')),
        sim=_esc(_field(lig, 'SimScore', '-')), mw=_esc(_field(lig, 'MW', '-')),
        logp=_esc(_field(lig, 'LogP', '-')), status=_esc(_field(lig, 'Status', '-')))


def _clusters_html(clusters: Dict[str, List[Dict]]) -> str:
    if not clusters:
        return "<p class='muted'><em>No docked structures available for clustering.</em></p>\n"
    parts = []
    for ligand, ligand_clusters in clusters.items():
        parts.append(f"<h3>{_esc(ligand)}</h3>\n<ul>\n")
        for cluster in ligand_clusters:
            # `is not None`: 0.0 is a real affinity, absence is None.
            affs = [p['affinity'] for p in cluster['poses'] if p['affinity'] is not None]
            span = f" (Affinity: {min(affs):.2f} to {max(affs):.2f})" if affs else ""
            parts.append(f"  <li>Cluster {cluster['id']}: {len(cluster['poses'])} poses{span}</li>\n")
        parts.append("</ul>\n")
    return "".join(parts)


def _grid_box(grid_file) -> Optional[Dict]:
    if not grid_file or not os.path.exists(grid_file):
        return None
    try:
        config = runner._parse_grid_config(grid_file)
    except Exception as e:
        logger.debug(f"Could not parse grid config for viewer: {e}")
        return None
    if config and config.get('center') and config.get('size'):
        return {"center": list(config['center']), "size": list(config['size'])}
    return None


def generate_html_report(results_csv: str, poses_dir: str, output_file: str,
                         receptor_pdbqt: Optional[str] = None,
                         meta: Optional[Dict] = None,
                         grid_file: Optional[str] = None,
                         scorer_agreement: Optional[Dict] = None,
                         rmsd_threshold: float = 2.0) -> None:
    logger.info("[*] Generating HTML report...")
    try:
        with open(results_csv, 'r') as f:
            ligands = list(csv.DictReader(f))
    except (OSError, UnicodeDecodeError, csv.Error) as e:
        logger.warning(f"Could not parse results CSV: {e}")
        return
    if not ligands:
        logger.warning("No results to report")
        return

    rows = [(lig, _affinity(lig)) for lig in ligands]
    # Non-binding (>= 0) ligands docked fine but stay out of every
    # binder-only figure: ranking, histogram, scatter, averages.
    binders = [(lig, aff) for lig, aff in rows if aff is not None and aff < 0]
    affinities = [aff for _, aff in binders]
    docked = sum(aff is not None for _, aff in rows)
    ranked = sorted(binders, key=lambda item: item[1])
    top_names = {_field(lig, 'Ligand', 'Unknown') for lig, _ in ranked[:TOP_HITS]}

    points = []
    for lig, aff in binders:
        mw = _float(_cell(lig, 'MW'))
        if mw is not None and mw > 0:
            points.append((_field(lig, 'Ligand', '?'), mw, aff))

    cards = [
        _stat_card(len(ligands), "Ligands Screened"),
        _stat_card(f"{min(affinities):.2f}" if affinities else "—", "Best Binder (kcal/mol)"),
        _stat_card(f"{statistics.mean(affinities):.2f}" if affinities else "—",
                   "Average Affinity (binders)"),
        _stat_card(f"{sum(a < -6.0 for a in affinities)}/{len(affinities)}",
                   "Strong Binders (&lt; -6.0)"),
        _stat_card(f"{docked / len(ligands) * 100:.1f}%", "Success Rate (docked)"),
        _stat_card(docked, "Docked (incl. non-binding)"),
        _stat_card(docked - len(binders), "Non-binding (&ge; 0)"),
        _stat_card(len(ligands) - docked, "Failed / Unparseable"),
    ]
    meta_items = "".join(
        f'<div class="meta-item"><span class="meta-label">{_esc(k)}</span>'
        f'<span class="meta-value">{_esc(v)}</span></div>'
        for k, v in (meta or {}).items())
    clusters = cluster_poses(poses_dir, rmsd_threshold) if os.path.isdir(poses_dir) else {}

    document = _PAGE.format(
        css=_CSS, theme_js=_THEME_JS, table_js=_TABLE_JS, chart_js=_CHART_JS,
        generated=datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
        version=getattr(runner, "__version__", "2.0"),
        meta_items=meta_items or '<p class="muted">No run metadata supplied.</p>',
        stat_cards="\n                    ".join(cards),
        agreement_section=_agreement_section(scorer_agreement),
        top_rows="".join(_top_row(i, lig, aff)
                         for i, (lig, aff) in enumerate(ranked[:TOP_HITS], 1)),
        viewer=_build_viewer_section(ranked, poses_dir, receptor_pdbqt,
                                     output_file, _grid_box(grid_file)),
        histogram=_svg_histogram(affinities), scatter=_scatter_chart(points),
        all_rows="".join(_result_row(lig, aff, top_names) for lig, aff in rows),
        rmsd_threshold=rmsd_threshold, clusters=_clusters_html(clusters))

    try:
        with open(output_file, 'w', encoding='utf-8') as f:
            f.write(document)
        logger.info(f"[✔] HTML report generated: {output_file}")
    except (OSError, UnicodeEncodeError) as e:
        logger.warning(f"Could not write HTML report: {e}")


# Static HTML, CSS and JS below are emitted verbatim; they sit at the bottom
# so the logic above reads first.
_TOP_ROW = """
            <tr class="top-row">
                <td>{rank}</td>
                <td><strong>{name}</strong></td>
                <td class="{cls}"><strong>{affinity:.2f}</strong></td>
                <td>{modes}</td>
                <td class="{cls}">{label}</td>
            </tr>"""

_RESULT_ROW = """
            <tr class="{row_cls}">
                <td>{name}</td>
                <td class="{cls}">{raw}</td>
                <td>{modes}</td>
                <td>{sim}</td>
                <td>{mw}</td>
                <td>{logp}</td>
                <td>{status}</td>
            </tr>"""

_CSS = """
:root { --bg:#f5f7fa; --card:#fff; --text:#1f2d3d; --muted:#7f8c8d;
  --head-bg:#2c3e50; --head-fg:#fff; --th-bg:#34495e; --th-fg:#fff;
  --row-alt:#f4f6f8; --border:#dfe6e9; --accent:#27ae60; --code-bg:#ecf0f1; }
html[data-theme="dark"] { --bg:#10151b; --card:#1a222c; --text:#e6edf3;
  --muted:#8b98a5; --head-bg:#16202b; --head-fg:#e6edf3; --th-bg:#223041;
  --th-fg:#e6edf3; --row-alt:#141b23; --border:#2c3947; --accent:#2ecc71;
  --code-bg:#0d141c; }
* { box-sizing:border-box; }
body { font-family:-apple-system,Segoe UI,Arial,sans-serif; margin:0;
  background:var(--bg); color:var(--text); line-height:1.55; }
.layout { display:flex; align-items:flex-start; gap:0; max-width:1280px; margin:0 auto; }
.toc { position:sticky; top:0; align-self:flex-start; width:210px; flex:0 0 210px;
  padding:20px 14px; height:100vh; overflow-y:auto; border-right:1px solid var(--border); }
.toc h3 { margin:0 0 8px; font-size:13px; text-transform:uppercase; letter-spacing:.06em; color:var(--muted); }
.toc ul { list-style:none; margin:0; padding:0; }
.toc li { margin:2px 0; }
.toc a { display:block; padding:6px 10px; border-radius:6px; color:var(--text); text-decoration:none; font-size:14px; }
.toc a:hover { background:var(--row-alt); }
main { flex:1 1 auto; min-width:0; padding:18px 22px 60px; }
.header { background:linear-gradient(135deg,var(--head-bg),#1a2530); color:var(--head-fg); padding:24px 22px; border-radius:8px; margin-bottom:16px; }
.header h1 { margin:0 0 4px; font-size:22px; }
.header p { margin:0; opacity:.85; }
.section { background:var(--card); padding:18px 20px; margin:16px 0; border-radius:8px; box-shadow:0 2px 6px rgba(0,0,0,.07); scroll-margin-top:14px; }
.section h2 { margin-top:0; border-bottom:2px solid var(--accent); padding-bottom:6px; font-size:18px; }
table { width:100%; border-collapse:collapse; margin:10px 0; }
th { background:var(--th-bg); color:var(--th-fg); padding:9px; text-align:left; }
td { padding:8px 9px; border-bottom:1px solid var(--border); }
tr:hover { background:var(--row-alt); }
tr.top-row td:first-child::before { content:"\\2605 "; color:#f39c12; }
.stat-grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(150px,1fr)); gap:12px; }
.stat-box { background:var(--row-alt); border:1px solid var(--border); padding:14px; border-radius:8px; text-align:center; }
.stat-value { font-size:22px; font-weight:700; color:var(--accent); }
.stat-label { font-size:12px; color:var(--muted); margin-top:5px; }
.good { color:#27ae60; } .warning { color:#f39c12; } .bad { color:#e74c3c; }
.muted { color:var(--muted); }
.meta-grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(210px,1fr)); gap:10px; }
.meta-item { background:var(--row-alt); border:1px solid var(--border); border-radius:6px; padding:9px 12px; }
.meta-label { display:block; font-size:11px; text-transform:uppercase; letter-spacing:.05em; color:var(--muted); }
.meta-value { font-weight:700; }
.chart-svg { width:100%; max-width:760px; height:auto; color:var(--text); }
.chart-bar:hover { opacity:.75; cursor:pointer; }
.chart-label { font-size:12px; fill:currentColor; }
.chart-tip { position:fixed; display:none; pointer-events:none; background:#222; color:#fff; padding:5px 9px; border-radius:5px; font-size:12px; z-index:50; box-shadow:0 2px 8px rgba(0,0,0,.3); max-width:320px; }
.float-btn { position:fixed; top:12px; z-index:20; padding:6px 12px; border:1px solid var(--border); border-radius:6px; background:var(--card); color:var(--text); cursor:pointer; box-shadow:0 1px 4px rgba(0,0,0,.18); }
#theme-toggle { right:12px; } #print-btn { right:110px; }
.viewer-help { font-size:13px; color:var(--muted); }
.viewer-controls { margin:0 0 10px; display:flex; flex-wrap:wrap; gap:8px; align-items:center; }
.viewer-controls select, .viewer-controls button { padding:6px 10px; border:1px solid var(--border); border-radius:5px; background:var(--card); color:var(--text); cursor:pointer; }
#viewer-message { margin:0 0 8px; color:#e67e22; min-height:18px; }
.viewer-canvas { touch-action:none; width:100%; height:520px; background:#0b1622; border-radius:6px; }
@media (max-width:880px) { .layout { flex-direction:column; }
  .toc { position:static; width:100%; height:auto; flex:none; border-right:none; border-bottom:1px solid var(--border); }
  .toc ul { display:flex; flex-wrap:wrap; gap:4px; } main { padding:14px; }
  #print-btn { right:12px; } #theme-toggle { right:100px; } }
@media print { body { background:#fff; color:#000; margin:0; }
  .layout { display:block; max-width:none; }
  .toc, .float-btn, .no-print { display:none !important; }
  .section { box-shadow:none; break-inside:avoid-page; }
  a[href^="data:"]::after { content:" (ranking.csv embedded)"; } }
"""

_THEME_JS = """
(function(){ var t=document.getElementById('theme-toggle');
  var cur=localStorage.getItem('vs-theme');
  if(cur){ document.documentElement.setAttribute('data-theme',cur); }
  if(t){ t.onclick=function(){ var n=document.documentElement.getAttribute('data-theme')==='dark'?'light':'dark';
    document.documentElement.setAttribute('data-theme',n); localStorage.setItem('vs-theme',n); }; }
})();
"""
_TABLE_JS = """
(function(){ var s=document.getElementById('results-search');
  if(s){ s.oninput=function(){ var q=s.value.toLowerCase();
    document.querySelectorAll('#all-results tbody tr').forEach(function(tr){
      tr.style.display = tr.textContent.toLowerCase().indexOf(q)>=0 ? '' : 'none'; }); }; }
  document.querySelectorAll('#all-results th.sortable').forEach(function(th){
    th.onclick=function(){ var tb=th.closest('table').querySelector('tbody');
      var i=Array.prototype.indexOf.call(th.parentNode.children,th);
      var asc=!th.classList.contains('sort-asc');
      th.parentNode.querySelectorAll('th').forEach(function(c){c.classList.remove('sort-asc','sort-desc');});
      th.classList.add(asc?'sort-asc':'sort-desc');
      Array.prototype.slice.call(tb.children).sort(function(a,b){
        var x=a.children[i].textContent.trim(), y=b.children[i].textContent.trim();
        var nx=parseFloat(x), ny=parseFloat(y);
        if(!isNaN(nx)&&!isNaN(ny)) return asc?nx-ny:ny-nx;
        return asc? x.localeCompare(y): y.localeCompare(x); }).forEach(function(r){tb.appendChild(r);});
    }; });
})();
"""
_CHART_JS = """
(function(){ var tip=document.getElementById('chart-tip');
  if(!tip){ tip=document.createElement('div'); tip.id='chart-tip'; tip.className='chart-tip';
    document.body.appendChild(tip); }
  function bind(){ document.querySelectorAll('[data-tip]').forEach(function(el){
    el.addEventListener('mousemove',function(e){ tip.style.display='block';
      tip.textContent=el.getAttribute('data-tip'); tip.style.left=(e.clientX+12)+'px';
      tip.style.top=(e.clientY+12)+'px'; });
    el.addEventListener('mouseleave',function(){ tip.style.display='none'; }); }); }
  bind();
  window.addEventListener('load',function(){ if(window.selectHit){
    document.querySelectorAll('.scatter-pt').forEach(function(pt){
      pt.addEventListener('click',function(){ window.selectHit(pt.getAttribute('data-name')); }); }); } });
})();
"""

_NGL_MISSING = """
    <div class="section">
        <h2>🖥️ 3D Structure Viewer</h2>
        <p style="color:#e67e22;">
            ⚠️ 3D viewer unavailable — the NGL viewer library could not be
            downloaded (no internet during report generation). The rest of
            this report is unaffected. Regenerate the report online to get
            the interactive viewer.
        </p>
    </div>
"""

_NO_POSES = """
    <div class="section">
        <h2>🖥️ 3D Structure Viewer</h2>
        <p style="color:#e67e22;">
            No docked structures were available to display in the 3D viewer.
        </p>
    </div>
"""

_VIEWER_HTML = """
    <div class="section" id="viewer">
        <h2>🖥️ 3D Structure Viewer</h2>
        <p class="viewer-help">Receptor (cartoon) with the best docked pose of each top hit, plus the docking grid box when available. Fully self-contained — opens by double-clicking, no server needed. Click a point in the scatter plot to jump to that ligand.</p>
        <div class="viewer-controls no-print">
            <label for="viewer-select"><strong>View hit:</strong></label>
            <select id="viewer-select" onchange="vsShowHit()"></select>
            <button type="button" onclick="vsSpin()">Spin</button>
            <button type="button" onclick="vsReset()">Reset</button>
            <button type="button" onclick="vsOverlayAll()">Overlay all top hits</button>
            <button type="button" onclick="vsSnapshot()">📷 Snapshot</button>
            <label><input type="checkbox" id="vs-receptor" checked onchange="vsToggle('receptor')"> Receptor</label>
            <label><input type="checkbox" id="vs-ligand" checked onchange="vsToggle('ligand')"> Ligand</label>
            <label><input type="checkbox" id="vs-box" __BOX__ onchange="vsToggle('box')"> Grid box</label>
            <label><input type="checkbox" id="vs-labels" onchange="vsToggle('labels')"> Labels</label>
            <select id="vs-style" onchange="vsStyle()">
                <option value="ball+stick">Ball &amp; Stick</option>
                <option value="licorice">Licorice</option>
                <option value="hyperball">Hyperball</option>
                <option value="surface">Surface</option>
            </select>
        </div>
        <div id="viewer-message"></div>
        <div id="viewer-container" class="viewer-canvas"></div>
    </div>

    <div class="section" id="viewer-log" style="display:none;">
        <h2>🔍 Viewer Diagnostics</h2>
        <pre id="viewer-error"></pre>
    </div>

    <script>__NGL__</script>
    <script>
    (function () {
        var data = __DATA__;
        var receptorText = data.receptor || "";
        var hits = data.hits || [];
        var gridBox = data.gridBox || null;
        var stage = null;
        var components = { receptor: null, ligand: null, box: null };
        var currentStyle = "ball+stick";

        function vsShowHit() {
            var sel = document.getElementById("viewer-select");
            var name = sel.value;
            var msg = document.getElementById("viewer-message");
            var selected = null;
            for (var i = 0; i < hits.length; i++) { if (hits[i].name === name) selected = hits[i]; }
            if (!selected) return;
            if (typeof NGL === "undefined") { msg.textContent = "NGL viewer failed to load."; return; }
            if (stage) { stage.dispose(); stage = null; components = { receptor:null, ligand:null, box:null }; }
            var holder = document.getElementById("viewer-container");
            stage = new NGL.Stage("viewer-container", { backgroundColor: "#0b1622" });
            msg.textContent = "Loading " + name + "…";
            var jobs = [];
            if (receptorText) {
                jobs.push(stage.loadFile(new Blob([receptorText], { type: "text/plain" }), { ext: "pdb" }).then(function (o) {
                    components.receptor = o;
                    o.addRepresentation("cartoon", { colorScheme: "chainid", name: "receptor" });
                }));
            }
            jobs.push(stage.loadFile(new Blob([selected.pose], { type: "text/plain" }), { ext: "pdb" }).then(function (o) {
                components.ligand = o;
                o.addRepresentation(currentStyle, { colorScheme: "element", aspectRatio: 2.2, multipleBond: "symmetric", name: "ligand" });
            }));
            if (gridBox && gridBox.center && gridBox.size && document.getElementById("vs-box").checked) {
                try {
                    var c = gridBox.center, s = gridBox.size, hx=s[0]/2, hy=s[1]/2, hz=s[2]/2;
                    var shape = new NGL.Shape("Grid Box");
                    shape.addBox([c[0]-hx,c[1]-hy,c[2]-hz], [c[0]+hx,c[1]+hy,c[2]+hz], [0.18,0.8,0.44]);
                    components.box = stage.addComponentFromObject(shape);
                } catch (e) { /* box is optional */ }
            }
            Promise.all(jobs).then(function () {
                stage.autoView();
                msg.textContent = "";
                requestAnimationFrame(function () { if (stage && stage.viewer) stage.viewer.requestResize(); });
            }).catch(function (err) {
                msg.textContent = "Viewer error: " + err.message;
                document.getElementById("viewer-log").style.display = "";
                document.getElementById("viewer-error").textContent = err.stack || String(err);
            });
        }

        window.vsShowHit = vsShowHit;
        window.vsSpin = function () { if (stage) stage.toggleSpin(); };
        window.vsReset = function () { if (stage) stage.autoView(); };
        window.vsSnapshot = function () {
            if (!stage) return;
            stage.viewer.render(function () {
                var a = document.createElement("a");
                a.href = stage.viewer.canvas.toDataURL("image/png");
                a.download = "docking_view.png"; a.click();
            });
        };
        window.vsToggle = function (which) {
            if (!stage) return;
            var show = document.getElementById("vs-" + which).checked;
            if (which === "labels") {
                if (components.ligand) { show ? components.ligand.addRepresentation("label", { labelType:"atomname", name:"lbl" }) : components.ligand.removeRepresentation("lbl"); }
                return;
            }
            if (which === "receptor" && components.receptor) components.receptor.setVisibility(show);
            if (which === "ligand" && components.ligand) components.ligand.setVisibility(show);
            if (which === "box" && components.box) components.box.setVisibility(show);
        };
        window.vsStyle = function () {
            currentStyle = document.getElementById("vs-style").value;
            if (components.ligand) {
                components.ligand.removeRepresentation("ligand");
                components.ligand.addRepresentation(currentStyle, { colorScheme:"element", aspectRatio:2.2, multipleBond:"symmetric", name:"ligand" });
            }
        };
        window.vsOverlayAll = function () {
            if (!stage || !hits.length) return;
            for (var i = 0; i < hits.length; i++) {
                (function (h) {
                    stage.loadFile(new Blob([h.pose], { type: "text/plain" }), { ext: "pdb" }).then(function (o) {
                        o.addRepresentation(currentStyle, { colorScheme: "chainname", aspectRatio: 2.2, name: "ov" + i });
                    });
                })(hits[i]);
            }
            stage.autoView();
        };
        window.selectHit = function (name) {
            var sel = document.getElementById("viewer-select");
            if (!sel) return;
            for (var i = 0; i < sel.options.length; i++) { if (sel.options[i].value === name) { sel.selectedIndex = i; break; } }
            vsShowHit();
            document.getElementById("viewer-container").scrollIntoView({ behavior: "smooth", block: "center" });
        };

        window.addEventListener("resize", function () { if (stage && stage.viewer) stage.viewer.requestResize(); });
        document.getElementById("viewer-container").addEventListener("click", function () { if (stage && stage.viewer) stage.viewer.requestResize(); });
        window.addEventListener("load", function () {
            var sel = document.getElementById("viewer-select");
            hits.forEach(function (h) {
                var opt = document.createElement("option");
                opt.value = h.name;
                opt.textContent = h.name + " (" + (h.affinity != null ? h.affinity.toFixed(2) : "?") + " kcal/mol)";
                sel.appendChild(opt);
            });
            if (hits.length) { sel.value = hits[0].name; vsShowHit(); }
        });
    })();
    </script>
"""

_AGREEMENT = """
            <div class="section" id="agreement">
                <h2>🤝 Scorer Agreement ({title})</h2>
                <p class="muted"><em>Global, citable measure of scorer concordance
                across the screen (Spearman rank correlation).</em></p>
                <div class="stat-grid">
                    {rho_card}
                    {n_card}
                </div>
                <p>{lead} <strong>{strength}
                {direction}</strong> (|&rho;| = {magnitude:.3f}). {closing}</p>
                <p class="muted"><small>Note: the per-ligand
                <code>Agreement (heuristic)</code> column in
                <code>consensus_ranking.csv</code> is only a quick UI indicator
                (max(0, 100 &minus; |&Delta;|&times;10)) and is
                <strong>not</strong> a validated metric &mdash; do not cite it
                quantitatively.</small></p>
            </div>
"""

_PAGE = """<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
    <meta charset="UTF-8">
    <meta name="viewport" content="width=device-width, initial-scale=1.0">
    <title>Virtual Screening Results Report</title>
    <style>{css}</style>
</head>
<body>
    <button id="theme-toggle" class="float-btn" type="button">🌓 Theme</button>
    <button id="print-btn" class="float-btn no-print" type="button" onclick="window.print()">🖨️ PDF</button>
    <div class="layout">
        <nav class="toc">
            <h3>Contents</h3>
            <ul>
                <li><a href="#summary">Summary</a></li>
                <li><a href="#top">Top Hits</a></li>
                <li><a href="#viewer">3D Viewer</a></li>
                <li><a href="#dist">Affinity Distribution</a></li>
                <li><a href="#scatter">MW vs Affinity</a></li>
                <li><a href="#all">All Results</a></li>
                <li><a href="#clusters">Pose Clustering</a></li>
                <li><a href="#guide">Interpretation</a></li>
            </ul>
        </nav>
        <main>
            <div class="header">
                <h1>🧬 Virtual Screening Results Report</h1>
                <p>Generated: {generated} · AutoDock Toolkit v{version}</p>
            </div>

            <div class="section" id="summary">
                <h2>📊 Run Metadata</h2>
                <div class="meta-grid">{meta_items}</div>
                <h2 style="margin-top:18px;">Key Statistics</h2>
                <div class="stat-grid">
                    {stat_cards}
                </div>
            </div>

            {agreement_section}

            <div class="section" id="top">
                <h2>🏆 Top 10 Hits</h2>
                <table>
                    <tr><th>#</th><th>Ligand Name</th><th>Affinity (kcal/mol)</th><th>Poses</th><th>Confidence</th></tr>
                    {top_rows}
                </table>
            </div>

            {viewer}

            <div class="section" id="dist">
                <h2>📈 Affinity Distribution</h2>
                <p class="muted"><em>Histogram of binding affinities across all docked ligands (kcal/mol).</em></p>
                {histogram}
            </div>

            <div class="section" id="scatter">
                <h2>🔬 Molecular Weight vs Affinity</h2>
                <p class="muted"><em>Each point is a ligand; click a point to load it in the 3D viewer.</em></p>
                {scatter}
            </div>

            <div class="section" id="all">
                <h2>📋 All Results</h2>
                <input id="results-search" type="text" placeholder="Filter ligands…" class="no-print">
                <table id="all-results">
                    <tr>
                        <th class="sortable">Ligand</th>
                        <th class="sortable">Affinity</th>
                        <th class="sortable">Poses</th>
                        <th class="sortable">SimScore</th>
                        <th class="sortable">MW</th>
                        <th class="sortable">LogP</th>
                        <th class="sortable">Status</th>
                    </tr>
                    {all_rows}
                </table>
            </div>

            <div class="section" id="clusters">
                <h2>🔬 Pose Clustering Analysis</h2>
                <p class="muted"><em>Grouping of similar poses by RMSD (threshold: {rmsd_threshold} Å).</em></p>
{clusters}
            </div>

            <div class="section" id="guide">
                <h2>📖 Interpretation Guide</h2>
                <ul>
                    <li><strong>&lt; -10 kcal/mol:</strong> Excellent binder — investigate immediately</li>
                    <li><strong>-10 to -8 kcal/mol:</strong> Very good binder — high priority</li>
                    <li><strong>-8 to -6 kcal/mol:</strong> Good binder — validate further</li>
                    <li><strong>-6 to -4 kcal/mol:</strong> Weak binder — may need optimization</li>
                    <li><strong>&gt; -4 kcal/mol:</strong> Negligible binding — not promising</li>
                    <li><strong>0.0 kcal/mol:</strong> Docking error — check input format</li>
                </ul>
            </div>

            <div class="section" style="text-align:center; color:var(--muted);">
                <p><small>Report generated by AutoDock Virtual Screening Toolkit v{version}</small></p>
            </div>
        </main>
    </div>
    <script>{theme_js}</script>
    <script>{table_js}</script>
    <script>{chart_js}</script>
</body>
</html>
"""
