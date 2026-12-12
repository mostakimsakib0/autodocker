#!/usr/bin/env python3
"""PHASE 1: ADVANCED RESULT ANALYSIS."""
import csv
import json
import logging
import os
from datetime import datetime
from typing import Dict, List, Optional, Tuple

import runner  # noqa: E402,F401  (kept so the runner import cycle resolves the same way)

logger = logging.getLogger(__name__)

_RULE = "=" * 70 + "\n"
_DASH = "-" * 70 + "\n"
_Result = Tuple[str, Optional[float]]


def _score_sort_key(result: _Result) -> Tuple[bool, float]:
    score = result[1]
    return score is None, score if score is not None else float("inf")


def _score_csv(score: Optional[float]):
    return "FAILED" if score is None else score


def _score_text(score: Optional[float]) -> str:
    return "FAILED" if score is None else f"{score:.2f}"


def _num(value, default: float = 0.0) -> float:
    # Metadata and metrics come from JSON/CSV and may hold None or "" where a
    # number is formatted; those used to crash the report.
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def _write_text(path: str, lines: List[str], failure: str, success: str) -> None:
    try:
        with open(path, "w", encoding="utf-8") as f:
            f.write("".join(lines))
        logger.info(success)
    except IOError as e:
        logger.error(f"{failure}: {e}")
        raise


class ResultsAnalyzer:
    """Advanced results analysis with SimScore metrics."""

    def __init__(self, outdir: str, top_n: int = 20):
        self.outdir = outdir
        self.top_n = top_n
        self.results_file = os.path.join(outdir, "Results_full.txt")
        self.top_hits_file = os.path.join(outdir, "Top_hits.txt")
        self.csv_file = os.path.join(outdir, "ranking.csv")
        self.metrics_file = os.path.join(outdir, "metrics.txt")
        self.metadata_file = os.path.join(outdir, "ligand_metadata.json")
        self.metadata = self._load_metadata()

    def _load_metadata(self) -> Dict:
        if not os.path.exists(self.metadata_file):
            return {}
        try:
            with open(self.metadata_file, encoding="utf-8") as f:
                return json.load(f)
        except Exception as e:
            logger.warning(f"Could not load ligand metadata: {e}")
            return {}

    def _dock_file(self, name: str) -> str:
        return os.path.join(self.outdir, "docked", f"{name}_out.pdbqt")

    def save_ranking(self, results: List[_Result], mode: str = "simple",
                     metrics_dict: Optional[Dict] = None):
        """Save docking results with metrics."""
        results_sorted = sorted(results, key=_score_sort_key)

        try:
            with open(self.csv_file, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                if metrics_dict:
                    writer.writerow([
                        "Ligand", "Binding_Affinity", "SimScore", "Binding_Modes",
                        "Mode_Coverage", "MW", "LogP", "HBA", "HBD", "TPSA",
                        "Rotors", "ZINC_URL", "Docked_File", "Status"
                    ])
                    for lig, score in results_sorted:
                        metrics = metrics_dict.get(lig, {})
                        meta = self.metadata.get(lig, {})
                        status = metrics.get(
                            "status", "FAILED" if score is None else "OK")
                        writer.writerow([
                            lig, _score_csv(score), metrics.get('simscore', 0.0),
                            metrics.get('binding_modes', 1),
                            metrics.get('mode_coverage', ""),
                            meta.get("mw", ""), meta.get("logp", ""),
                            meta.get("hba", ""), meta.get("hbd", ""),
                            meta.get("tpsa", ""), meta.get("rotors", ""),
                            meta.get("source_url", ""),
                            metrics.get("dock_file", self._dock_file(lig)),
                            status])
                else:
                    writer.writerow(["Ligand", "Binding_Affinity", "Status"])
                    for lig, score in results_sorted:
                        writer.writerow(
                            [lig, _score_csv(score), "FAILED" if score is None else "OK"])
            logger.info(f"[✔] Ranking saved: {self.csv_file}")
        except IOError as e:
            logger.error(f"Failed to write ranking file: {e}")
            raise

        self._save_full_results(results_sorted)
        self._save_top_hits(results_sorted[:self.top_n], metrics_dict)

    def _save_full_results(self, results: List[_Result]):
        lines = [
            _RULE, "VIRTUAL SCREENING RESULTS\n", _RULE,
            f"Date: {datetime.now().isoformat()}\n",
            f"Total compounds screened: {len(results)}\n",
            f"Top-N report size: {self.top_n}\n",
            _RULE + "\n",
            "RANKING (by binding affinity):\n", _DASH,
            f"{'Rank':<6} {'Ligand':<35} {'Affinity (kcal/mol)':<15}\n", _DASH,
        ]
        lines += [f"{rank:<6} {name:<35} {_score_text(score):>10}\n"
                  for rank, (name, score) in enumerate(results, 1)]
        lines.append(_RULE)
        _write_text(self.results_file, lines, "Failed to save results",
                    f"[✔] Full results saved: {self.results_file}")

    def _save_top_hits(self, top_results: List[_Result],
                       metrics_dict: Optional[Dict] = None):
        lines = [
            _RULE, f"TOP {self.top_n} HITS FOR FURTHER ANALYSIS\n", _RULE,
            f"Date: {datetime.now().isoformat()}\n",
            _RULE + "\n",
        ]
        for rank, (name, score) in enumerate(top_results, 1):
            lines.append(f"\n{'─' * 70}\n{rank}. {name}\n")
            lines.append("   Binding Affinity: FAILED\n" if score is None
                         else f"   Binding Affinity: {score:.2f} kcal/mol\n")

            if metrics_dict and name in metrics_dict:
                metrics = metrics_dict[name]
                meta = self.metadata.get(name, {})
                lines.append(f"   Binding Modes: {metrics.get('binding_modes', 1)}\n")
                lines.append("   SimScore (pose consistency): "
                             f"{_num(metrics.get('simscore', 0.0)):.2f}\n")
                if metrics.get("mode_coverage") != "":
                    lines.append("   Mode Coverage: "
                                 f"{_num(metrics.get('mode_coverage', 0)):.2f}\n")
                if meta:
                    lines.append(f"   MW: {_num(meta.get('mw', 0)):.2f}; "
                                 f"LogP: {_num(meta.get('logp', 0)):.2f}\n")
                if meta.get("source_url"):
                    lines.append(f"   Source: {meta['source_url']}\n")
                lines.append("   Docked file: "
                             f"{metrics.get('dock_file', self._dock_file(name))}\n")

            if score is None:
                interp = "Docking failed - check ligand/receptor logs"
            elif score < -7:
                interp = "Strong binder - HIGH PRIORITY"
            elif score < -5:
                interp = "Moderate binder - MEDIUM PRIORITY"
            else:
                interp = "Weak binder - LOW PRIORITY"
            lines.append(f"   Interpretation: {interp}\n")
            lines.append(f"   Next steps: inspect docked/{name}.log and rerun if needed\n"
                         if score is None else "   Next steps: MD/ADMET screening\n")
        lines.append("\n" + _RULE)
        _write_text(self.top_hits_file, lines, "Failed to save top hits",
                    f"[✔] Top hits saved: {self.top_hits_file}")

    def save_metrics_report(self, results: List[_Result], metrics_dict: Dict):
        """Save detailed metrics report."""
        affinities = [score for _, score in results if score is not None]
        failed = len(results) - len(affinities)
        lines = [
            _RULE, "ADVANCED METRICS ANALYSIS\n", _RULE,
            f"Generated: {datetime.now().isoformat()}\n\n",
            "SUMMARY STATISTICS\n", _DASH,
            f"Total compounds: {len(results)}\n",
            f"Successful dockings: {len(affinities)}\n",
            f"Failed dockings: {failed}\n",
        ]
        if affinities:
            lines += [f"Best affinity: {min(affinities):.2f} kcal/mol\n",
                      f"Worst affinity: {max(affinities):.2f} kcal/mol\n",
                      f"Mean affinity: {sum(affinities)/len(affinities):.2f} kcal/mol\n\n"]
        else:
            lines.append("\n")
        lines += ["DETAILED METRICS\n", _DASH,
                  f"{'Ligand':<30} {'Affinity':<12} {'SimScore':<12} {'Modes':<8} {'MW':<10} {'LogP':<8}\n",
                  _DASH]
        for name, score in sorted(results, key=_score_sort_key):
            metrics = metrics_dict.get(name, {})
            meta = self.metadata.get(name, {})
            mw = meta.get("mw", "")
            logp = meta.get("logp", "")
            # mw == 0 is rendered blank (unchanged); logp == 0.0 is shown.
            mw_text = f"{mw:.2f}" if isinstance(mw, (int, float)) and mw else ""
            logp_text = f"{logp:.2f}" if isinstance(logp, (int, float)) else ""
            modes = metrics.get('binding_modes', 1)
            if modes is None:
                modes = 1
            lines.append(
                f"{name:<30} {_score_text(score):>10}  "
                f"{_num(metrics.get('simscore', 0.0)):>10.2f}  "
                f"{modes:>6}  {mw_text:>8}  {logp_text:>6}\n")
        lines += ["\n" + _RULE, "INTERPRETATION GUIDE:\n",
                  "  Affinity: Lower (more negative) = stronger binding\n",
                  "  SimScore: protocol-style RMSD convergence; higher = more consistent poses\n",
                  "  Mode coverage: generated modes / requested modes\n",
                  "  Modes: Number of distinct binding poses found\n", _RULE]
        _write_text(self.metrics_file, lines, "Failed to save metrics",
                    f"[✔] Metrics report saved: {self.metrics_file}")
