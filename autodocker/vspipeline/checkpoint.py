#!/usr/bin/env python3
"""CHECKPOINT/RESUME SYSTEM."""
import json
import logging
import os
from datetime import datetime
from typing import Dict, List, Optional, Tuple

import runner  # noqa: E402,F401  (kept so the runner import cycle resolves the same way)

logger = logging.getLogger(__name__)


class DockingCheckpoint:
    """Manages docking progress and resume capability."""

    def __init__(self, outdir: str):
        self.outdir = outdir
        self.checkpoint_file = os.path.join(outdir, ".docking_checkpoint.json")
        self.journal_file = os.path.join(outdir, ".docking_checkpoint.jsonl")
        self.completed = self._load_checkpoint()

    def _load_checkpoint(self) -> Dict:
        """Read the consolidated .json, then replay the append-only .jsonl
        journal (later entries win) to recover results saved since the last
        flush."""
        data: Dict = {}
        if os.path.exists(self.checkpoint_file):
            try:
                with open(self.checkpoint_file, "r", encoding="utf-8") as f:
                    data = json.load(f)
            except Exception as e:
                logger.warning(
                    f"Could not load checkpoint JSON: {e}. Starting fresh.")
                data = {}
        if os.path.exists(self.journal_file):
            try:
                with open(self.journal_file, "r", encoding="utf-8") as f:
                    for line in f:
                        if not line.strip():
                            continue
                        try:
                            rec = json.loads(line)
                            data[rec["name"]] = {
                                "score": rec["score"],
                                "timestamp": rec.get("timestamp"),
                                "metrics": rec.get("metrics", {}),
                            }
                        except Exception:
                            continue  # torn last line after a crash
            except Exception as e:
                logger.warning(f"Could not replay checkpoint journal: {e}")
        if data:
            logger.info(
                f"[✔] Loaded checkpoint: {len(data)} ligands already docked")
        return data

    def is_completed(self, ligand_name: str) -> bool:
        return ligand_name in self.completed

    def save_result(self, ligand_name: str, score: float, metrics: Optional[Dict] = None):
        """Record a result: one O(1) journal append per ligand instead of
        rewriting the whole JSON (which was O(N**2) I/O). :meth:`flush`
        consolidates at the end of a run."""
        rec = {
            "score": score,
            "timestamp": datetime.now().isoformat(),
            "metrics": metrics or {},
        }
        self.completed[ligand_name] = rec
        try:
            with open(self.journal_file, "a", encoding="utf-8") as f:
                f.write(json.dumps({"name": ligand_name, **rec}) + "\n")
        except Exception as e:
            logger.warning(f"Failed to journal checkpoint: {e}")
            self._persist()

        # Seed the .json on the first save so external checks see it at once.
        if not os.path.exists(self.checkpoint_file):
            self._persist()

    def _persist(self):
        try:
            with open(self.checkpoint_file, "w", encoding="utf-8") as f:
                json.dump(self.completed, f, indent=2)
        except Exception as e:
            logger.warning(f"Failed to save checkpoint: {e}")

    def flush(self):
        self._persist()

    def get_results(self) -> List[Tuple[str, float]]:
        return [(name, data["score"]) for name, data in self.completed.items()]

    def get_metrics(self) -> Dict:
        return {name: data.get("metrics", {}) for name, data in self.completed.items()}
