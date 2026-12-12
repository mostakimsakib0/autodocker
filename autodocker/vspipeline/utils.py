"""Subprocess runner and PDB/chain helpers shared across the pipeline."""
import logging
import os
import re
import subprocess
from typing import Dict, List, Optional, Tuple

# Tool globals are read through runner at call time so tests can monkeypatch them.
import runner  # noqa: E402

logger = logging.getLogger(__name__)


def _joined(cmd_list: List[str]) -> str:
    # str() so a Path argument cannot turn a failure log into a TypeError
    return " ".join(map(str, cmd_list))


def run(cmd_list: List[str], capture: bool = False,
        extra_env: Optional[Dict[str, str]] = None) -> Optional[Tuple[str, str, int]]:
    env = {**os.environ, **extra_env} if extra_env else None
    try:
        if capture:
            result = subprocess.run(
                cmd_list, capture_output=True, text=True, timeout=runner.COMMAND_TIMEOUT,
                env=env)
            if result.returncode != 0:
                raise subprocess.CalledProcessError(
                    result.returncode, cmd_list, output=result.stdout, stderr=result.stderr)
            return result.stdout, result.stderr, result.returncode
        subprocess.run(cmd_list, check=True, timeout=runner.COMMAND_TIMEOUT, env=env)
    except subprocess.TimeoutExpired:
        logger.error(f"Command timed out: {_joined(cmd_list)}")
        raise
    except subprocess.CalledProcessError as e:
        logger.error(f"Command failed with return code {e.returncode}: {_joined(cmd_list)}")
        raise
    except FileNotFoundError:
        logger.error(f"Command not found: {_joined(cmd_list)}")
        raise


def parse_pdb_coords(pdb_path: str) -> Tuple[List[float], List[float], List[float]]:
    xs, ys, zs = [], [], []
    try:
        with open(pdb_path) as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")):
                    # appends are sequential on purpose: a bad y leaves xs one longer than ys
                    try:
                        xs.append(float(line[30:38]))
                        ys.append(float(line[38:46]))
                        zs.append(float(line[46:54]))
                    except ValueError:
                        logger.warning(f"Skipping malformed PDB line: {line.strip()}")
    except IOError as e:
        logger.error(f"Cannot read PDB file {pdb_path}: {e}")
        raise

    if not xs:
        raise ValueError(f"No ATOM records found in {pdb_path}")
    return xs, ys, zs


def _safe_ligand_id(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]", "_", name.strip().lower()) or "compound"


def get_chains(pdb_file: str) -> List[str]:
    chains = set()
    try:
        with open(pdb_file) as f:
            for line in f:
                # a short ATOM line raises IndexError and falls back to ["A"], as before
                if line.startswith("ATOM") and line[21].strip():
                    chains.add(line[21])
    except Exception as e:
        logger.warning(f"Could not parse chains: {e}")
        return ["A"]
    return sorted(chains) or ["A"]


def _parse_chain_selection(chain: str, available: List[str]) -> List[str]:
    choice = (chain or "").strip()
    if not choice or choice.lower() in {"all", "*"}:
        return available

    selected = [c.upper() for c in re.split(r"[,\s]+", choice) if c]
    invalid = [c for c in selected if c not in available]
    if invalid:
        raise ValueError(
            f"Invalid chain(s): {', '.join(invalid)}. Available chains: {', '.join(available)}")
    return selected
