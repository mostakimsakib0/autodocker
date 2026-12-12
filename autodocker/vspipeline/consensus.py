#!/usr/bin/env python3
"""PHASE 4: CONSENSUS SCORING + SMINA DOCKING."""
import logging
import os
import re
import subprocess
from multiprocessing import Pool
from typing import Dict, List, Optional, Tuple

# Tool paths and COMMAND_TIMEOUT are read through runner at call time so tests
# and the CLI can override them.
import runner  # noqa: E402

logger = logging.getLogger(__name__)


def consensus_rank(vina_affinity: float, smina_affinity: Optional[float]) -> Dict:
    """Per-ligand consensus for UI coloring/sorting.

    ``agreement`` is a heuristic indicator only (100 - 10 * |vina - smina|,
    floored at 0), not a statistic; cite :func:`scorer_agreement_spearman`.
    """
    if smina_affinity is None:
        return {'vina': vina_affinity, 'smina': None, 'consensus': vina_affinity, 'agreement': 0}
    return {
        'vina': vina_affinity,
        'smina': smina_affinity,
        'consensus': (vina_affinity + smina_affinity) / 2,
        'agreement': max(0, 100 - abs(vina_affinity - smina_affinity) * 10),
    }


def _rankdata(values: List[float]) -> List[float]:
    """1-based average ranks, ties share the mean rank ([10, 20, 20, 30] -> [1, 2.5, 2.5, 4])."""
    n = len(values)
    order = sorted(range(n), key=values.__getitem__)
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[order[j + 1]] == values[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg
        i = j + 1
    return ranks


def _pearson(a: List[float], b: List[float]) -> float:
    n = len(a)
    if n < 2:
        return 0.0
    ma = sum(a) / n
    mb = sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = sum((x - ma) ** 2 for x in a)
    db = sum((y - mb) ** 2 for y in b)
    if da == 0 or db == 0:
        return 0.0
    return num / (da ** 0.5 * db ** 0.5)


def scorer_agreement_spearman(vina_scores: List[Optional[float]],
                              smina_scores: List[Optional[float]]):
    """Spearman rho and paired count ``n`` between two scorers.

    Returns ``(None, n)`` for fewer than 2 pairs or when either scorer has
    constant ranks. Pure Python on purpose: measured 2.8 s at n=1e5 and 13 s
    at n=1e6 (tie-heavy data), negligible next to the docking that produces
    the scores, and rho is stored unrounded in the run summary so a numpy
    path would change its last digits.
    """
    pairs = [(float(v), float(s)) for v, s in zip(vina_scores, smina_scores)
             if v is not None and s is not None]
    n = len(pairs)
    if n < 2:
        return None, n
    rv = _rankdata([v for v, _ in pairs])
    rs = _rankdata([s for _, s in pairs])
    if all(r == rv[0] for r in rv) or all(r == rs[0] for r in rs):
        return None, n
    return _pearson(rv, rs), n


def run_smina_docking(
    receptor_pdbqt: str,
    ligand_pdbqt: str,
    output_pdbqt: str,
    cx: float, cy: float, cz: float,
    sx: float, sy: float, sz: float,
    exhaustiveness: int = 8,
    seed: Optional[int] = None,
) -> Optional[float]:
    """Run SMINA docking and return best affinity."""
    if runner.SMINA is None:
        logger.debug("SMINA not available")
        return None

    cmd = [
        runner.SMINA,
        "-r", receptor_pdbqt,
        "-l", ligand_pdbqt,
        "-o", output_pdbqt,
        "--center_x", str(cx),
        "--center_y", str(cy),
        "--center_z", str(cz),
        "--size_x", str(sx),
        "--size_y", str(sy),
        "--size_z", str(sz),
        "--num_modes", "1",
        "--exhaustiveness", str(exhaustiveness),
    ]
    if seed is not None:
        cmd += ["--seed", str(seed)]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        timeout=runner.COMMAND_TIMEOUT
    )

    if result.returncode != 0:
        raise RuntimeError(
            f"SMINA docking failed:\nSTDERR:\n{result.stderr}\nSTDOUT:\n{result.stdout}"
        )

    if not os.path.exists(output_pdbqt):
        raise RuntimeError("SMINA did not produce output file")

    with open(output_pdbqt) as f:
        if not any(line.startswith("MODEL") for line in f):
            raise RuntimeError("SMINA produced no docking poses")

    aff = _parse_smina_affinity(result.stdout)
    if aff is None:
        raise RuntimeError("Could not extract affinity from SMINA output")
    return aff


def _parse_smina_affinity(stdout: str) -> Optional[float]:
    """Extract the best-mode affinity (kcal/mol) from SMINA stdout.

    Prefers the ``mode | affinity`` table (first data row = best mode); SMINA
    emits ``0 | -7.5 | 0.0`` so the affinity is the second pipe-delimited
    column. Falls back to the first digit-leading line for non-standard
    output.
    """
    lines = stdout.splitlines()
    for i, line in enumerate(lines):
        if re.search(r"mode\s*\|\s*affinity", line):
            for nxt in lines[i + 1:]:
                if not nxt.strip():
                    continue
                cols = [c.strip() for c in nxt.split('|')]
                cand = cols[1] if len(cols) >= 2 else None
                if cand is None:
                    toks = nxt.split()
                    cand = toks[1] if len(toks) >= 2 else None
                if cand is not None:
                    try:
                        return float(cand)
                    except ValueError:
                        pass
                break
    for line in lines:
        toks = line.split()
        if len(toks) >= 2 and toks[0].isdigit():
            try:
                return float(toks[1])
            except ValueError:
                continue
    return None


def _smina_score_one(task):
    """Worker: dock a single ligand with SMINA. Picklable for Pool."""
    receptor, lig, out, cx, cy, cz, sx, sy, sz, exhaustiveness, seed = task
    name = os.path.basename(lig).replace(".pdbqt", "")
    try:
        score = run_smina_docking(
            receptor, lig, out, cx, cy, cz, sx, sy, sz,
            exhaustiveness=exhaustiveness, seed=seed)
    except Exception as e:
        return name, None, str(e)
    return name, score, None


def _run_smina_scoring(receptor: str, ligands: List[str], outdir: str,
                       grid: Tuple[float, float, float, float, float, float],
                       vina_params: Dict,
                       num_processes: int = 1) -> Dict[str, float]:
    """Run SMINA scoring for every ligand. Returns {name: smina_affinity}.

    Per-ligand failures are logged and skipped (never fatal). Docking is
    parallelized with a process pool (like Vina) when ``num_processes > 1``.
    """
    cx, cy, cz, sx, sy, sz = grid
    exhaustiveness = int(vina_params.get('exhaustiveness', 8)) if vina_params else 8
    seed = vina_params.get('seed') if vina_params else None
    smina_scores = {}
    dock_dir = os.path.join(outdir, "docked")
    os.makedirs(dock_dir, exist_ok=True)

    tasks = [
        (receptor, lig, os.path.join(dock_dir, os.path.basename(lig)
         .replace(".pdbqt", "") + "_smina.pdbqt"),
         cx, cy, cz, sx, sy, sz, exhaustiveness, seed)
        for lig in ligands
    ]

    def _collect(results):
        for name, score, err in results:
            if err is not None:
                logger.warning(f"  [!] SMINA failed for {name}: {err}")
            elif score is not None:
                smina_scores[name] = score

    if num_processes > 1:
        try:
            with Pool(num_processes) as pool:
                _collect(pool.imap_unordered(_smina_score_one, tasks))
        except Exception as e:
            logger.warning(
                f"  [!] SMINA parallel scoring failed ({e}); retrying serially")
            _collect(_smina_score_one(t) for t in tasks)
    else:
        _collect(_smina_score_one(t) for t in tasks)

    logger.info(
        f"[*] SMINA scored {len(smina_scores)}/{len(ligands)} ligands")
    return smina_scores
