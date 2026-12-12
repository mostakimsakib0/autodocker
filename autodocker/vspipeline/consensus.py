#!/usr/bin/env python3
"""PHASE 4: CONSENSUS SCORING + SMINA DOCKING."""
import logging
import os
import re
import subprocess
import tempfile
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


def consensus_scores(pairs: List[Tuple[str, float, float]],
                     rank_normalize: bool = False) -> List[Dict]:
    """Consensus dicts (same shape as :func:`consensus_rank`) for (name, vina, smina) triples.

    Scorers on one scale (SMINA's default scoring is the Vina function) are
    averaged raw, exactly as :func:`consensus_rank` does. A different function
    such as vinardo is not on the Vina scale, so each score becomes its rank
    fraction (rank / n, 1 = best, ties share the mean rank) before averaging.
    ``consensus`` is then a mean rank fraction, not kcal/mol, and ``agreement``
    is 100 - 100 * |rank fraction difference|.
    """
    if not rank_normalize:
        return [consensus_rank(vina, smina) for _, vina, smina in pairs]
    n = len(pairs)
    vina_ranks = _rankdata([vina for _, vina, _ in pairs])
    smina_ranks = _rankdata([smina for _, _, smina in pairs])
    rows = []
    for (_, vina, smina), rv, rs in zip(pairs, vina_ranks, smina_ranks):
        fv, fs = rv / n, rs / n
        rows.append({'vina': vina, 'smina': smina, 'consensus': (fv + fs) / 2,
                     'agreement': max(0, 100 - abs(fv - fs) * 100)})
    return rows


def agreement_basis(mode: str, scoring: str) -> Tuple[str, str]:
    """(what the rho compares, what it does not show) for the report and the CSV footer."""
    same_pose = mode == "score"
    default = scoring == "default"
    function = "SMINA (default scoring)" if default else f"SMINA-{scoring}"
    label = (f"Vina vs {function} scoring of the same pose" if same_pose
             else f"Vina vs {function} independent re-dock")
    if default:
        caveat = ("SMINA's default scoring function is the Vina scoring function, so this rho "
                  + ("is close to 1 by construction" if same_pose else
                     "mostly reflects search reproducibility")
                  + " and is not independent agreement between two scoring functions.")
    elif same_pose:
        caveat = ("Both functions evaluate the same Vina pose: this compares two scoring "
                  "functions, not two independent searches.")
    else:
        caveat = "Independent pose search and a different scoring function."
    return label, caveat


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
    scoring: Optional[str] = None,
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
    if scoring and scoring != "default":
        cmd += ["--scoring", scoring]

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


def smina_rescore_pose(receptor: str, pose_pdbqt: str, scoring: Optional[str] = None) -> float:
    """Score one existing pose with SMINA: no search, no minimization."""
    if runner.SMINA is None:
        raise RuntimeError("SMINA not available")
    cmd = [runner.SMINA, "-r", receptor, "-l", pose_pdbqt, "--score_only"]
    if scoring and scoring != "default":
        cmd += ["--scoring", scoring]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=runner.COMMAND_TIMEOUT)
    if result.returncode != 0:
        raise RuntimeError(
            f"SMINA scoring failed:\nSTDERR:\n{result.stderr}\nSTDOUT:\n{result.stdout}")
    match = re.search(r"Affinity:\s*(-?\d+(?:\.\d+)?)", result.stdout)
    if match is None:
        raise RuntimeError("Could not extract affinity from SMINA --score_only output")
    return float(match.group(1))


def _first_model(pdbqt_path: str) -> str:
    """Text of model 1 (Vina's best pose) without the MODEL/ENDMDL lines."""
    lines = []
    with open(pdbqt_path) as f:
        for line in f:
            if line.startswith("ENDMDL"):
                break
            if not line.startswith("MODEL"):
                lines.append(line)
    return "".join(lines)


def _smina_rescore_one(task):
    """Worker: score ligand ``lig``'s best Vina pose with SMINA."""
    receptor, lig, vina_out, scoring = task
    name = os.path.basename(lig).replace(".pdbqt", "")
    try:
        with tempfile.TemporaryDirectory() as tmp:
            pose = os.path.join(tmp, name + "_best.pdbqt")
            with open(pose, "w") as f:
                f.write(_first_model(vina_out))
            return name, smina_rescore_pose(receptor, pose, scoring), None
    except Exception as e:
        return name, None, str(e)


def _smina_score_one(task):
    """Worker: dock a single ligand with SMINA. Picklable for Pool."""
    receptor, lig, out, cx, cy, cz, sx, sy, sz, exhaustiveness, seed, *extra = task
    name = os.path.basename(lig).replace(".pdbqt", "")
    # Only passed when set, so the default call is the one it always was.
    options = {"scoring": extra[0]} if extra else {}
    try:
        score = run_smina_docking(
            receptor, lig, out, cx, cy, cz, sx, sy, sz,
            exhaustiveness=exhaustiveness, seed=seed, **options)
    except Exception as e:
        return name, None, str(e)
    return name, score, None


def _run_smina_scoring(receptor: str, ligands: List[str], outdir: str,
                       grid: Tuple[float, float, float, float, float, float],
                       vina_params: Dict,
                       num_processes: int = 1,
                       mode: str = "redock",
                       scoring: str = "default") -> Dict[str, float]:
    """Run SMINA scoring for every ligand. Returns {name: smina_affinity}.

    ``mode="redock"`` runs a full SMINA search per ligand. ``mode="score"``
    only scores each ligand's best Vina pose (``docked/<name>_out.pdbqt``).

    Per-ligand failures are logged and skipped (never fatal). Docking is
    parallelized with a process pool (like Vina) when ``num_processes > 1``.
    """
    cx, cy, cz, sx, sy, sz = grid
    exhaustiveness = int(vina_params.get('exhaustiveness', 8)) if vina_params else 8
    seed = vina_params.get('seed') if vina_params else None
    smina_scores = {}
    dock_dir = os.path.join(outdir, "docked")
    os.makedirs(dock_dir, exist_ok=True)

    extra = () if scoring == "default" else (scoring,)
    tasks = [
        (receptor, lig, os.path.join(dock_dir, os.path.basename(lig)
         .replace(".pdbqt", "") + "_smina.pdbqt"),
         cx, cy, cz, sx, sy, sz, exhaustiveness, seed, *extra)
        for lig in ligands
    ]

    def _collect(results):
        for name, score, err in results:
            if err is not None:
                logger.warning(f"  [!] SMINA failed for {name}: {err}")
            elif score is not None:
                smina_scores[name] = score

    if mode == "score":
        # ~0.07 s per ligand measured, less than starting a pool: always serial.
        _collect(_smina_rescore_one((receptor, lig, os.path.join(
            dock_dir, os.path.basename(lig).replace(".pdbqt", "") + "_out.pdbqt"), scoring))
            for lig in ligands)
    elif num_processes > 1:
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
