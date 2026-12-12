"""Docking with resume, SimScore and pose metrics.

Tool paths, the checkpoint class and the pdbqt helpers are looked up on the
``runner`` module at call time so tests can monkeypatch them there.
"""
import logging
import os
import re
import shlex
import subprocess
import time
from collections import Counter
from multiprocessing import Pool
from typing import Dict, List, Optional, Tuple

import runner  # noqa: E402  (partially initialised during runner's own import)

logger = logging.getLogger(__name__)

# Per-binary and per-file inspections that would otherwise repeat for every ligand.
_VINA_THREADS_CACHE: Dict[str, bool] = {}
_VINA_TYPE_CACHE: Dict[str, str] = {}
_GRID_CACHE: Dict[Tuple[str, float], Dict] = {}
_RECEPTOR_CACHE: Dict[str, Tuple[bool, bool]] = {}

_GRID_KEYS = ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z")


def _ligand_name(path: str) -> str:
    # replace (not removesuffix) on purpose: output names must match the checkpoint's keys.
    return os.path.basename(path).replace(".pdbqt", "")


def _parse_vina_modes(vina_output: str) -> List[Dict[str, float]]:
    modes = []
    for line in vina_output.splitlines():
        parts = line.split()
        if len(parts) >= 4 and parts[0].isdigit():
            try:
                modes.append({
                    "mode": int(parts[0]),
                    "affinity": float(parts[1]),
                    "rmsd_lb": float(parts[2]),
                    "rmsd_ub": float(parts[3]),
                })
            except ValueError:
                continue
    return modes


def _calculate_protocol_simscore(modes: List[Dict[str, float]]) -> Tuple[float, float, float]:
    """Fractions of non-best modes within the Vina RMSD bounds (lb < 1.6, ub < 3.2)."""
    others = [m for m in modes if m.get("mode") != 1]
    if not others:
        return 0.0, 0.0, 0.0
    lb = sum(m["rmsd_lb"] < 1.6 for m in others) / len(others)
    ub = sum(m["rmsd_ub"] < 3.2 for m in others) / len(others)
    return (lb + ub) / 2, lb, ub


def _calculate_coordinate_simscore(output_pdbqt: str, threshold: float = 2.0) -> float:
    """Fallback when Vina printed no RMSD columns: share of poses within ``threshold`` of pose 1."""
    try:
        models = []
        current = []
        with open(output_pdbqt) as f:
            for line in f:
                if line.startswith("MODEL"):
                    current = []
                elif line.startswith("ENDMDL"):
                    if current:
                        models.append(current)
                elif line.startswith(("ATOM", "HETATM")):
                    try:
                        current.append((float(line[30:38]), float(line[38:46]),
                                        float(line[46:54])))
                    except ValueError:
                        pass

        if len(models) <= 1:
            return 1.0

        consistent = sum(_calculate_rmsd(models[0], m) < threshold for m in models[1:])
        simscore = consistent / (len(models) - 1)
        logger.debug(
            f"SimScore: {simscore:.2f} ({consistent}/{len(models)-1} poses < {threshold}Å)")
        return simscore
    except Exception as e:
        logger.debug(f"SimScore calculation failed: {e}")
        return 0.0


def _calculate_rmsd(coords1: List[Tuple[float, float, float]],
                    coords2: List[Tuple[float, float, float]]) -> float:
    # 999.0 (not inf) is the contract for mismatched atom counts; report.py's separate RMSD differs on purpose.
    if len(coords1) != len(coords2):
        return 999.0
    # Poses hold tens of atoms and there are ~9 per ligand: numpy's array setup costs more than this loop.
    sum_sq = sum((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2
                 for a, b in zip(coords1, coords2))
    return (sum_sq / len(coords1)) ** 0.5


def _calculate_metrics(ligand_pdbqt: str, output_pdbqt: str, vina_output: str = "",
                       expected_modes: Optional[int] = None) -> Dict:
    metrics = {}
    try:
        vina_modes = _parse_vina_modes(vina_output)
        if vina_modes:
            simscore, lb, ub = _calculate_protocol_simscore(vina_modes)
            metrics["binding_modes"] = len(vina_modes)
            metrics["simscore"] = simscore
            metrics["rmsd_lb_pass_fraction"] = lb
            metrics["rmsd_ub_pass_fraction"] = ub
        else:
            with open(output_pdbqt) as f:
                modes = sum(1 for line in f if line.startswith("MODEL"))
            metrics["binding_modes"] = modes if modes > 0 else 1
            metrics["simscore"] = _calculate_coordinate_simscore(output_pdbqt)
            metrics["rmsd_lb_pass_fraction"] = 0.0
            metrics["rmsd_ub_pass_fraction"] = 0.0

        if expected_modes:
            metrics["mode_coverage"] = min(metrics["binding_modes"] / expected_modes, 1.0)
    except Exception as e:
        logger.debug(f"Metrics calculation error: {e}")
        metrics["binding_modes"] = 1
        metrics["simscore"] = 0.0
        metrics["rmsd_lb_pass_fraction"] = 0.0
        metrics["rmsd_ub_pass_fraction"] = 0.0
    return metrics


def _extract_score(output: str) -> float:
    """Best (lowest) affinity from the Vina mode table, else the REMARK VINA RESULT line."""
    if not output:
        raise ValueError("Empty docking output")

    best = None
    for line in output.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0].isdigit():
            try:
                score = float(parts[1])
            except ValueError:
                continue
            if best is None or score < best:
                best = score
    if best is not None:
        return best

    match = re.search(r"REMARK VINA RESULT:\s*([-\d.]+)", output)
    if match:
        return float(match.group(1))
    raise ValueError("No valid affinity found")


def _parse_grid_triplet(value: str, label: str) -> Tuple[float, float, float]:
    """Strict 'X,Y,Z' parse: malformed input raises instead of falling back to auto-detection."""
    parts = [p.strip() for p in value.split(',')]
    if len(parts) != 3:
        raise ValueError(
            f"--{label} must be three comma-separated values 'X,Y,Z', got '{value}'")
    try:
        result = tuple(float(p) for p in parts)
    except ValueError:
        raise ValueError(f"--{label} values must be floats, got '{value}'")
    if any(v != v for v in result):
        raise ValueError(f"--{label} values must be finite floats, got '{value}'")
    return result


def _parse_grid_config(grid_file: str) -> Dict[str, float]:
    # Keyed by mtime so an edited grid file is re-read, but N ligands parse it once.
    try:
        mtime = os.path.getmtime(grid_file)
    except OSError:
        mtime = -1.0
    cache_key = (grid_file, mtime)
    if cache_key in _GRID_CACHE:
        return _GRID_CACHE[cache_key]

    config = {}
    try:
        with open(grid_file, 'r') as f:
            for line in f:
                line = line.strip()
                if '=' in line and not line.startswith('#'):
                    key, val = line.split('=', 1)
                    try:
                        config[key.strip().lower()] = float(val.strip())
                    except ValueError:
                        pass
    except Exception as e:
        raise RuntimeError(f"Cannot read grid config file {grid_file}: {e}")

    missing = [k for k in _GRID_KEYS if k not in config]
    if missing:
        raise ValueError(f"Grid config missing required parameters: {missing}")

    sx, sy, sz = config['size_x'], config['size_y'], config['size_z']
    if sx <= 0 or sy <= 0 or sz <= 0:
        raise ValueError(f"Invalid grid box size: {sx}x{sy}x{sz} (must be > 0)")
    if sx > 80 or sy > 80 or sz > 80:
        raise ValueError(f"Invalid grid box size: {sx}x{sy}x{sz} (must be <= 80)")

    _GRID_CACHE[cache_key] = config
    return config


def _cached_receptor_check(receptor: str) -> Tuple[bool, bool]:
    if receptor not in _RECEPTOR_CACHE:
        _RECEPTOR_CACHE[receptor] = (runner._pdbqt_has_atoms(receptor),
                                     runner._ensure_pdbqt_has_charges(receptor))
    return _RECEPTOR_CACHE[receptor]


def _vina_supports_threads(vina_path: str) -> bool:
    if vina_path not in _VINA_THREADS_CACHE:
        try:
            result = subprocess.run([vina_path, "--help_advanced"],
                                    capture_output=True, text=True, timeout=5)
            supported = "--threads" in (result.stdout or "") + (result.stderr or "")
        except Exception:
            supported = False
        _VINA_THREADS_CACHE[vina_path] = supported
    return _VINA_THREADS_CACHE[vina_path]


def _detect_vina_type(vina_path: str) -> str:
    """'quickvina' or 'vina', from --help text, else from the binary's filename."""
    if vina_path in _VINA_TYPE_CACHE:
        return _VINA_TYPE_CACHE[vina_path]
    try:
        result = subprocess.run([vina_path, "--help"],
                                capture_output=True, text=True, timeout=5)
        help_text = ((result.stdout or "") + (result.stderr or "")).lower()
        if 'quickvina' in help_text or 'quick vina' in help_text:
            return 'quickvina'
        if 'autodock vina' in help_text:
            return 'vina'
    except Exception:
        pass

    # Only the filename fallback is cached; a help-text hit re-probes every call (kept as-is).
    basename = os.path.basename(vina_path).lower()
    result = 'quickvina' if ('qvina' in basename or 'quickvina' in basename) else 'vina'
    _VINA_TYPE_CACHE[vina_path] = result
    return result


def _build_vina_command(vina_path: str, receptor: str, ligand: str, out: str,
                        grid_config: Dict[str, float], vina_params: Dict,
                        grid_file: str = None, flex_file: str = None) -> list:
    """QuickVina takes the grid via --config and has no --flex; standard Vina takes explicit box args."""
    quick = _detect_vina_type(vina_path) == 'quickvina'

    cmd = [
        vina_path,
        "--receptor", receptor,
        "--ligand", ligand,
        "--out", out,
        "--exhaustiveness", str(vina_params.get('exhaustiveness', 8)),
        "--num_modes", str(vina_params.get('binding_modes', 9)),
        "--energy_range", str(vina_params.get('energy_range', 3.0)),
        "--seed", str(vina_params.get('seed', 42)),
    ]

    if vina_params.get('threads'):
        # Via runner so test monkeypatches are honored.
        if runner._vina_supports_threads(vina_path):
            cmd.extend(["--threads", str(vina_params['threads'])])
        else:
            logger.warning(
                f"[!] Vina binary {vina_path} does not support --threads; "
                "ignoring requested thread limit")

    if quick:
        if grid_file:
            cmd.extend(["--config", grid_file])
    else:
        for key in _GRID_KEYS:
            if key in grid_config:
                cmd.extend([f"--{key}", str(grid_config[key])])
        if flex_file:
            cmd.extend(["--flex", flex_file])
    return cmd


def _log_tool_version(tool_path: str, label: str) -> None:
    try:
        stdout, stderr, _ = runner.run([tool_path, "--version"], capture=True)
        version_text = (stdout or stderr or "").strip().splitlines()
        if version_text:
            logger.info(f"[*] {label} version: {version_text[0]}")
        else:
            logger.info(f"[*] {label} version: (no version output)")
    except Exception as e:
        logger.warning(f"Could not determine {label} version: {e}")


def _tool_label(vina_path: str) -> str:
    base = os.path.basename(vina_path).lower()
    return "QuickVina" if "qvina" in base or "quickvina" in base else "Vina"


def _affinity_ok(score, min_valid_affinity: float) -> bool:
    return not (score >= min_valid_affinity or score < -20)


def _failed(name: str, out: str, vina_log: str, error_msg: str):
    return name, None, {"status": "FAILED", "dock_file": out, "log_file": vina_log,
                        "error": error_msg}


def _preflight_error(receptor: str, lig: str, flex_file: Optional[str]) -> Optional[str]:
    if not os.path.exists(receptor):
        return f"Receptor file missing: {receptor}"
    if not os.path.exists(lig):
        return f"Ligand file missing: {lig}"
    if flex_file and not os.path.exists(flex_file):
        return f"Flexible receptor file missing: {flex_file}"
    if not runner._pdbqt_has_atoms(lig):
        return f"Ligand has no ATOM/HETATM records: {lig}"
    rec_has_atoms, rec_has_charges = _cached_receptor_check(receptor)
    if not rec_has_atoms:
        return f"Receptor has no ATOM/HETATM records: {receptor}"
    if not rec_has_charges:
        return f"Receptor has no charges: {receptor}"
    if not runner._ensure_pdbqt_has_charges(lig):
        return f"Ligand has no charges: {lig}"
    # Guards against a truncated/corrupt PDBQT.
    size = os.path.getsize(lig)
    if size < 150:
        return f"Ligand file too small ({size} bytes): {lig}"
    return None


def dock_ligand(args_tuple: Tuple) -> Tuple[str, Optional[float], Dict]:
    """Dock one ligand with the primary tool, then the fallback; FAILED record if both fail."""
    receptor, lig, grid_file, dock_dir, vina_params, flex_file = args_tuple

    name = _ligand_name(lig)
    out = os.path.join(dock_dir, name + "_out.pdbqt")
    vina_log = os.path.join(dock_dir, name + "_vina.log")

    error_msg = _preflight_error(receptor, lig, flex_file)
    if error_msg:
        logger.error(f"❌ {name}: {error_msg}")
        return _failed(name, out, vina_log, error_msg)

    grid_config = _parse_grid_config(grid_file)

    tools = [(runner.VINA_PRIMARY, f"{_tool_label(runner.VINA_PRIMARY)} (primary)")]
    if runner.VINA_FALLBACK != runner.VINA_PRIMARY:
        tools.append((runner.VINA_FALLBACK, f"{_tool_label(runner.VINA_FALLBACK)} (fallback)"))

    last_error = None
    log_entries = []

    for vina_tool, tool_label in tools:
        try:
            cmd = _build_vina_command(
                vina_tool, receptor, lig, out, grid_config, vina_params,
                grid_file, flex_file)
            for extra_arg in vina_params.get("extra_args", []):
                cmd.extend(shlex.split(extra_arg))

            logger.debug(f"Attempting docking {name} with {tool_label}...")
            stdout, stderr, retcode = runner.run(cmd, capture=True)

            log_entries.append(f"# Attempt: {tool_label}\n")
            log_entries.append(f"# Command: {' '.join(cmd)}\n")

            if not os.path.exists(out):
                raise RuntimeError(f"Docking output file not created: {out}")
            file_size = os.path.getsize(out)
            if file_size == 0:
                raise RuntimeError(f"Docking produced empty output file: {out}")

            try:
                with open(out) as f:
                    content = f.read()
                if not any(line.startswith("MODEL") for line in content.splitlines()):
                    raise RuntimeError("Docking produced no valid poses (no MODEL records)")
            except IOError as e:
                raise RuntimeError(f"Cannot read docking output file: {e}")

            # stdout only: stderr carries warnings that can look like mode rows.
            try:
                score = _extract_score(stdout)
            except ValueError as e:
                raise RuntimeError(f"Score extraction failed: {e}")

            if not isinstance(score, float):
                raise ValueError(f"Invalid score type: {type(score)}")
            min_valid_affinity = float(vina_params.get('min_valid_affinity', -1.0))
            if not _affinity_ok(score, min_valid_affinity):
                raise ValueError(
                    f"Unrealistic binding affinity: {score} kcal/mol "
                    f"(expected -20 to <{min_valid_affinity})"
                )

            logger.debug(f"✓ {tool_label} succeeded for {name}: {score:.2f} kcal/mol")
            log_entries.append(
                f"# Result: SUCCESS (validated) - Affinity: {score:.2f} kcal/mol\n")
            log_entries.append(f"# Output file size: {file_size} bytes\n")
            log_entries.append(stdout + "\n")

            with open(vina_log, 'w', encoding="utf-8") as f:
                f.writelines(log_entries)

            metrics = _calculate_metrics(
                lig, out, stdout + (stderr or ""),
                expected_modes=int(vina_params.get('binding_modes', 0)) or None
            )
            metrics["status"] = "OK" if score < -4.0 else "WEAK"
            metrics["dock_file"] = out
            metrics["log_file"] = vina_log
            metrics["vina_tool"] = tool_label
            return name, score, metrics

        except subprocess.TimeoutExpired as e:
            logger.debug(f"✗ {tool_label} timed out for {name}: {e}")
            last_error = f"{tool_label}: timeout after {runner.COMMAND_TIMEOUT}s"
            log_entries.append(f"# Error: {last_error}\n\n")
        except subprocess.CalledProcessError as e:
            logger.debug(f"✗ {tool_label} failed for {name}: {e}")
            last_error = f"{tool_label}: command failed (exit {e.returncode})"
            log_entries.append(f"# Error: {last_error}\n")
            if e.output:
                log_entries.append("# STDOUT:\n" + e.output + "\n")
            if e.stderr:
                log_entries.append("# STDERR:\n" + e.stderr + "\n")
            log_entries.append("\n")
        except Exception as e:
            logger.debug(f"✗ {tool_label} failed for {name}: {e}")
            last_error = f"{tool_label}: {str(e)}"
            log_entries.append(f"# Error: {last_error}\n")
            log_entries.append(f"# Traceback: {str(e)}\n\n")

    with open(vina_log, 'w', encoding="utf-8") as f:
        f.writelines(log_entries)
        f.write("\n# FINAL ERROR: All docking tools failed\n")
        f.write(f"# Last error: {last_error}\n")

    if last_error:
        logger.error(f"❌ All docking tools failed for {name}. Last error: {last_error}")
        error_msg = f"Docking failed for {name} with all available tools. Last error: {last_error}"
    else:
        logger.error(f"❌ Docking failed for {name}: no tool produced valid affinity")
        error_msg = f"Docking failed for {name}: no tool produced valid binding affinity"
    logger.error(f"See log for details: {vina_log}")
    return _failed(name, out, vina_log, error_msg)


def _default_vina_params() -> Dict:
    return {
        'exhaustiveness': int(os.environ.get('VS_EXHAUSTIVENESS', 8)),
        'binding_modes': int(os.environ.get('VS_BINDING_MODES', 9)),
        'energy_range': float(os.environ.get('VS_ENERGY_RANGE', 3.0)),
        'seed': int(os.environ.get('VS_SEED', 42)),
        'min_valid_affinity': float(os.environ.get('VS_MIN_VALID_AFFINITY', -1.0)),
        'threads': (int(os.environ['VS_THREADS']) if os.environ.get('VS_THREADS') else None),
    }


def dock_all(receptor: str, ligands: List[str], grid_file: str,
             outdir: str, num_processes: int = 1,
             resume: bool = True,
             vina_params: Optional[Dict] = None,
             flex_file: Optional[str] = None) -> Tuple[List[Tuple[str, Optional[float]]], runner.DockingCheckpoint, Dict]:
    dock_dir = os.path.join(outdir, "docked")
    os.makedirs(dock_dir, exist_ok=True)

    names = [_ligand_name(lig) for lig in ligands]
    duplicates = sorted(n for n, c in Counter(names).items() if c > 1)
    if duplicates:
        raise ValueError(
            "Duplicate ligand names detected (would overwrite outputs): "
            + ", ".join(duplicates)
        )

    # Partial caller dicts are merged over the defaults so a missing key never KeyErrors later.
    merged = _default_vina_params()
    merged.update(vina_params or {})
    vina_params = merged

    if not resume:
        for stale in (os.path.join(outdir, ".docking_checkpoint.json"),
                      os.path.join(outdir, ".docking_checkpoint.jsonl")):
            if os.path.exists(stale):
                os.remove(stale)

    checkpoint = runner.DockingCheckpoint(outdir)

    if resume:
        ligands_todo = [lig for lig, n in zip(ligands, names) if not checkpoint.is_completed(n)]
    else:
        ligands_todo = ligands

    logger.info(
        f"[*] Docking {len(ligands_todo)} new ligands ({len(checkpoint.completed)} cached)")
    logger.info(f"[*] Vina parameters: exhaustiveness={vina_params['exhaustiveness']}, "
                f"modes={vina_params['binding_modes']}, "
                f"range={vina_params['energy_range']} kcal/mol, "
                f"seed={vina_params['seed']}, "
                f"min_valid_affinity={vina_params['min_valid_affinity']} kcal/mol")
    if num_processes > 1:
        logger.info("[*] Parallel mode enabled with unique per-ligand outputs")
        logger.info(f"[*] !!! Worker count: {num_processes} !!!")

    if not ligands_todo:
        logger.info("[✔] All ligands already docked!")
        return checkpoint.get_results(), checkpoint, checkpoint.get_metrics()

    args_list = [(receptor, lig, grid_file, dock_dir, vina_params, flex_file)
                 for lig in ligands_todo]
    total = len(args_list)
    start_time = time.time()

    def log_progress(done: int):
        elapsed = max(time.time() - start_time, 1e-6)
        rate_per_min = done / elapsed * 60
        eta_minutes = (total - done) / rate_per_min if rate_per_min else 0
        logger.info(
            f"[*] Progress: {done}/{total} docked "
            f"({rate_per_min:.2f} ligands/min, ETA {eta_minutes:.1f} min)"
        )

    results = []
    metrics_dict = checkpoint.get_metrics() if resume else {}

    # One Vina run takes seconds to minutes, so process start-up cost is noise at any worker count > 1.
    if num_processes > 1:
        with Pool(num_processes) as pool:
            for idx, result in enumerate(pool.imap_unordered(dock_ligand, args_list), 1):
                results.append(result)
                log_progress(idx)
    else:
        for idx, args in enumerate(args_list, 1):
            results.append(dock_ligand(args))
            log_progress(idx)

    failed_results = []
    for name, score, metrics in results:
        metrics_dict[name] = metrics
        if score is None:
            logger.warning(f"  [!] {name}: FAILED (see {metrics.get('log_file', 'log')})")
            failed_results.append((name, score))
            continue  # failures stay out of the checkpoint so they get retried

        min_valid_affinity = float(vina_params.get('min_valid_affinity', -1.0))
        if not isinstance(score, float) or not _affinity_ok(score, min_valid_affinity):
            logger.error(f"  [❌] {name}: Invalid score {score} - not saving")
            failed_results.append((name, None))
            continue

        logger.info(f"  [+] {name}: {score:.2f} kcal/mol")
        checkpoint.save_result(name, score, metrics)

    all_results = checkpoint.get_results()
    all_results.extend(failed_results)
    checkpoint.flush()

    # Only a screen with no valid score at all is fatal: a resumed run may have
    # cached successes while the remaining ligands are permanent outliers.
    if not any(score is not None for _, score in all_results):
        raise RuntimeError(
            "All docking attempts failed; no valid ligand scores were produced. "
            "Inspect output/docked/*_vina.log for root causes."
        )

    return all_results, checkpoint, metrics_dict
