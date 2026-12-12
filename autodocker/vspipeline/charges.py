"""PDBQT partial-charge checks, repair and receptor sanitising."""
import logging
import os
from typing import Optional

# Tool globals are read through runner at call time so tests can monkeypatch them.
import runner  # noqa: E402

logger = logging.getLogger(__name__)

_ATOM_PREFIXES = ("ATOM", "HETATM")
_LIGAND_TAGS = ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")
_RECEPTOR_PREFIXES = ("ATOM", "HETATM", "TER", "END", "REMARK")

# Heuristic charges for the legacy fallback, keyed by the PDBQT atom type.
_SIMPLE_CHARGES = {'N': -0.3, 'O': -0.5, 'S': -0.3, 'P': 1.1, 'HD': 0.12,
                   'OA': -0.7, 'NA': -0.7, 'SA': -0.7}


def _extract_pdbqt_charge(line: str) -> Optional[float]:
    # Charge column placement varies by OpenBabel/Vina build, so take the
    # last numeric token among the final three (the atom type is not numeric).
    for token in reversed(line.split()[-3:]):
        try:
            return float(token)
        except ValueError:
            continue
    return None


def _ensure_pdbqt_has_charges(pdbqt_file: str) -> bool:
    # All-zero charges count as missing: a receptor with them passes validation
    # yet docks to garbage.
    try:
        with open(pdbqt_file, 'r') as f:
            for line in f:
                if line.startswith(_ATOM_PREFIXES):
                    charge = _extract_pdbqt_charge(line)
                    if charge is not None and charge != 0.0:
                        return True
        return False
    except Exception as e:
        logger.warning(f"Charge check failed: {e}")
        return False


def _pdbqt_has_atoms(pdbqt_file: str) -> bool:
    try:
        with open(pdbqt_file, 'r') as f:
            return any(line.startswith(_ATOM_PREFIXES) for line in f)
    except Exception as e:
        logger.warning(f"Could not inspect atom records in {pdbqt_file}: {e}")
        return False


def _sanitize_receptor_pdbqt(pdbqt_file: str) -> None:
    removed = 0
    kept = []
    try:
        with open(pdbqt_file, "r", encoding="utf-8") as f:
            for line in f:
                if line.lstrip().startswith(_LIGAND_TAGS):
                    removed += 1
                elif line.startswith(_RECEPTOR_PREFIXES):
                    kept.append(line)
                elif line.strip():
                    # Keep unrecognised lines as REMARK to preserve traceability.
                    kept.append("REMARK " + line)

        with open(pdbqt_file, "w", encoding="utf-8") as f:
            f.writelines(kept)

        if removed:
            logger.info(
                f"[*] Sanitized receptor PDBQT: removed {removed} ligand-only tags")
    except Exception as e:
        raise RuntimeError(
            f"Failed to sanitize receptor PDBQT {pdbqt_file}: {e}")


def _fix_pdbqt_charges(pdbqt_file: str, source_file: str) -> None:
    logger.warning(f"[!] Fixing charges for: {pdbqt_file}")

    # OpenBabel only: no guessing fallback.
    try:
        runner.run([
            runner.OBABEL,
            "-isdf" if source_file.endswith(".sdf") else "-ipdb",
            source_file,
            "-opdbqt",
            "-O",
            pdbqt_file,
            "--partialcharge",
            "gasteiger"
        ], capture=False)

        if _ensure_pdbqt_has_charges(pdbqt_file):
            logger.info("[✔] Charges assigned via OpenBabel Gasteiger")
            return

    except Exception as e:
        logger.error(f"Charge assignment failed: {e}")

    raise RuntimeError(
        f"CRITICAL: Cannot assign valid charges for {pdbqt_file}. "
        "Install OpenBabel with Gasteiger support."
    )


def _assign_simple_charges(pdbqt_file: str) -> None:
    """Deprecated legacy helper (kept for backward compatibility; not used)."""
    lines = []
    modified = False

    try:
        with open(pdbqt_file, 'r', encoding="utf-8") as f:
            for line in f:
                # Fixed columns: charge is line[70:76], atom type line[77:79].
                if line.startswith(_ATOM_PREFIXES) and len(line) > 76:
                    try:
                        charge_str = line[70:76].strip()
                        charge = float(charge_str) if charge_str else 0.0
                    except ValueError:
                        charge = None
                    if charge == 0.0:
                        # a 78-char line has no full type field, so it reads as untyped
                        atom_type = line[77:79].strip() if len(line) > 78 else ''
                        new_charge = _SIMPLE_CHARGES.get(atom_type, 0.0)
                        if new_charge != 0.0:
                            # The 7-wide field also overwrites column 76, the separator.
                            line = line[:70] + f"{new_charge:+7.3f}" + line[77:]
                            modified = True
                lines.append(line)

        if modified:
            with open(pdbqt_file, 'w', encoding="utf-8") as f:
                f.writelines(lines)
            logger.debug(
                f"Heuristic charges assigned to {os.path.basename(pdbqt_file)}")
    except Exception as e:
        logger.debug(f"Could not assign charges heuristically: {e}")
