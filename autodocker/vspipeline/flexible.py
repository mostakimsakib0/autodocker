"""Flexible-receptor support: pick residues, write the Vina flex PDBQT, strip them from the rigid one."""
import logging
import math
import os
import re
from typing import Dict, List, Optional, Tuple

# Kept for the monkeypatch surface other modules and tests rely on.
import runner  # noqa: E402

logger = logging.getLogger(__name__)

FLEX_BACKBONE_NAMES = {"N", "CA", "C", "O", "H"}
_BOND_TOLERANCE = 0.45

_ATOMIC_RADII = {
    "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07,
    "F": 0.57, "CL": 1.02, "BR": 1.20, "I": 1.39,
    "ZN": 1.39, "FE": 1.32, "CA": 1.76, "MG": 1.41, "MN": 1.39,
    "CU": 1.32, "NI": 1.24, "CO": 1.26, "HG": 1.32, "CD": 1.44,
    "NA": 1.66, "K": 2.03,
}

# AutoDock types that collide with element symbols (NA is acceptor N, not sodium).
_TYPE_ELEMENT = {"C": "C", "A": "C", "N": "N", "NA": "N", "OA": "O", "SA": "S",
                 "HD": "H", "H": "H"}


def detect_flexible_residues(pdbqt_file: str, binding_site_coords: Tuple[float, float, float],
                             radius: float = 8.0, max_residues: int = 10) -> List[str]:
    try:
        cx, cy, cz = binding_site_coords
        residues = {}
        with open(pdbqt_file, 'r') as f:
            for line in f:
                if not line.startswith('ATOM'):
                    continue
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                    dist = math.sqrt((x-cx)**2 + (y-cy)**2 + (z-cz)**2)
                    if dist <= radius:
                        # The first atom seen sets the residue's distance, not the nearest one.
                        residues.setdefault(line[21].strip() + line[22:26].strip(), dist)
                except (ValueError, IndexError):
                    pass
        # sorted() is stable, so ties keep file order
        return [k for k, _ in sorted(residues.items(), key=lambda kv: kv[1])[:max_residues]]
    except Exception as e:
        logger.debug(f"Could not detect flexible residues: {e}")
        return []


def _pdbqt_atom_element(atom_type: str) -> str:
    if atom_type in _TYPE_ELEMENT:
        return _TYPE_ELEMENT[atom_type]
    if atom_type in _ATOMIC_RADII:
        return atom_type
    upper = atom_type.upper()
    return upper if upper in _ATOMIC_RADII else "C"


def _parse_residue_key(key: str) -> Optional[Tuple[str, str]]:
    match = re.match(r"^([A-Za-z]+?)(\d+)$", key.strip())
    return (match.group(1).upper(), match.group(2)) if match else None


def _resnum_matches(atom_resnum: str, key_resnum: str) -> bool:
    if atom_resnum.isdigit() and key_resnum.isdigit():
        return int(atom_resnum) == int(key_resnum)
    return atom_resnum == key_resnum


def _collect_residue_atoms(pdbqt_file: str, wanted) -> Dict[Tuple[str, int], object]:
    """One pass over the receptor for every (chain, resnum) in ``wanted``.

    A malformed record does not raise here. A residue whose coordinates fail
    to parse maps to that ValueError, and a record too short for the chain
    column (IndexError) fills every residue that has no earlier error, so the
    caller raises exactly what the old per-residue reads raised for it.
    """
    chains = {c for c, _ in wanted}
    found: Dict[Tuple[str, int], object] = {k: [] for k in wanted}
    with open(pdbqt_file, "r", encoding="utf-8") as f:
        for line in f:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            try:
                chain = line[21].strip().upper()
            except IndexError as e:
                for k, v in found.items():
                    if not isinstance(v, ValueError):
                        found[k] = e
                break
            if chain not in chains:
                continue
            resnum = line[22:26].strip()
            # a key resnum is all digits, so only a digit resnum can match
            if not resnum.isdigit():
                continue
            try:
                num = int(resnum)
            except ValueError as e:  # e.g. '\u00b2' is a digit that int() rejects
                for k, v in found.items():
                    if k[0] == chain and not isinstance(v, Exception):
                        found[k] = e
                continue
            if (chain, num) not in found:
                continue
            atoms = found[(chain, num)]
            if isinstance(atoms, Exception):
                continue
            try:
                serial = int(line[6:11])
            except ValueError:
                continue
            atom_type = line.split()[-1]
            try:
                coords = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError as e:
                found[(chain, num)] = e
                continue
            atoms.append({
                "serial": serial,
                "name": line[12:16].strip(),
                "atom_type": atom_type,
                "element": _pdbqt_atom_element(atom_type),
                "coords": coords,
                "line": line if line.endswith("\n") else line + "\n",
            })
    return found


def _residue_atoms_from_pdbqt(pdbqt_file: str, key: str) -> List[Dict]:
    parsed = _parse_residue_key(key)
    if parsed is None:
        logger.warning(f"[!] Invalid residue key '{key}' (expected e.g. A45)")
        return []
    k = (parsed[0], int(parsed[1]))
    atoms = _collect_residue_atoms(pdbqt_file, [k])[k]
    if isinstance(atoms, Exception):
        raise atoms
    return atoms


def _build_flex_residue_block(atoms: List[Dict]) -> List[str]:
    """One BEGIN_RES..END_RES block in the Vina 1.2 flexible format.

    Backbone atoms are the rigid ROOT; side-chain atoms hang off CA as nested
    BRANCH/ENDBRANCH pairs found by a bond-distance walk from CA.
    """
    ca = {a["name"]: a for a in atoms}.get("CA")
    if ca is None:
        logger.warning("[!] Cannot build flex residue: no CA atom found")
        return []

    root_atoms = [a for a in atoms if a["name"] in FLEX_BACKBONE_NAMES]
    side = [a for a in atoms if a["name"] not in FLEX_BACKBONE_NAMES]
    if not side:
        logger.warning("[!] Residue has no flexible side-chain atoms; skipping")
        return []

    by_serial = {a["serial"]: a for a in atoms}
    # Walk candidates in serial order (stable), the order children are attached in.
    # Residues have well under 30 atoms, so a per-node scan is enough.
    candidates = sorted(side + [ca], key=lambda a: a["serial"])
    packed = [(a["serial"], *a["coords"], _ATOMIC_RADII.get(a["element"], 0.76))
              for a in candidates]

    tree = {}  # serial -> child serials
    seen = {ca["serial"]}

    def grow(node_serial: int):
        node = by_serial[node_serial]
        nx, ny, nz = node["coords"]
        nr = _ATOMIC_RADII.get(node["element"], 0.76)
        for serial, x, y, z, r in packed:
            # re-checked per iteration: earlier siblings' subtrees claim atoms first
            if serial in seen:
                continue
            dx, dy, dz = nx - x, ny - y, nz - z
            if math.sqrt(dx * dx + dy * dy + dz * dz) < nr + r + _BOND_TOLERANCE:
                seen.add(serial)
                tree.setdefault(node_serial, []).append(serial)
                grow(serial)

    grow(ca["serial"])
    if not tree.get(ca["serial"]):
        logger.warning("[!] No side-chain atoms bonded to CA; skipping residue")
        return []

    lines = ["BEGIN_RES\n", "ROOT\n"]
    lines += [a["line"] for a in sorted(root_atoms, key=lambda a: a["serial"])]
    lines.append("ENDROOT\n")

    def emit(node_serial: int):
        for child in tree.get(node_serial, []):
            lines.append(f"BRANCH {node_serial} {child}\n")
            lines.append(by_serial[child]["line"])
            emit(child)
            lines.append(f"ENDBRANCH {node_serial} {child}\n")

    emit(ca["serial"])
    lines.append("END_RES\n")
    return lines


def build_flexible_residue_pdbqt(receptor_pdbqt: str, residues: List[str],
                                 outdir: str) -> Optional[str]:
    if not residues:
        return None

    flex_file = os.path.join(outdir, "flex.pdbqt")
    written = 0
    found = None
    with open(flex_file, "w", encoding="utf-8") as dst:
        dst.write("REMARK flexible residues: " + ", ".join(residues) + "\n")
        for key in residues:
            parsed = _parse_residue_key(key)
            atoms = []
            if parsed is None:
                logger.warning(f"[!] Invalid residue key '{key}' (expected e.g. A45)")
            else:
                if found is None:
                    # One receptor pass for all keys, deferred to the first valid
                    # key so an all-invalid list never opens the receptor.
                    found = _collect_residue_atoms(receptor_pdbqt, {
                        (c, int(n)) for c, n in filter(None, map(_parse_residue_key, residues))})
                atoms = found[(parsed[0], int(parsed[1]))]
                if isinstance(atoms, Exception):
                    raise atoms
            if not atoms:
                logger.warning(
                    f"[!] Residue '{key}' not found in receptor; skipping")
                continue
            block = _build_flex_residue_block(atoms)
            if not block:
                logger.warning(f"[!] Could not build flex block for '{key}'")
                continue
            dst.writelines(block)
            written += 1

    if written == 0:
        logger.warning("[!] No flexible residues could be built; flex docking disabled")
        return None

    logger.info(
        f"[✔] Flexible receptor PDBQT written: {flex_file} "
        f"({written} residue(s))")
    return flex_file


def _remove_residues_from_pdbqt(receptor_pdbqt: str, residues: List[str],
                                outpath: str) -> str:
    """Rigid receptor without the flexible residues; Vina double-counts them otherwise."""
    wanted = {(c, int(n)) for c, n in filter(None, map(_parse_residue_key, residues))}
    chains = {c for c, _ in wanted}
    removed = 0
    kept = []
    with open(receptor_pdbqt, "r", encoding="utf-8") as src:
        for line in src:
            if line.startswith(("ATOM", "HETATM")):
                chain = line[21].strip().upper()
                resnum = line[22:26].strip()
                # a key resnum is all digits, so only a digit resnum can match
                if chain in chains and resnum.isdigit() and (chain, int(resnum)) in wanted:
                    removed += 1
                    continue
            kept.append(line)

    with open(outpath, "w", encoding="utf-8") as dst:
        dst.writelines(kept)

    if removed:
        logger.info(
            f"[*] Rigid receptor: removed {removed} flexible-residue atoms "
            f"({outpath})")
    return outpath
