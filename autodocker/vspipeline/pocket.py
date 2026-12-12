#!/usr/bin/env python3
"""HETATM detection (waters, metals, cofactors) and re-attaching kept HETATM
records to the receptor PDBQT."""
import logging
import math
import re
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)

WATER_RESNAMES = {"HOH", "WAT", "TIP3", "TIP",
                  "TIP3P", "TIP4", "H2O", "DOD", "SOL"}

METAL_ELEMENTS = {
    "ZN": "Zinc", "CU": "Copper", "FE": "Iron", "MG": "Magnesium",
    "CA": "Calcium", "MN": "Manganese", "NI": "Nickel",
    "CO": "Cobalt", "LI": "Lithium", "K": "Potassium", "NA": "Sodium",
    "AL": "Aluminum", "CD": "Cadmium", "HG": "Mercury",
}

COFACTOR_RESNAMES = {
    "NAD", "NADH", "NADP", "NADPH", "ATP", "ADP", "GTP", "GDP",
    "FAD", "FADH", "FMN", "HEM", "HEME", "SAM", "SAH", "PLP",
    "UDP", "UMP", "UTP", "CMP", "ACP", "COA", "THF", "H4B",
}

VINA_METAL_TYPE_MAP = {
    "ZN": "Zn", "FE": "Fe", "CA": "Ca", "MG": "Mg", "MN": "Mn",
    "CU": "Cu", "NI": "Ni", "CO": "Co", "HG": "Hg", "CD": "Cd",
    "NA": "Na", "K": "K",
}

# Water oxygens are OA to match OpenBabel; other elements get conservative types.
_ATOM_TYPES = {"O": "OA", "N": "NA", "S": "SA", "H": "HD", "C": "C"}


def _parse_hetatm(line: str) -> Optional[Dict]:
    """Parse a HETATM line, or None if malformed. Many PDBs leave the element
    column blank, so the element falls back to the letters of the atom name."""
    if not line.startswith("HETATM"):
        return None
    try:
        coords = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    except (ValueError, IndexError):
        return None

    atom_name = line[12:16].strip()
    element = line[76:78].strip().upper()
    if not element:
        element = re.sub(r"[^A-Za-z]", "", atom_name).upper()

    return {
        "index": line[6:11].strip(),
        "atom": atom_name,
        "resname": line[17:20].strip().upper(),
        "chain": line[21].strip() or "A",
        "resnum": line[22:26].strip(),
        "element": element,
        "coords": coords,
        "line": line,
    }


def _iter_hetatm_residues(pdb_file: str, predicate) -> List[Dict]:
    """First HETATM record of each (chain, resnum, resname) matching ``predicate``.

    Runs on the original PDB: the cleaned copy has no HETATM records."""
    residues = []
    seen = set()
    try:
        with open(pdb_file, "r") as f:
            for line in f:
                parsed = _parse_hetatm(line)
                if parsed is None or not predicate(parsed):
                    continue
                key = (parsed["chain"], parsed["resnum"], parsed["resname"])
                if key not in seen:
                    seen.add(key)
                    residues.append(parsed)
    except Exception as e:
        logger.debug(f"Could not detect hetero residues in {pdb_file}: {e}")
    return residues


def detect_water_molecules(pdb_file: str, binding_site_coords: Tuple[float, float, float],
                           distance_threshold: float = 4.0) -> List[Dict]:
    cx, cy, cz = binding_site_coords
    return [
        res for res in _iter_hetatm_residues(
            pdb_file, lambda r: r["resname"] in WATER_RESNAMES)
        if math.sqrt((res["coords"][0] - cx) ** 2 + (res["coords"][1] - cy) ** 2
                     + (res["coords"][2] - cz) ** 2) <= distance_threshold
    ]


def detect_metal_ions(pdb_file: str) -> List[Dict]:
    return [
        {"element": r["element"], "name": METAL_ELEMENTS[r["element"]],
         "chain": r["chain"], "resnum": r["resnum"], "resname": r["resname"],
         "coords": r["coords"]}
        for r in _iter_hetatm_residues(
            pdb_file, lambda r: r["element"] in METAL_ELEMENTS)
    ]


def detect_cofactors(pdb_file: str) -> List[Dict]:
    return [
        {"name": r["resname"], "chain": r["chain"], "resnum": r["resnum"],
         "coords": r["coords"]}
        for r in _iter_hetatm_residues(
            pdb_file, lambda r: r["resname"] in COFACTOR_RESNAMES)
    ]


def _max_pdbqt_serial(pdbqt_file: str) -> int:
    """Largest atom serial in a PDBQT file (0 if none or unreadable)."""
    max_serial = 0
    try:
        with open(pdbqt_file, "r") as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")):
                    try:
                        max_serial = max(max_serial, int(line[6:11]))
                    except ValueError:
                        pass
    except IOError:
        pass
    return max_serial


def _hetatm_to_pdbqt_line(parsed: Dict, serial: int) -> Optional[str]:
    """Receptor PDBQT line for a HETATM record, None for unsupported elements."""
    element = parsed["element"]
    atom_type = _ATOM_TYPES.get(element) or VINA_METAL_TYPE_MAP.get(element)
    if atom_type is None:
        return None

    x, y, z = parsed["coords"]
    name = parsed["atom"] or element
    # Columns follow the AutoDock PDBQT layout Vina parses: coords at 31-54,
    # charge at 69-76, atom type at 78-79.
    return (
        f"HETATM{serial:5d} {name:<4s} {parsed['resname']:3s} {parsed['chain']} "
        f"{parsed['resnum']:>3s}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{20.00:6.2f}    {0.000:+.3f} {atom_type}\n"
    )


def _append_hetatm_to_receptor(pdbqt_file: str, pdb_file: str,
                               keep_residues, selected_chains,
                               offset: Tuple[float, float, float] = (0.0, 0.0, 0.0)) -> int:
    """Append the kept HETATM residues of the original PDB to the receptor PDBQT.

    ``offset`` is subtracted from each coordinate to land in the receptor's
    frame (centered by ``obabel -c``). Appending keeps the protein charges
    OpenBabel already assigned. Returns the number of atoms appended."""
    keep = set(keep_residues)
    serial = _max_pdbqt_serial(pdbqt_file) + 1
    appended = 0

    with open(pdb_file, "r") as src, open(pdbqt_file, "a", encoding="utf-8") as dst:
        for line in src:
            parsed = _parse_hetatm(line)
            if (parsed is None or parsed["chain"] not in selected_chains
                    or (parsed["chain"], parsed["resnum"], parsed["resname"]) not in keep):
                continue
            x, y, z = parsed["coords"]
            parsed["coords"] = (x - offset[0], y - offset[1], z - offset[2])
            record = _hetatm_to_pdbqt_line(parsed, serial)
            if record is None:
                logger.warning(
                    f"[!] Skipping unsupported hetero atom {parsed['atom']} "
                    f"({parsed['element']}) in {parsed['resname']} {parsed['resnum']}")
                continue
            dst.write(record)
            serial += 1
            appended += 1

    return appended
