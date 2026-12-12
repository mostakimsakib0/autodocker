#!/usr/bin/env python3
"""Ligand library preparation: local files and PubChem downloads."""
import json
import logging
import os
from pathlib import Path
from typing import Dict, List, Optional
from urllib.parse import quote

import runner  # tool paths and helpers are read as runner.<name> at call time (tests patch them)

logger = logging.getLogger(__name__)


def _ligand_pdbqt_problem(path: str) -> Optional[str]:
    """Return why a PDBQT cannot be docked as a ligand, or None if it looks usable.

    Vina requires a ligand torsion tree (ROOT ... TORSDOF). A receptor-style
    PDBQT has atoms and charges but no tree; Vina rejects it at parse time,
    so it is caught here with a clear reason instead.
    """
    try:
        with open(path, errors="replace") as fh:
            tags = {line.split()[0] for line in fh if line.strip()}
    except OSError as e:
        return f"Unreadable PDBQT: {e}"
    if not tags & {"ATOM", "HETATM"}:
        return "PDBQT has no ATOM/HETATM records"
    missing = [t for t in ("ROOT", "TORSDOF") if t not in tags]
    if missing:
        return ("Not a ligand PDBQT (missing " + "/".join(missing) +
                "; looks like a receptor-style file)")
    return None


def _sdf_has_3d_coords(sdf_file: str) -> bool:
    """True if the first molecule in an SDF has any non-zero Z coordinate."""
    try:
        with open(sdf_file) as f:
            lines = [next(f) for _ in range(4)]
            n_atoms = int(lines[3][:3])
            for _ in range(n_atoms):
                if abs(float(next(f)[20:30])) > 1e-4:
                    return True
    except (OSError, StopIteration, ValueError, IndexError):
        pass
    return False


class LibraryManager:
    """Manages compound library sourcing and preparation."""

    PUBCHEM_REST = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
    MAX_COMPOUNDS = 20

    # Curated FDA-approved drug names (well-known actives) resolved through
    # PubChem PUG REST name->CID lookup.
    FDA_DRUG_NAMES = [
        "aspirin", "ibuprofen", "acetaminophen", "naproxen", "diclofenac",
        "celecoxib", "atorvastatin", "simvastatin", "rosuvastatin", "lovastatin",
        "metformin", "glibenclamide", "glipizide", "metoprolol", "propranolol",
        "amlodipine", "nifedipine", "verapamil", "diltiazem", "losartan",
        "valsartan", "candesartan", "furosemide", "hydrochlorothiazide", "spironolactone",
        "digoxin", "warfarin", "clopidogrel", "ticlopidine", "prasugrel",
        "omeprazole", "lansoprazole", "pantoprazole", "ranitidine", "cimetidine",
        "fluoxetine", "sertraline", "paroxetine", "citalopram", "escitalopram",
        "diazepam", "alprazolam", "lorazepam", "clonazepam", "zolpidem",
        "sildenafil", "tadalafil", "vardenafil", "finasteride", "dutasteride",
        "tamoxifen", "anastrozole", "letrozole", "methotrexate", "cyclophosphamide",
        "prednisone", "dexamethasone", "hydrocortisone", "levothyroxine", "amoxicillin",
        "ciprofloxacin", "azithromycin", "doxycycline", "fluconazole", "acyclovir",
        "valacyclovir", "allopurinol", "colchicine", "gabapentin", "pregabalin",
        "donepezil", "rivastigmine", "memantine", "levodopa", "carbidopa",
    ]

    FALLBACK_LIBRARY_NAMES = list(FDA_DRUG_NAMES)

    def __init__(self, outdir: str, ligands_input_dir: str,
                 minimize: bool = True, minimize_steps: int = 250):
        self.outdir = outdir
        self.ligands_input_dir = ligands_input_dir
        self.lib_dir = os.path.join(outdir, "ligands")
        self.minimized_dir = os.path.join(outdir, "ligands_minimized")
        self.metadata_file = os.path.join(outdir, "ligand_metadata.json")
        self.metadata = {}
        self.minimize = minimize
        self.minimize_steps = minimize_steps
        os.makedirs(self.lib_dir, exist_ok=True)
        os.makedirs(self.minimized_dir, exist_ok=True)
        # Allow overriding the PubChem REST base for tests/mirrors.
        self.pubchem_rest = os.environ.get('PUBCHEM_REST') or self.PUBCHEM_REST

    def _download_named(self, names: List[str], apply_admet: bool, accept=None) -> List[str]:
        """Prepare up to MAX_COMPOUNDS drugs by name; ``accept(name, cid)`` can veto one."""
        downloaded = []
        for name in names:
            if len(downloaded) >= self.MAX_COMPOUNDS:
                logger.info(
                    f"[*] Reached {self.MAX_COMPOUNDS} compounds, stopping download")
                break
            cids = self._pubchem_cid_for_name(name)
            if not cids:
                if accept is None:
                    logger.debug(f"  No PubChem CID for {name}")
                continue
            cid = str(cids[0])
            if accept is not None and not accept(name, cid):
                continue
            pdbqt_file = self._prepare_pubchem_compound(
                cid, runner._safe_ligand_id(name), apply_admet)
            if pdbqt_file:
                downloaded.append(pdbqt_file)
                logger.info(f"  [+] {name} (CID {cid})")
        return downloaded

    def create_fda_library(self, apply_admet: bool = True) -> List[str]:
        """Download FDA-approved drugs from PubChem (name -> CID -> 3D SDF)."""
        logger.info(
            "[*] FDA library mode - downloading approved drugs from PubChem...")

        downloaded = self._download_named(self.FDA_DRUG_NAMES, apply_admet)
        if not downloaded:
            logger.warning(
                "No FDA compounds could be downloaded; falling back to local SDF")
            return self.prepare_local(apply_admet=apply_admet)

        self._save_metadata()
        logger.info(
            f"[✔] Downloaded and prepared {len(downloaded)} FDA compounds from PubChem")
        return downloaded

    def create_custom_library(self, mw_min: int = 200, mw_max: int = 500,
                              logp_max: float = 5, apply_admet: bool = True) -> List[str]:
        """Download a library filtered on PubChem's computed MolecularWeight and XLogP."""
        logger.info(
            f"[*] Custom library mode (MW: {mw_min}-{mw_max}, LogP: <={logp_max}) - PubChem")

        def in_range(name: str, cid: str) -> bool:
            props = self._pubchem_properties(cid)
            if props is None:
                return False
            try:
                mw = props.get("MolecularWeight")
                logp = props.get("XLogP")
                if mw is None:
                    return False
                if not (mw_min <= float(mw) <= mw_max):
                    logger.info(f"  [-] {name}: MW {mw} outside range; skipping")
                    return False
                if logp is not None and float(logp) > logp_max:
                    logger.info(
                        f"  [-] {name}: XLogP3 {logp} > {logp_max}; skipping")
                    return False
            except (TypeError, ValueError):
                return False
            return True

        downloaded = self._download_named(
            self.FALLBACK_LIBRARY_NAMES, apply_admet, accept=in_range)
        if not downloaded:
            logger.warning(
                "No matching compounds found; falling back to local SDF")
            return self.prepare_local(apply_admet=apply_admet)

        self._save_metadata()
        logger.info(
            f"[✔] Downloaded and prepared {len(downloaded)} custom compounds from PubChem")
        return downloaded

    def _pubchem_get_json(self, url: str):
        return json.loads(runner._http_get_bytes(url).decode("utf-8"))

    def _pubchem_cid_for_name(self, name: str) -> List[str]:
        """Resolve a drug name to PubChem Compound IDs (CIDs)."""
        url = (f"{self.pubchem_rest}/compound/name/"
               f"{quote(name)}/cids/JSON")
        try:
            data = self._pubchem_get_json(url)
            cids = ((data.get("IdentifierList") or {}).get("CID")) or []
            return [str(c) for c in cids]
        except Exception as e:  # includes a reply that is valid JSON but not the expected shape
            logger.debug(f"PubChem name lookup failed for '{name}': {e}")
            return []

    def _pubchem_properties(self, cid: str) -> Optional[Dict]:
        """Fetch computed MolecularWeight and XLogP for a CID."""
        url = (f"{self.pubchem_rest}/compound/cid/{cid}/property/"
               f"MolecularWeight,XLogP/JSON")
        try:
            data = self._pubchem_get_json(url)
        except Exception as e:
            logger.debug(f"PubChem property lookup failed for CID {cid}: {e}")
            return None
        try:
            props = data["PropertyTable"]["Properties"][0]
        except (KeyError, IndexError, TypeError):
            return None
        return props if isinstance(props, dict) else None

    def _pubchem_download_sdf(self, cid: str, outpath: str) -> str:
        """Download the 3D SDF for a CID to ``outpath``."""
        url = (f"{self.pubchem_rest}/compound/cid/{cid}/SDF"
               f"?record_type=3d")
        content = runner._http_get_bytes(url)
        with open(outpath, "wb") as f:
            f.write(content)
        return outpath

    def _prepare_pubchem_compound(self, cid: str, name: str,
                                  apply_admet: bool) -> Optional[str]:
        """Download a PubChem SDF, apply ADMET and convert to PDBQT."""
        ligand_id = f"{name}_{cid}"
        sdf_file = os.path.join(self.lib_dir, f"{ligand_id}.sdf")
        pdbqt_file = os.path.join(self.lib_dir, f"{ligand_id}.pdbqt")

        try:
            self._pubchem_download_sdf(cid, sdf_file)
        except Exception as e:
            logger.debug(f"PubChem SDF download failed for {ligand_id}: {e}")
            return None

        props = None
        if apply_admet:
            props = runner.ADMETFilter.parse_sdf_properties(sdf_file)
            passes, violations = runner.ADMETFilter.check_lipinski(props)
            if not passes:
                logger.info(
                    f"  [-] Skipped {ligand_id} (Lipinski): {', '.join(violations)}")
                try:
                    os.remove(sdf_file)
                except OSError:
                    pass
                return None

        try:
            pdbqt_file = self._prepare_sdf_to_pdbqt(
                sdf_file, pdbqt_file, ligand_id, _props=props)
        except Exception as e:
            logger.debug(f"PDBQT preparation failed for {ligand_id}: {e}")
            return None

        self.metadata.setdefault(ligand_id, {})["source_url"] = (
            f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}")
        return pdbqt_file

    def _save_metadata(self):
        try:
            with open(self.metadata_file, "w", encoding="utf-8") as f:
                json.dump(self.metadata, f, indent=2)
            logger.info(f"[✔] Ligand metadata saved: {self.metadata_file}")
        except IOError as e:
            logger.warning(f"Could not save ligand metadata: {e}")

    def _prepare_sdf_to_pdbqt(self, sdf_file: str, pdbqt_file: str, ligand_id: str,
                              _props: Optional[Dict] = None) -> str:
        """Optionally minimize an SDF with MMFF94, then convert to PDBQT.

        ``_props`` lets a caller that already parsed this SDF's descriptors skip
        a second validate + Open Babel run on the same file.
        """
        source_for_conversion = sdf_file
        minimized_file = os.path.join(self.minimized_dir, f"{ligand_id}.sdf")

        props = _props if _props is not None else runner.ADMETFilter.parse_sdf_properties(sdf_file)
        if props is None:
            props = {}

        if self.minimize:
            # --gen3d rebuilds coordinates with a random conformer search, so
            # use it only when the input has no 3D coordinates. Open Babel's
            # force field is multithreaded (OpenMP) and its summation order
            # varies between runs; one thread makes minimization repeatable.
            cmd = [runner.OBABEL, "-isdf", sdf_file, "-osdf", "-O", minimized_file]
            if not _sdf_has_3d_coords(sdf_file):
                cmd.append("--gen3d")
            cmd += ["--minimize", "--ff", "MMFF94", "--steps", str(self.minimize_steps)]
            try:
                runner.run(cmd, extra_env={"OMP_NUM_THREADS": "1"})
                source_for_conversion = minimized_file
            except Exception as e:
                logger.warning(
                    f"MMFF94 minimization failed for {ligand_id}: {e}. Converting original SDF.")

        try:
            runner.run([runner.OBABEL, "-isdf", source_for_conversion, "-opdbqt", "-O", pdbqt_file])
        except Exception as e:
            logger.error(f"Failed to convert {ligand_id} to PDBQT: {e}")
            # Leave a marker file so the failure is visible on disk.
            with open(pdbqt_file, 'w', encoding="utf-8") as f:
                f.write(f"# Error converting {ligand_id}: {e}\n")
            raise

        if not os.path.exists(pdbqt_file) or os.path.getsize(pdbqt_file) == 0:
            logger.error(
                f"PDBQT conversion failed for {ligand_id} - output file is empty")
            raise ValueError(
                f"PDBQT file is empty after conversion for {ligand_id}")

        if not runner._ensure_pdbqt_has_charges(pdbqt_file):
            logger.debug(
                f"[*] Ligand {ligand_id} PDBQT has no charges - computing Gasteiger...")
            runner._fix_pdbqt_charges(pdbqt_file, source_for_conversion)

        self.metadata[ligand_id] = {
            "source_sdf": os.path.abspath(sdf_file),
            "prepared_sdf": os.path.abspath(source_for_conversion),
            "pdbqt": os.path.abspath(pdbqt_file),
            "mw": props.get("mw", 0),
            "logp": props.get("logp", 0),
            "tpsa": props.get("tpsa", 0),
            "rotors": props.get("rotors", 0),
            "hbd": props.get("hbd", 0),
            "hba": props.get("hba", 0),
            "source_url": "",
            "minimized": self.minimize and source_for_conversion == minimized_file,
            "properties_source": "obabel_descriptors" if props else "default",
        }

        return pdbqt_file

    def prepare_local(self, apply_admet: bool = True) -> List[str]:
        """Convert local SDF/PDBQT/MOL2/PDB files to ready docking inputs."""
        ligands_input = self.ligands_input_dir

        if not os.path.exists(ligands_input):
            raise FileNotFoundError(
                f"Ligands directory not found: {ligands_input}"
            )

        # Dict order is the processing order: sdf, pdbqt, mol2, pdb.
        found_by_kind = {"sdf": [], "pdbqt": [], "mol2": [], "pdb": []}

        def collect(path: str, name: str):
            _, dot, ext = name.lower().rpartition(".")
            if dot and ext in found_by_kind:
                found_by_kind[ext].append(path)

        if os.path.isfile(ligands_input):
            collect(ligands_input, ligands_input)
        else:
            for root, _, files in os.walk(ligands_input):
                for f in files:
                    collect(os.path.join(root, f), f)

        sdf_files, pdbqt_files, mol2_files, pdb_files = found_by_kind.values()
        logger.info(
            f"[DEBUG] Local ligands found - SDF: {len(sdf_files)}, PDBQT: {len(pdbqt_files)}, MOL2: {len(mol2_files)}, PDB: {len(pdb_files)}")
        sample = (sdf_files or pdbqt_files or mol2_files or pdb_files)[:5]
        if sample:
            logger.info(
                f"[DEBUG] Sample files: {', '.join([os.path.basename(s) for s in sample])}")
        # Every format in the folder is prepared, each by its own extension.
        ligands = [(kind, f) for kind, fs in found_by_kind.items() for f in fs]
        if not ligands:
            raise FileNotFoundError(
                "No ligands found (.sdf/.pdbqt/.mol2/.pdb)")
        found = [(kind.upper(), len(fs)) for kind, fs in found_by_kind.items() if fs]
        logger.info("[*] Ligand formats detected: " +
                    ", ".join(f"{n} {k}" for n, k in found))
        if len(found) > 1:
            logger.info("[*] Mixed-format ligand folder: all formats will be prepared")

        admet = runner.ADMETFilter()
        out_files = []
        failed_ligands = []

        logger.info(f"[*] Preparing {len(ligands)} ligands...")

        # Ligands are prepared one at a time: each one's obabel calls are
        # already external processes, and sequential order keeps log lines,
        # metadata and output order deterministic.
        seen_names = {}
        for mode, lig in ligands:
            stem = Path(lig).stem
            if stem in seen_names:
                failed_ligands.append(
                    (lig, f"Duplicate ligand name '{stem}' (already taken by {Path(seen_names[stem]).name})"))
                continue
            seen_names[stem] = lig

            try:
                if mode == "sdf":
                    out = os.path.join(self.lib_dir, f"{stem}.pdbqt")
                    props = None
                    if apply_admet:
                        props = admet.parse_sdf_properties(lig)
                        if props is None:
                            failed_ligands.append(
                                (lig, "Invalid SDF properties"))
                            continue

                        ok, violations = admet.check_lipinski(props)
                        if not ok:
                            failed_ligands.append(
                                (lig, f"ADMET: {violations}"))
                            continue

                    self._prepare_sdf_to_pdbqt(lig, out, stem, _props=props)
                    out_files.append(out)

                    logger.info(f"  [✓] {stem} (SDF) → PDBQT")

                elif mode == "pdbqt":
                    problem = _ligand_pdbqt_problem(lig)
                    if problem:
                        failed_ligands.append((lig, problem))
                        logger.error(f"  [✗] {Path(lig).name}: {problem}")
                        continue
                    out_files.append(lig)
                    logger.info(f"  [✓] {stem} (PDBQT direct)")

                else:  # mol2 / pdb: plain Open Babel conversion
                    out = os.path.join(self.lib_dir, f"{stem}.pdbqt")
                    try:
                        runner.run([runner.OBABEL, f"-i{mode}", lig, "-opdbqt", "-O", out])
                        if not os.path.exists(out) or os.path.getsize(out) == 0:
                            raise RuntimeError(
                                "Conversion produced empty file")
                        if not runner._ensure_pdbqt_has_charges(out):
                            runner._fix_pdbqt_charges(out, lig)
                        out_files.append(out)
                        logger.info(f"  [✓] {stem} ({mode.upper()} -> PDBQT)")
                    except Exception as e:
                        failed_ligands.append((lig, f"Conversion failed: {e}"))
                        logger.error(f"  [✗] {lig}: {e}")

            except Exception as e:
                failed_ligands.append((lig, str(e)))
                logger.error(f"  [✗] {lig}: {e}")

        self._save_metadata()

        logger.info(
            f"[✔] Success: {len(out_files)}/{len(ligands)} ligands ready"
        )

        if failed_ligands:
            logger.warning(f"[!] Skipped {len(failed_ligands)} ligands:")
            for lig, reason in failed_ligands:
                logger.warning(f"   - {Path(lig).name}: {reason}")

        if not out_files:
            raise RuntimeError("No valid ligands prepared")

        return out_files

    # Backward-compatible alias (deprecated): the former private name.
    _prepare_local_sdf = prepare_local
