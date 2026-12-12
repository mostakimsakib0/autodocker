#!/usr/bin/env python3
"""SDF validation and Lipinski/ADMET filtering."""
import logging
import os
import subprocess
from typing import Dict, List, Optional, Tuple

import runner  # tool paths are read as runner.<name> at call time (tests patch them)

logger = logging.getLogger(__name__)

# Property -> SDF text markers for the no-Open-Babel fallback parser.
_FALLBACK_MARKERS = (
    ("mw", ("MW", "MolWt")),
    ("logp", ("LogP", "LOGP")),
    ("hbd", ("HBD",)),
    ("hba", ("HBA", "HBCount")),
)


def _is_valid_sdf(sdf_file: str) -> Tuple[bool, str]:
    if not os.path.exists(sdf_file):
        return False, f"File not found: {sdf_file}"

    file_size = os.path.getsize(sdf_file)
    if file_size < 100:
        return False, f"File is too small ({file_size} bytes) - likely incomplete or error message"

    try:
        with open(sdf_file, 'r', errors='ignore') as f:
            content = f.read()

        if any(m in content for m in ('404', 'NotFound', 'Status:', 'Message:')):
            if len(content) < 500:  # short + marker = an HTTP error body, not a molecule
                return False, "SDF file contains error message (likely failed download from PubChem)"

        if 'M  END' not in content:
            return False, "Invalid SDF format - missing M  END marker"

        # Only lines 3..100 are inspected; maxsplit avoids splitting a multi-MB file.
        for line in content.split('\n', 100)[2:100]:
            if len(line) >= 30:
                try:
                    float(line[0:10])
                    float(line[10:20])
                    float(line[20:30])
                    return True, ""
                except ValueError:
                    pass
        return False, "Invalid SDF format - no coordinates or atom data found"
    except Exception as e:
        return False, f"Error reading SDF: {str(e)}"


class ADMETFilter:
    """ADMET filtering based on Lipinski's rule of five."""

    @staticmethod
    def parse_sdf_properties(sdf_file: str) -> Optional[Dict]:
        """Descriptors for an SDF, or None if it is invalid or incomplete."""
        name = os.path.basename(sdf_file)
        is_valid, error_msg = _is_valid_sdf(sdf_file)
        if not is_valid:
            logger.warning(f"Invalid SDF file {name}: {error_msg}")
            return None

        props = {'mw': None, 'logp': None, 'hbd': None, 'hba': None,
                 'tpsa': None, 'rotors': None, 'name': name}

        obabel_props = _obabel_descriptors(sdf_file)
        if obabel_props:
            props.update(obabel_props)
        else:
            try:
                with open(sdf_file) as f:
                    lines = f.readlines()
                if lines:
                    props['name'] = lines[0].strip() or props['name']
                for line in lines:
                    for key, markers in _FALLBACK_MARKERS:
                        if not any(m in line for m in markers):
                            continue
                        # First HBA wins; 0.0 is a real value, not "unset".
                        if key == 'hba' and props['hba'] is not None:
                            continue
                        try:
                            props[key] = float(line.split()[-1])
                        except ValueError:
                            pass
            except Exception as e:
                logger.warning(f"Could not parse SDF properties from {name}: {e}")

        if any(props[k] is None for k in ('mw', 'logp', 'hba', 'hbd')):
            logger.warning(
                f"Incomplete properties for {name} - could not calculate all descriptors")
            return None

        return props

    @staticmethod
    def check_lipinski(props: Optional[Dict]) -> Tuple[bool, List[str]]:
        if props is None:
            return False, ["Invalid SDF file - no properties available"]

        mw, logp, hbd, hba = (props.get(k) for k in ('mw', 'logp', 'hbd', 'hba'))
        if mw is None or logp is None or hba is None or hbd is None:
            return False, ["Missing molecular properties"]

        violations = []
        if mw > 500:
            violations.append(f"MW={mw:.1f} (>500)")
        if logp > 5:
            violations.append(f"LogP={logp:.2f} (>5)")
        if hbd > 5:
            violations.append(f"HBD={hbd:.0f} (>5)")
        if hba > 10:
            violations.append(f"HBA={hba:.0f} (>10)")
        return not violations, violations


def _obabel_descriptors(sdf_file: str) -> Optional[Dict]:
    name = os.path.basename(sdf_file)
    try:
        result = subprocess.run(
            [runner.OBABEL, sdf_file, "-osmi", "--append",
                "MW logP TPSA rotors HBD HBA2"],
            capture_output=True,
            text=True,
            timeout=runner.COMMAND_TIMEOUT,
        )

        if result.returncode != 0:
            logger.debug(f"Open Babel failed for {name}: {result.stderr}")
            return None

        tokens = result.stdout.split()
        if not tokens:
            logger.debug(f"Open Babel returned empty output for {name}")
            return None
        if len(tokens) < 7:
            logger.debug(
                f"Open Babel output incomplete for {name}: expected >=7 tokens, got {len(tokens)}")
            return None

        try:
            mw, logp, tpsa, rotors, hbd, hba = [float(t) for t in tokens[-6:]]
        except ValueError as e:
            logger.debug(f"Could not parse Open Babel descriptors for {name}: {e}")
            return None
        return {"mw": mw, "logp": logp, "tpsa": tpsa,
                "rotors": rotors, "hbd": hbd, "hba": hba}

    except subprocess.TimeoutExpired:
        logger.debug(f"Open Babel timed out for {name}")
        return None
    except Exception as e:
        logger.debug(f"Open Babel descriptor calculation failed for {name}: {e}")
        return None
