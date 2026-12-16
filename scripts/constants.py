"""Paths shared between scripts."""
# Adapted from https://github.com/concept-lab/AbAgInterface

import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
CUR_DIR = os.path.dirname(os.path.realpath(__file__))

EXPOSED_DIR = PROJECT_ROOT / "structures" / "exposed"
RAW_STRUCTURES_DIR = PROJECT_ROOT / "structures" / "raw"
PKAS_DIR = PROJECT_ROOT / "structures" / "pkas"
CIF_PAIRS_PICKLE = PROJECT_ROOT / "data" / "cif_pairs.pickle"
INTERFACE_BURIED_PAIRS = PROJECT_ROOT / "data" / "interface_buried_pairs.pickle"
INTERFACE_BURIED_PAIRS_JSON = PROJECT_ROOT / "data" / "interface_buried_pairs.json"
INTERFACE_EXPOSEDNESS = PROJECT_ROOT / "data" / "interface_exposedness.pickle"
