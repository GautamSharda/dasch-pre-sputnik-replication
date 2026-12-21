"""Resolve local inputs; no downloads or remote writes happen during analysis."""

import importlib.util
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CACHE = Path(os.environ.get("PALOMAR_INPUTS", ROOT / "cache" / "palomar-v2")).resolve()
OUTPUT = Path(
    os.environ.get("PALOMAR_OUTPUT", ROOT / "data" / "palomar" / "v2")
).resolve()
DATA, H = CACHE / "vasco" / "data", CACHE / "hill" / "data"
OUTPUT.mkdir(parents=True, exist_ok=True)

spec = importlib.util.spec_from_file_location(
    "setr_archive", ROOT / "scripts/palomar/02_audit_palomar_setR.py"
)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
