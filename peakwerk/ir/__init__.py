"""IR-Modul. Die Auswertung stammt unverändert aus wrdmra/ir (vendor/scripts/ir.py)."""

import importlib.util
from pathlib import Path

_spec = importlib.util.spec_from_file_location("ir_vendor", Path(__file__).parent / "vendor" / "scripts" / "ir.py")
irlib = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(irlib)
