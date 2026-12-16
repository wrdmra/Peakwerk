"""Eigenes Gruppenmodell (peakwerk/ir/data) und Rückfall auf das Modell aus vendor."""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

import peakwerk.ir as ir

DATA = Path(__file__).parent / "data" / "ir"
BEKANNT = {"aceton": "Keton", "essigsaeure": "Carbonsäure", "ethanol": "Alkohol (O-H)", "benzonitril": "Nitril",
           "toluol": "Benzolring"}


def test_modell_ist_klein_und_ohne_trainings_ids():
    m = json.loads(ir.FG_MODEL.read_text(encoding="utf-8"))
    assert ir.FG_MODEL.stat().st_size < 2_000_000
    assert "training_ids" not in m and len(m["groups"]) == 34
    assert Path(ir.irlib.FG_MODEL) == ir.FG_MODEL


@pytest.mark.parametrize("name,gruppe", BEKANNT.items())
def test_bekannte_stoffe(name, gruppe):
    p = {g["group"]: g["p"] for g in ir.analyze(str(DATA / f"{name}.jdx"))["groups"]}
    assert p[gruppe] >= 0.5


def test_atr_gruppen_aus_rohspektrum():
    d = str(DATA / "aceton.jdx")
    assert ir.analyze(d, atr=True)["groups"] == ir.analyze(d, atr=False)["groups"]


def test_rueckfall_auf_vendor_modell():
    """Mit IR_FG_MODEL (oder ohne die Datei) bleibt das Modell aus vendor gültig; eigener Prozess, weil beim Import gesetzt."""
    vendor = Path(ir.__file__).parent / "vendor" / "data" / "fg_model.json"
    code = ("import peakwerk.ir as ir; print(ir.EIGENES_MODELL, ir.irlib.FG_MODEL);"
            f"print(ir.analyze(r'{DATA / 'aceton.jdx'}')['groups'][0]['group'])")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True,
                         env={**os.environ, "IR_FG_MODEL": str(vendor), "PYTHONUTF8": "1"}).stdout.split("\n")
    assert out[0] == f"False {vendor}" and out[1]
