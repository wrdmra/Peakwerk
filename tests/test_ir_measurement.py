"""1.11.0 Schritt 3: Messart/Phase, Trennung der Referenzen, konkurrierende Deutungen breiter X–H-Banden."""
import os
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from peakwerk.ir import irlib, library, measurement  # noqa: E402

DATA = Path(__file__).parent / "data" / "ir"
XS = [400.0 + 2 * i for i in range(1800)]


def _spec(bands):
    x = np.array(XS)
    return list(sum(h * np.exp(-((x - c) / w) ** 2) for c, w, h in bands))


ACID = _spec([(3000, 300, 0.6), (1710, 12, 1.0), (1290, 15, 0.5)])  # kondensiert: breites O–H-Dimer


def test_mode_from_header(tmp_path):
    assert measurement.mode(DATA / "ethanol.jdx") == "Gas"
    f = tmp_path / "x.jdx"
    f.write_text("##TITLE=Probe 7\n##SAMPLING PROCEDURE=ATR, diamond\n##XYDATA=(X++(Y..Y))\n")
    assert measurement.mode(f) == "ATR"
    f.write_text("##TITLE=Probe 7\n##STATE=solid (KBr pellet)\n")
    assert measurement.mode(f) == "KBr" and measurement.mode(f, atr=True) == "ATR"
    assert measurement.mode(tmp_path / "x.csv") == "" and measurement.mode(None) == ""
    assert measurement.comparable("ATR", "KBr") and measurement.comparable("ATR", "Gas") is False
    assert measurement.comparable("", "Gas") is None


def test_library_separates_phases(tmp_path):
    lib = tmp_path / "lib.json"
    library.add_spectrum(lib, "Säure Gas", XS, ACID, mode="Gas")
    library.add_spectrum(lib, "Säure ATR", XS, _spec([(3000, 300, 0.5), (1710, 12, 1.0)]), mode="ATR")
    library.add_spectrum(lib, "alt", XS, ACID)  # Eintrag ohne Messart
    hits = library.search(lib, XS, ACID, mode="KBr")
    assert [h["name"] for h in hits] == ["Säure ATR", "alt", "Säure Gas"]  # obwohl „Säure Gas“ identisch ist
    assert [h["comparable"] for h in hits] == [True, None, False]


def test_broad_band_lists_competing_readings(tmp_path):
    f = tmp_path / "saeure.csv"
    f.write_text("cm-1,A\n" + "\n".join(f"{a},{b}" for a, b in zip(XS, ACID)))
    readings = {x["reading"]: x for x in measurement.xh_readings(irlib.analyze(str(f))["peaks"], "ATR")}
    acid = readings["Carbonsäure (O–H, Dimer)"]
    assert "C=O bei 1680–1725 cm⁻¹" in acid["support"] and not acid["against"]
    assert len(readings) >= 2  # mehrere Deutungen bleiben stehen, keine wird ausgewählt
    gas = irlib.analyze(str(DATA / "ethanol.jdx"))["peaks"]  # O–H in der Gasphase schmal
    assert measurement.xh_readings(gas, "Gas") == []
    assert "nicht direkt vergleichbar" in measurement.phase_note("ATR", "Gas")
    assert measurement.phase_note("ATR", "KBr") == ""

    from peakwerk.ir.view import IrView
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = IrView()
    v.open_path(f)
    v.analyse()
    assert "möglich: Carbonsäure (O–H, Dimer)" in v.notes.text()


def test_messart_nur_ganze_woerter(tmp_path):
    from peakwerk.ir import measurement
    f = tmp_path / "s.jdx"
    f.write_text("##TITLE=Natriumsulfat\n##JCAMP-DX=4.24\n", encoding="utf-8")
    assert measurement.mode(f) == ""
    f.write_text("##TITLE=Probe\n##SAMPLING PROCEDURE=ATR-FTIR\n", encoding="utf-8")
    assert measurement.mode(f) == "ATR"
