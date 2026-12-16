"""IR mit echten Spektren aus dem NIST WebBook (Gasphase, Owner: NIST Standard Reference Data Program),
siehe tests/data/ir/QUELLE.md."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import pytest  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from peakwerk import crosscheck  # noqa: E402
from peakwerk.ir import irlib, library  # noqa: E402
from peakwerk.ir import structure as irs  # noqa: E402
from peakwerk.ir.view import IrView  # noqa: E402

IR = Path(__file__).parent / "data" / "ir"
CASES = {"essigsaeure": "CC(=O)O", "ethanol": "CCO", "aceton": "CC(C)=O", "toluol": "Cc1ccccc1",
         "benzonitril": "N#Cc1ccccc1"}
# Hauptbande (cm⁻¹) je Verbindung im Gasphasenspektrum
MAIN = {"essigsaeure": 1802, "ethanol": 1062, "aceton": 1738, "toluol": 726, "benzonitril": 2230}


def test_single_reference_has_no_margin():
    path = str(IR / "aceton.jdx")
    xs, ys, meta = irlib.load(path)
    entry = dict(name="Aceton", state=meta["STATE"], formula="C3H6O", y=irlib.to_grid(xs, ys),
                 peaks=[p["cm-1"] for p in irlib.peaks(xs, ys)])
    result = irlib.search(path, lib={"67-64-1": entry})
    assert result["margin"] is None and "eindeutig" not in result["verdict"]


@pytest.fixture(scope="module")
def results():
    return {n: irlib.analyze(str(IR / f"{n}.jdx"), 0.05, None) for n in CASES}


@pytest.mark.parametrize("name", CASES)
def test_structure_matches_real_spectrum(results, name):
    # Schwelle 0,7: das Gruppenmodell (Transmission + ATR) meldet im Gasspektrum von Aceton Amid mit p = 0,64
    rows = irs.compare(CASES[name], results[name]["groups"], 0.7)
    assert rows and all(r["status"] == "erwartet + gefunden" for r in rows), rows
    assert not [f for f in crosscheck.check(None, None, results[name]["groups"], CASES[name])
                if f.status == crosscheck.BAD]


@pytest.mark.parametrize("name, wrong", [("essigsaeure", "CCO"), ("ethanol", "CC(C)=O"), ("aceton", "CCO"),
                                         ("toluol", "CCO"), ("benzonitril", "CC(C)=O")])
def test_wrong_structure_is_flagged(results, name, wrong):
    rows = irs.compare(wrong, results[name]["groups"])
    assert any(r["status"] != "erwartet + gefunden" for r in rows)


def test_main_bands(results):
    for n, c in MAIN.items():
        closest = min((p["cm-1"] for p in results[n]["peaks"]), key=lambda x: abs(x - c))
        print(f"{n} {closest:.2f} cm⁻¹ (Δ {closest - c:+.2f})")
        assert abs(closest - c) <= 15, n


def test_own_library_finds_real_spectra(tmp_path):
    lib = tmp_path / "ir.json"
    for n in CASES:
        xs, ys, _ = irlib.load(str(IR / f"{n}.jdx"))
        library.add_spectrum(lib, n, xs, ys, CASES[n])
    for n in CASES:
        xs, ys, _ = irlib.load(str(IR / f"{n}.jdx"))
        assert library.search(lib, xs, ys)[0]["name"] == n


def test_view_with_real_spectrum():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = IrView()
    v.open_path(IR / "aceton.jdx")
    v.smiles.setText("CC(C)=O")
    v.analyse()
    assert "1738" in v.exp_line() and v.peaks.rowCount() >= 3
