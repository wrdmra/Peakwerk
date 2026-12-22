"""Ligandenaustausch (IR) mit künstlichen Spektren nach publizierten Bandenlagen und IR-Beschriftung ohne Überdeckung.

Dihydroliponsäure (DHLA) frei: S–H um 2560, C=O 1707, C–H 2932/2859 cm⁻¹; an CdSe/CdS-Partikeln: kein S–H,
Carboxylat 1547/1408 cm⁻¹ (FTIR-Studie zur Ligandendenticity, PMC13659299). Natriumacetat (ionisches Salz):
ν(as) 1578, ν(s) 1414 cm⁻¹, Δν = 164 cm⁻¹ (Deacon und Phillips, Coord. Chem. Rev. 1980, 33, 227)."""

import numpy as np
import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk.ir import ligand

X = np.arange(400.0, 4000.0, 1.0)
FREE = [(2932, .5, 12), (2859, .4, 12), (2560, .08, 14), (1707, 1.0, 14), (1410, .3, 12)]
BOUND = [(2932, .5, 12), (2859, .4, 12), (1547, 1.0, 16), (1408, .7, 14)]


def spectrum(bands, seed=0, sigma=0.001, x=X):
    y = sum((h * np.exp(-0.5 * ((x - c) / w) ** 2) for c, h, w in bands), np.zeros_like(x))
    return x, y + np.random.default_rng(seed).normal(0, sigma, x.size) + 0.01


def by_feature(found):
    return {f.feature: f for f in found}


def test_publizierte_banden_thiol_und_carboxylat():
    found = by_feature(ligand.compare(spectrum(FREE), spectrum(BOUND, 1), salt_dv=164))
    sh = found["S–H-Streckschwingung"]
    assert sh.certainty == ligand.HINT and "nicht mehr nachweisbar" in sh.statement.lower()
    assert abs(int(sh.band) - 2560) <= 3
    assert "Carboxylat vor" in found["Carboxylgruppe"].statement
    dv = found["Carboxylat Δν = ν(as) − ν(s)"]
    assert dv.certainty == ligand.WEAK and "139" in dv.evidence and "keiner Bindungsart" in dv.statement
    assert "Deacon und Phillips" in dv.limit
    # DHLA hat selbst CH₂-Banden: keine Aussage über Reste
    assert found["Reste eines alten Liganden (C–H)"].certainty == ligand.UNKNOWN
    assert "NH₃⁺ / N–H" not in found


@pytest.mark.parametrize("asym, sym, text", [(1578, 1414, "Wie beim Vergleich"), (1635, 1414, "einzähnige"),
                                             (1542, 1445, "chelatisierende")])
def test_delta_nu_gegen_ionisches_salz(asym, sym, text):
    bound = [(asym, 1.0, 16), (sym, .7, 14)]
    dv = by_feature(ligand.compare(spectrum(FREE), spectrum(bound, 1), salt_dv=164))["Carboxylat Δν = ν(as) − ν(s)"]
    assert text in dv.statement and dv.certainty == ligand.WEAK


def test_reste_eines_alten_liganden_und_zwitterion():
    free = [(2956, .3, 14), (2551, .1, 12), (2074, .1, 20), (1578, 1.0, 15), (1414, .8, 14)]
    part = [(2920, 1.0, 12), (2851, .8, 10), (1578, .4, 15), (1414, .3, 14)]
    found = by_feature(ligand.compare(spectrum(free), spectrum(part, 1)))
    assert found["Reste eines alten Liganden (C–H)"].certainty == ligand.HINT
    assert found["S–H-Streckschwingung"].certainty == ligand.WEAK  # alter Ligand noch da: S–H fehlt evtl. nur mangels Austausch
    assert "nicht mehr sichtbar" in found["NH₃⁺ / N–H"].statement
    assert "bereits als Carboxylat" in found["Carboxylgruppe"].statement


def test_keine_aussage_bei_gleichen_spektren_rauschen_fehlendem_bereich():
    assert ligand.compare(spectrum(FREE), spectrum(FREE)) == []
    noisy = ligand.compare(spectrum([], 2, 0.2), spectrum([], 3, 0.2))
    assert [f.certainty for f in noisy] == [ligand.UNKNOWN]
    short = X[X < 2000]
    found = by_feature(ligand.compare(spectrum(FREE, x=short), spectrum(BOUND, 1, x=short)))
    for name in ("S–H-Streckschwingung", "Reste eines alten Liganden (C–H)"):
        assert found[name].certainty == ligand.UNKNOWN
    # S–H im freien Liganden nicht über dem Rauschen: nicht beurteilbar, auch wenn sie danach fehlt
    weak = [b if b[0] != 2560 else (2560, .001, 14) for b in FREE]
    assert by_feature(ligand.compare(spectrum(weak), spectrum(BOUND, 1)))["S–H-Streckschwingung"].certainty \
        == ligand.UNKNOWN
    # zu verrauschte Partikel für eine Bande dieser Höhe
    found = by_feature(ligand.compare(spectrum(FREE), spectrum(BOUND, 1, 0.025)))
    assert found["S–H-Streckschwingung"].certainty == ligand.UNKNOWN


def _csv(path, bands, seed=0):
    x, y = spectrum(bands, seed)
    path.write_text("cm-1,Absorbance\n" + "\n".join(f"{a},{b:.6f}" for a, b in zip(x, y)), encoding="utf-8")
    return path


def test_vergleich_dialog_und_blatt(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow
    from peakwerk.blatt_view import SheetDialog
    from peakwerk.vergleich_view import CompareDialog

    free, part = _csv(tmp_path / "frei.csv", FREE), _csv(tmp_path / "partikel.csv", BOUND, 1)
    w = MainWindow()
    d = CompareDialog(w)
    d.add("ir", [free, part])
    dlg = d.view("ir").open_ligand()
    assert dlg.rows()[0][0] == "S–H-Streckschwingung"
    dlg.salt.setValue(164)
    assert w.vergleich["ir"]["ligand"] == {"particles": str(part), "salt": 164.0}
    dlg.export(str(tmp_path / "l.csv"))
    assert "S–H" in (tmp_path / "l.csv").read_text(encoding="utf-8-sig")
    dlg.copy()
    assert QtWidgets.QApplication.clipboard().text().startswith("Merkmal\tAussage")
    sheet = SheetDialog(w)
    sheet.set_file("ir_frei", free)
    assert not any(r[0].startswith("Ligand:") for r in sheet.rows())
    sheet.set_file("ir_nach", part)
    assert any(r[0] == "Ligand: S–H-Streckschwingung" for r in sheet.rows())


def _cut_labels(view) -> list[str]:
    """Beschriftungen, deren Fläche die Messkurve schneidet oder die aus dem Bild ragen."""
    import pyqtgraph as pg

    x, y = view.curve.getData()
    pts = [view.vb.mapViewToScene(QtCore.QPointF(a, b)) for a, b in zip(x, y)]
    frame = view.vb.sceneBoundingRect().adjusted(-1, -1, 1, 1)
    bad = []
    for item in view._labels:
        if isinstance(item, pg.TextItem):
            r = item.mapRectToScene(item.boundingRect()).adjusted(2, 2, -2, -2)  # Rand des Textfelds ist leer
            if not frame.contains(r) or any(r.contains(p) for p in pts):
                bad.append(item.toPlainText())
    return bad


@pytest.mark.parametrize("mode", ["A", "T"])
def test_ir_beschriftung_verdeckt_die_kurve_nicht(tmp_path, mode):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.ir.view import IrView

    bands = [(c, h, 8) for c, h in ((3300, .5), (2930, .8), (2860, .7), (1710, 1.0), (1575, .9), (1525, .9),
                                    (1420, .6), (1390, .7), (1345, .6), (1295, .5), (1060, .4), (640, .7), (540, .8))]
    v = IrView()
    v.resize(1280, 760)
    v.show()
    v.open_path(_csv(tmp_path / "s.csv", bands))
    v.set_axes(y=mode)
    v.analyse()

    def check():
        for _ in range(4):
            app.processEvents()
        assert v._labels and _cut_labels(v) == []
        full = v.vb.viewRange()[1]
        data = v.curve.getData()[1]
        assert np.ptp(data) > 0 and np.ptp(data) / (full[1] - full[0]) > 0.2

    check()
    assert all(len(it.toPlainText()) < 24 for it in v._labels if hasattr(it, "toPlainText"))
    assert any(it.toolTip() for it in v._labels)
    data = v.curve.getData()[1]
    assert np.ptp(data) / np.diff(v.vb.viewRange()[1])[0] > 0.55  # ganzes Spektrum: Kurve behält die Höhe
    v.vb.setXRange(1300, 1750, padding=0)
    v._fit_y()
    for _ in range(4):
        app.processEvents()
    x, y = v.curve.getData()
    m = (x >= 1300) & (x <= 1750)
    v.curve.setData(x[m], y[m])  # nur die sichtbaren Punkte prüfen
    check()
    v.resize(900, 560)
    check()
    v.close()
