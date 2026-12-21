"""R3: Strukturprüfung (Befunde, erwartete Kreuzpeaks, optimale Zuordnung, Oberfläche)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6.QtWidgets import QApplication  # noqa: E402

from peakwerk import candidates  # noqa: E402
from peakwerk.mol import check, core, spectra, twod  # noqa: E402
from peakwerk.nmr.core import Multiplet  # noqa: E402

DATA = Path(__file__).parent / "data"


def _mol(smiles):
    return core.parse_local(smiles, "smiles")


def test_zuordnung_als_gesamtoptimum():
    # gierig: 2,0↔2,1 zuerst, dann bliebe 2,4 ohne Partner (1,75 ist 0,65 entfernt); optimal werden beide Paare gebildet
    sigs = [spectra.Signal(2.4, 1, ""), spectra.Signal(2.0, 1, "")]
    res = spectra.compare(sigs, [2.15, 1.75], 0.3)
    assert [r["peak"] for r in res] == [2.15, 1.75]
    assert spectra.compare(sigs, [], 0.3)[0]["peak"] is None


def test_kreuzpeaks_ethanol():
    # Ethanol: HSQC CH2 und CH3; HMBC 2J CH2→CH3 und CH3→CH2 (OH zählt nicht); COSY CH2/CH3 in beiden Richtungen
    peaks = twod.cross_peaks(_mol("CCO"))
    kinds = [p["type"] for p in peaks]
    assert (kinds.count("HSQC"), kinds.count("HMBC"), kinds.count("COSY")) == (2, 2, 2)
    for p in peaks:
        assert p["sd2"] > 0 and p["sd1"] > 0 and p["f2"] < 5  # kein OH
    hsqc = sorted((p["f2"], p["f1"]) for p in peaks if p["type"] == "HSQC")
    assert hsqc[0][1] < 30 < hsqc[1][1]  # CH3 bei ≈18 ppm, CH2 bei ≈58 ppm


def test_kreuzpeaks_aequivalente_atome():
    # Aceton: beide CH3 ein Signal: 1 HSQC; HMBC CH3→C=O und CH3→anderes CH3 (3J); kein COSY
    peaks = twod.cross_peaks(_mol("CC(C)=O"))
    assert sorted(p["type"] for p in peaks) == ["HMBC", "HMBC", "HSQC"]


def _data(h, c, **kw):
    return candidates.Measurements(h=[Multiplet(x, x - 0.01, x + 0.01, "m", [], 1.0, n) for x, n in h], c=c, **kw)


def test_richtig_und_falsch():
    # Ethylacetat, SDBS (CDCl3)
    data = _data([(4.12, 2), (2.05, 3), (1.26, 3)], [171.1, 60.4, 21.0, 14.2])
    right = check.check(_mol("CCOC(C)=O"), data)
    wrong = check.check(_mol("CCC(=O)OC"), data)  # Methylpropionat
    count = lambda fs: sum(f["status"] == "widerspricht" for f in fs)  # noqa: E731
    assert count(right) == 0 and count(wrong) > 0
    line = next(f for f in right if f["method"] == "13C")
    assert "gemessen" in line["text"] and "Toleranz" in line["text"] and line["target"][0] == "13C"
    assert {"HRMS", "2D", "IR"} <= {f["method"] for f in right if f["status"] == "offen"}  # nicht gemessen
    assert [check.ORDER[f["status"]] for f in right] == sorted(check.ORDER[f["status"]] for f in right)


def test_knopf_und_2d_marken(monkeypatch):
    QApplication.instance() or QApplication([])
    from peakwerk.app import MainWindow
    from peakwerk.mol.view import MolView

    w = MainWindow()
    mol = next(v for v in w.views if isinstance(v, MolView))
    nmr = w.views[0]
    for name in ("ibuprofen_1h", "ibuprofen_13c", "ibuprofen_cosy"):
        w.open_path(DATA / name)
    mol.query.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    mol.search()
    mol.check()
    d = mol._check
    methods = {f["method"] for f in d.findings}
    assert {"1H", "13C", "HRMS", "IR"} <= methods, d.summary.text()
    assert not any(f["method"] == "Formel" for f in d.findings)  # vorbelegte Formel ist keine Messung
    assert "WIDERSPRICHT" in d.report_text() or "OFFEN" in d.report_text()
    row = next(i for i, f in enumerate(d.findings) if f["target"] and f["method"] == "13C")
    d.goto(row)
    assert w.tabs.currentWidget() is nmr
    i = next(i for i, x in enumerate(nmr.sets) if getattr(x.spec, "kind", "") == "COSY")
    nmr.list.setCurrentRow(i)
    panel = nmr.panel2d
    panel.predicted.setChecked(True)
    assert panel._pred_items, panel.predicted_note.text()
    panel.predicted.setChecked(False)
    assert not panel._pred_items
    d.close()
    monkeypatch.setattr(w, "_confirm_changes", lambda *_: True)
    w.close()
