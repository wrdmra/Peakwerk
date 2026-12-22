import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from peakwerk.app import MainWindow  # noqa: E402
from peakwerk.nmr import library  # noqa: E402

DATA = Path(__file__).parent / "data"
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def _view(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)  # NMR-Reiter; das Hauptfenster zeigt bei gemischten Ordnern die Fundliste
    v = w.views[0]
    v.lib_path = tmp_path / "lib.json"
    v.list.setCurrentRow(next(i for i, d in enumerate(v.sets) if d.spec.nucleus == "1H" and hasattr(d, "mults")))
    return w, v


def test_alles_automatisch(tmp_path):
    w, v = _view(tmp_path)
    v.smiles.setText(IBU)
    library.add_entry(v.lib_path, "Ibuprofen", "1H NMR (400 MHz, CDCl3) δ 7.21 (d, J = 8.1 Hz, 2H), "
                      "7.09 (d, J = 8.1 Hz, 2H), 3.70 (q, J = 7.1 Hz, 1H), 2.44 (d, J = 7.2 Hz, 2H), "
                      "1.84 (m, 1H), 1.49 (d, J = 7.1 Hz, 3H), 0.90 (d, J = 6.6 Hz, 6H).", "1H", "CDCl3", IBU)
    text = v.auto_all()
    ds = v.ds
    assert ds.spec.nucleus == "1H" and len(ds.mults) >= 6 and ds.integrals
    assert "¹H NMR" in text and "¹³C NMR" in text  # beide Kerne der Probe
    assert "Fragmente:" in text and "Strukturabgleich:" in text and "Bibliothek: Ibuprofen" in text
    names = sorted(f.name for f in v._fragments())
    assert len(names) == 3 and names[0].startswith("1,4-dis") and names[1].startswith("CH3-CH") and names[2].startswith("Isobutyl")
    pdf = tmp_path / "bericht.pdf"
    v.write_pdf(pdf)
    assert pdf.stat().st_size > 5000
    h = v.report_html
    assert "<h3>Fragmente</h3>" in h and "Isobutyl" in h and "<h3>Strukturabgleich</h3>" in h and "C13H18O2" in h
    html = v.report.toPlainText()
    assert html  # Experimentalzeile vorhanden


def test_ohne_smiles_und_bibliothek(tmp_path):
    w, v = _view(tmp_path)
    text = v.auto_all()
    assert "Strukturabgleich" not in text and "Bibliothek" not in text and "Fragmente:" in text
    v.write_pdf(tmp_path / "x.pdf")
    assert "Strukturabgleich" not in v.report_html
