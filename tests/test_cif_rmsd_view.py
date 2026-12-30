"""CIF-Ansicht: RMSD zu einer zweiten Struktur."""
import os
import shutil
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets

from peakwerk.cif.view import CifView

DATA = Path(__file__).parent / "data" / "cif"


def test_rmsd_struktur_gegen_kopie_ist_null(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    kopie = tmp_path / "kopie.cif"
    shutil.copy(DATA / "sucrose.cif", kopie)
    v = CifView()
    v.open_path(DATA / "sucrose.cif")
    v._no_exec = True
    v.rmsd_dialog(kopie)
    res = v._rmsd_result
    assert res.rmsd < 1e-6 and len(res.pairs) >= 10 and not res.inverted


def test_alle_unterreiter_sichtbar():
    """„Elektronendichte“ war abgeschnitten, „Verfeinerungen“ lag ganz außerhalb."""
    from PySide6 import QtWidgets
    from peakwerk.cif.view import CifView

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = CifView()
    v.resize(1100, 700)
    v.show()
    app.processEvents()
    bar = v.tabs.tabBar()
    assert bar.tabText(bar.count() - 1) == "Verfeinerungen"
    assert bar.tabRect(bar.count() - 1).right() <= bar.width()
    v.close()
