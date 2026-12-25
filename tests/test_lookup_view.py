"""Abfragedialoge (PubChem/COD) und englische Oberfläche im Hauptfenster."""
import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtCore, QtTest, QtWidgets

from peakwerk import i18n
from peakwerk.lookup_view import LookupDialog

PUB = json.dumps({"PropertyTable": {"Properties": [{"CID": 702, "MolecularFormula": "C2H6O", "MolecularWeight": "46.07", "SMILES": "CCO"}]}})
COD = json.dumps([{"file": "2242624", "formula": "- C12 H22 O11 -", "commonname": "sucrose"}])


def _search(d):
    """Die Suche läuft im Hintergrund; warten, bis das Eingabefeld wieder frei ist."""
    d.search()
    timer = QtCore.QElapsedTimer()
    timer.start()
    while not d.query.isEnabled() and timer.elapsed() < 5000:
        QtTest.QTest.qWait(20)


def _win():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    return MainWindow()


def test_pubchem_uebernimmt_smiles():
    w = _win()
    d = LookupDialog(w, "pubchem", lambda u: PUB)
    d.query.setText("ethanol")
    _search(d)
    assert d.table.rowCount() == 1 and "1 Treffer" in d.status.text()
    d.apply()
    assert w.views[0].smiles.text() == "CCO"


def test_cod_laedt_und_oeffnet(monkeypatch, tmp_path):
    w = _win()
    opened = []
    monkeypatch.setattr(w, "open_path", lambda p: opened.append(p))
    d = LookupDialog(w, "cod", lambda u: COD if "result" in u else "data_2242624\n_cell_length_a 1\n")
    d.query.setText("sucrose")
    _search(d)
    d.apply()
    for _ in range(250):  # läuft im Hintergrund
        if opened:
            break
        QtTest.QTest.qWait(20)
    assert opened and opened[0].name == "2242624.cif" and opened[0].read_text(encoding="utf-8").startswith("data_")


def test_netzfehler_wird_gemeldet():
    w = _win()

    def fail(u):
        raise ConnectionError("kein Netz")

    d = LookupDialog(w, "pubchem", fail)
    d.query.setText("x")
    _search(d)
    assert "nicht möglich" in d.status.text()


def test_englisch_im_hauptfenster():
    from peakwerk.ui import settings

    settings().setValue("language", "en")
    try:
        w = _win()
        texts = {a.text() for a in w.findChildren(__import__("PySide6.QtGui", fromlist=["QAction"]).QAction)}
        assert "Open IR spectrum …" in texts or any("Open" in t for t in texts)
        assert "IR öffnen …" not in texts
    finally:
        settings().setValue("language", "de")
        i18n.set_language("de")
