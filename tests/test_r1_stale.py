"""R1: Werte der vorigen Datei stehen nach Dateiwechsel/Ladefehler nicht als gültig da."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
from PySide6 import QtWidgets

from peakwerk import tabledialog


def _app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _rows(k):
    t = np.array([290.0, 300.0, 310.0])
    return [(a, k * np.exp(-6000 / a)) for a in t]


def _dialog(data):
    d = tabledialog.arrhenius_dialog()

    def source():
        if data["rows"] is None:
            raise ValueError("keine Daten")
        return data["rows"], {"kelvin": True}, []

    d.set_source(source, key=lambda: data["name"])
    return d


def test_dateiwechsel_und_ladefehler(tmp_path):
    _app()
    data = {"rows": _rows(1e7), "name": "A"}
    d = _dialog(data)
    d.import_measurements()
    d.calculate()
    assert "Arrhenius" in d.result.text() and d.plot.listDataItems()
    data.update(name="B")
    d.check_source()
    assert "anderen Daten" in d.result.text() and not d.plot.listDataItems() and len(d.values()) == 3
    d.calculate()
    assert "anderen Daten" in d.result.text()  # Rechnen mit den alten Werten bleibt gekennzeichnet
    data.update(rows=None)
    d.import_measurements()
    assert d.result.text() == "keine Daten" and not len(d.values()) and not d.plot.listDataItems()
    # Zustand (Sitzung) kennt die Herkunft
    data.update(rows=_rows(1e7), name="A")
    d.import_measurements()
    other = _dialog(data)
    other.restore(d.state())
    data["name"] = "B"
    assert other.stale()


def test_von_hand_eingetragene_werte_bleiben():
    _app()
    data = {"rows": None, "name": "A"}
    d = _dialog(data)
    for r, (a, b) in enumerate(_rows(1e7)):
        d.table.setItem(r, 0, QtWidgets.QTableWidgetItem(str(a)))
        d.table.setItem(r, 1, QtWidgets.QTableWidgetItem(str(b)))
    d.import_measurements()
    data["name"] = "B"
    d.check_source()
    d.calculate()
    assert len(d.values()) == 3 and "anderen Daten" not in d.result.text()


def test_dosy_karte_wird_bei_fehler_geleert():
    _app()
    d = tabledialog.dosy_dialog()
    panel = d.map_panel
    panel.table.setRowCount(2)
    panel.peaks, panel.path = [object()], "alt"

    def source():
        raise ValueError("Kein DOSY-Experiment")

    panel.set_source(source)
    panel.calculate()
    assert panel.table.rowCount() == 0 and not panel.peaks
    panel.table.setRowCount(2)
    panel.path = "alt"
    panel.check_source("neu")
    assert panel.table.rowCount() == 0


def test_pl_standard_nach_ladefehler(tmp_path, monkeypatch):
    _app()
    from peakwerk.pl.view import PlView

    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: None)
    good = tmp_path / "std.csv"
    good.write_text("\n".join(f"{x},{np.exp(-((x - 450) / 20) ** 2):.6f}" for x in range(380, 600)))
    v = PlView()
    v.f_ref.setValue(123)  # von Hand: bleibt bei Ladefehler ohne vorige Datei
    v.set_reference(tmp_path / "fehlt.csv")
    assert v.f_ref.value() == 123
    v.open_path(good)
    v.set_reference(good)
    assert v.f_ref.value() > 0 and v.f_ref.value() != 123
    v.set_reference(tmp_path / "fehlt.csv")
    assert v.f_ref.value() == 0 and v.phi is None
    # geladene Sitzung ohne Standard: die alte Datei darf F nicht wieder überschreiben
    v.set_reference(good)
    v.restore({"f_ref": 55.0}, good)
    assert v.f_ref.value() == 55 and v.ref_xy is None
