"""Roadmap 1.8.0: Messungen eindeutig einer Probe zuordnen."""
import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from aprogram import publication, session  # noqa: E402
from aprogram.app import MainWindow  # noqa: E402
from aprogram.candidate_view import CandidateDialog  # noqa: E402

DATA = Path(__file__).parent / "data"


def test_foreign_ir_stays_out_of_candidates_and_reports(tmp_path, monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    ir = w.views[1]
    ir.open_path(DATA / "ir" / "aceton.jdx")
    ir.analyse()
    assert w.belongs(ir) and "IR" in w.characterisation_text()  # ohne Entscheidung wie bisher
    w.sample = {"id": "a1", "name": "DM-7", "batch": "Charge 1"}
    w.set_role(ir, "Referenz")
    assert ir.exp_line() and ir.exp_line() not in w.characterisation_text()
    assert "IR" not in [s.label for s in publication.collect(w)]
    assert w.excluded() == [f"{ir.title}: aceton.jdx (Referenz)"]
    dialog = CandidateDialog(w)
    assert not dialog.use_ir.isEnabled() and not dialog.use_ir.isChecked() and "Referenz" in dialog.use_ir.text()
    dialog.deleteLater()
    shown = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "information", lambda *a: shown.append(a[2]))
    assert not w.sample_report(tmp_path / "bericht.pdf") and "Keine Messung der Probe" in shown[0]
    w.views[2].formula.setText("C3H6O")  # eigene Angabe der Probe: Bericht ohne die Referenz
    assert w.sample_report(tmp_path / "bericht.pdf") and (tmp_path / "bericht.pdf").stat().st_size

    saved = tmp_path / "probe.aprog"
    session.save(w, saved)
    w2 = MainWindow()
    assert session.load(w2, saved) == []
    assert w2.role(w2.views[1]) == "Referenz" and w2.sample["batch"] == "Charge 1"
    w2.views[1].open_path(DATA / "ir" / "aceton.jdx")  # neu geöffnet: Zuordnung neu treffen
    w2.views[1].path = tmp_path / "andere.jdx"
    assert w2.role(w2.views[1]) == "Probe"


def test_old_session_without_roles(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[1].open_path(DATA / "ir" / "aceton.jdx")
    saved = tmp_path / "alt.aprog"
    session.save(w, saved)
    data = json.loads(saved.read_text(encoding="utf-8"))
    del data["roles"]
    data["sample"] = {"mass": 10.0}
    saved.write_text(json.dumps(data), encoding="utf-8")
    w2 = MainWindow()
    assert session.load(w2, saved) == []
    assert w2.belongs(w2.views[1]) and "id" not in w2.sample and not w2.excluded()


def test_sample_dialog_cancel_and_accept(monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[1].open_path(DATA / "ir" / "aceton.jdx")
    monkeypatch.setattr(QtWidgets.QDialog, "exec", lambda self: QtWidgets.QDialog.DialogCode.Rejected)
    w.sample_dialog()
    assert w.sample == {}
    def accept(dialog):
        dialog.findChildren(QtWidgets.QLineEdit)[1].setText("Charge 2")
        dialog.findChild(QtWidgets.QComboBox).setCurrentText("unklar")
        return QtWidgets.QDialog.DialogCode.Accepted
    monkeypatch.setattr(QtWidgets.QDialog, "exec", accept)
    w.sample_dialog()
    assert w.sample["batch"] == "Charge 2" and len(w.sample["id"]) == 12 and w.role(w.views[1]) == "unklar"
    ident = w.sample["id"]
    w.sample_dialog()
    assert w.sample["id"] == ident  # Kennung bleibt stabil
