"""Roadmap 1.8.0: Messungen eindeutig einer Probe zuordnen."""
import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

from PySide6 import QtWidgets  # noqa: E402

from peakwerk import publication, session  # noqa: E402
from peakwerk.app import MainWindow  # noqa: E402
from peakwerk.candidate_view import CandidateDialog  # noqa: E402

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
    assert w2.decided(w2.views[1]) is None and w2.role(w2.views[1]) == "unklar"  # Vorschlag: passt nicht zu DM-7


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

    def other_batch(dialog):
        dialog.findChildren(QtWidgets.QLineEdit)[0].setText("DM-7")
        return QtWidgets.QDialog.DialogCode.Accepted
    monkeypatch.setattr(QtWidgets.QDialog, "exec", other_batch)
    w.sample_dialog()  # bisher ohne Namen: Name nachgetragen, gleiche Probe
    assert w.sample["id"] == ident and w.sample["name"] == "DM-7"
    seen = {}

    def switch(dialog):
        dialog.findChildren(QtWidgets.QLineEdit)[1].setText("Charge 3")
        seen["id"] = next(x.text() for x in dialog.findChildren(QtWidgets.QLabel) if ident in x.text())
        return QtWidgets.QDialog.DialogCode.Accepted
    monkeypatch.setattr(QtWidgets.QDialog, "exec", switch)
    w.sample_dialog()  # Chargenwechsel: neue Kennung, vorher angekündigt
    assert seen["id"].startswith("neu") and w.sample["id"] != ident and len(w.sample["id"]) == 12


def test_suggest_from_path():
    p = Path("D:/Messungen/DM-7/Charge 1/ir.jdx")
    assert session.suggest(p, "") == "Probe"  # ohne Probenname wie bisher
    assert session.suggest(p, "DM-7", "Charge 1") == "Probe"
    assert session.suggest(p, "dm 7", "charge-1") == "Probe"
    assert session.suggest(p, "DM-7", "Charge 2") == "unklar"
    assert session.suggest(Path("D:/x/DM-70/ir.jdx"), "DM-7") == "unklar"
    assert session.suggest(Path("D:/DM-7/a/b/c/ir.jdx"), "DM-7") == "unklar"  # nur Datei und zwei Ordner darüber
    assert session.suggest(None, "DM-7") == "Probe"


def test_same_name_other_batch_is_unclear(tmp_path, monkeypatch):
    """Abnahme 1.8.0: gleich benannte Probe aus anderer Charge gelangt nicht in Bewertung und Bericht."""
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    files = {}
    for batch in ("Charge 1", "Charge 2"):
        folder = tmp_path / "DM-7" / batch
        folder.mkdir(parents=True)
        files[batch] = folder / "ir.jdx"
        files[batch].write_bytes((DATA / "ir" / "aceton.jdx").read_bytes())
    w = MainWindow()
    w.sample = {"name": "DM-7", "batch": "Charge 1"}
    ir = w.views[1]
    w.open_path(files["Charge 2"])  # Hinweis gleich beim Öffnen
    assert "passt nicht zu Probe DM-7 / Charge 1" in w.statusBar().currentMessage()
    assert w.page_title.text() == f"{ir.title} · unklar"
    ir.analyse()
    assert w.role(ir) == "unklar" and ir.exp_line() not in w.characterisation_text()
    assert "Nicht verwendet: " in w.crosscheck_text() and "ir.jdx (unklar)" in w.crosscheck_text()
    dialog = CandidateDialog(w)
    assert not dialog.use_ir.isChecked()
    dialog.deleteLater()
    ir.open_path(files["Charge 1"])
    ir.analyse()
    assert w.role(ir) == "Probe" and ir.exp_line() in w.characterisation_text()
    assert "Nicht verwendet" not in w.crosscheck_text()

    def edit(dialog):  # Vorschlag folgt der Charge, eigene Entscheidung bleibt
        line = dialog.findChildren(QtWidgets.QLineEdit)[1]
        box = dialog.findChild(QtWidgets.QComboBox)
        label = next(x for x in dialog.findChildren(QtWidgets.QLabel) if "b9770e" in x.styleSheet())
        assert not label.text()
        line.setText("Charge 2")
        assert box.currentText() == "unklar" and label.text().startswith("Unklar") and "ir.jdx" in label.text()
        box.setCurrentText("Referenz")
        box.activated.emit(1)
        line.setText("Charge 1")
        assert box.currentText() == "Referenz"
        return QtWidgets.QDialog.DialogCode.Accepted
    monkeypatch.setattr(QtWidgets.QDialog, "exec", edit)
    w.sample_dialog()
    assert w.decided(ir) == "Referenz" and w.sample["batch"] == "Charge 1"


def test_reference_marked_and_sample_switch_preview(tmp_path, monkeypatch):
    """1.8.0 Schritt 3: Vergleichsdaten kenntlich, Probenwechsel zeigt, was mitwechselt."""
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    folder = tmp_path / "DM-7" / "Charge 1"
    folder.mkdir(parents=True)
    (folder / "ir.jdx").write_bytes((DATA / "ir" / "aceton.jdx").read_bytes())
    (folder / "benzol.res").write_bytes((DATA / "cif" / "benzol.res").read_bytes())
    w = MainWindow()
    w.sample = {"name": "DM-7", "batch": "Charge 1"}
    ir, cif = w.views[1], w.views[13]
    ir.open_path(folder / "ir.jdx")
    cif.open_path(folder / "benzol.res")
    w.set_role(cif, "Probe")  # selbst entschieden
    w.tabs.setCurrentIndex(1)
    w._sync_nav(1)
    assert w.page_title.text() == ir.title

    seen = {}

    def switch(dialog):
        change = dialog.findChild(QtWidgets.QLabel, "sampleSwitch")
        assert not change.text()  # ohne Wechsel keine Vorschau
        dialog.findChildren(QtWidgets.QLineEdit)[1].setText("Charge 2")
        seen["text"] = change.text()
        return QtWidgets.QDialog.DialogCode.Accepted
    monkeypatch.setattr(QtWidgets.QDialog, "exec", switch)
    w.sample_dialog()
    text = seen["text"]
    assert text.startswith("Wechsel von DM-7 / Charge 1 zu DM-7 / Charge 2.")
    assert f"{ir.title} · ir.jdx: Probe → unklar" in text
    assert "Bleibt, selbst zugeordnet" in text and f"{cif.title} · benzol.res: Probe" in text
    assert w.page_title.text() == f"{ir.title} · unklar"
    w.set_role(ir, "Referenz")
    w._sync_nav(1)
    assert w.page_title.text() == f"{ir.title} · Referenz"
    assert f"Vergleichsdaten: {ir.title}: ir.jdx (Referenz)" in w.crosscheck_text()


def test_nmr_folder_of_other_batch_is_not_used(tmp_path):
    """NMR: die Zuordnung gilt für den gewählten Probenordner."""
    import shutil

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    for batch in ("Charge 1", "Charge 2"):
        shutil.copytree(DATA / "ibuprofen_1h", tmp_path / "DM-7" / batch / "ibuprofen_1h")
    w = MainWindow()
    w.sample = {"name": "DM-7", "batch": "Charge 1"}
    nmr = w.views[0]
    w.open_path(tmp_path / "DM-7" / "Charge 2" / "ibuprofen_1h")
    w.open_path(tmp_path / "DM-7" / "Charge 1" / "ibuprofen_1h")
    rows = {d.spec.path.parent.name: i for i, d in enumerate(nmr.sets)}
    nmr.list.setCurrentRow(rows["Charge 2"])
    assert w.role(nmr) == "unklar" and w.nmr_sets() == []
    assert f"Nicht verwendet: {nmr.title}: Charge 2 (unklar)" in w.crosscheck_text()
    assert not [s for s in publication.collect(w) if "NMR" in s.label]
    dialog = CandidateDialog(w)
    assert not dialog.use_nmr.isEnabled() and "unklar" in dialog.use_nmr.text()
    dialog.deleteLater()
    nmr.list.setCurrentRow(rows["Charge 1"])
    assert w.role(nmr) == "Probe" and len(w.nmr_sets()) == 1
    w.set_role(nmr, "Referenz")
    saved = tmp_path / "nmr.aprog"
    session.save(w, saved)
    w2 = MainWindow()
    assert session.load(w2, saved) == []
    assert w2.decided(w2.views[0]) == "Referenz" and w2.nmr_sets() == []
    w2.views[0].list.setCurrentRow(rows["Charge 2"])
    assert w2.decided(w2.views[0]) is None  # anderer Ordner: Entscheidung gilt dort nicht
