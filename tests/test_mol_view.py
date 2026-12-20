import json
import os
import threading

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtCore, QtTest, QtWidgets  # noqa: E402

from peakwerk.mol import core, view  # noqa: E402

PROPS = {"PropertyTable": {"Properties": [
    {"CID": 2244, "SMILES": "CC(=O)OC1=CC=CC=C1C(=O)O", "Title": "Aspirin"},
    {"CID": 702, "SMILES": "CCO", "Title": "Ethanol"}]}}


def fetch(url):
    if "/synonyms/" in url:
        return json.dumps({"InformationList": {"Information": [{"CID": 2244, "Synonym": ["50-78-2"]}]}})
    return json.dumps(PROPS)


def wait_for(cond, ms=5000):
    timer = QtCore.QElapsedTimer()
    timer.start()
    while not cond() and timer.elapsed() < ms:
        QtTest.QTest.qWait(20)
    return cond()


def app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_name_im_hintergrund_mit_auswahl(tmp_path, monkeypatch):
    app()
    monkeypatch.setattr(view, "cache_dir", lambda: tmp_path)
    v = view.MolView(fetch)
    v.query.setText("Aspirin")
    v.search()
    assert wait_for(lambda: v.go.isEnabled()), v.status.text()
    assert v.molecule.name == "Aspirin" and v.values["cas"].full == "50-78-2"
    assert "C<sub>9</sub>H<sub>8</sub>O<sub>4</sub>" == v.values["formula"].text()
    assert not v.list.isHidden() and v.list.count() == 2
    v.list.setCurrentRow(1)
    assert v.molecule.smiles == "CCO" and v.values["cas"].full == "" and v.values["cas"].text() == "–"
    assert not v.image_of(200, 150).isNull()
    v.values["inchikey"].resize(60, 20)
    v.values["inchikey"]._fit()  # verdeckt: kein resizeEvent
    assert "…" in v.values["inchikey"].text()  # gekürzt statt abgeschnitten, voller Wert bleibt erhalten
    QtTest.QTest.mouseClick(v.values["inchikey"], QtCore.Qt.MouseButton.LeftButton)
    assert QtWidgets.QApplication.clipboard().text() == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N" and "kopiert" in v.status.text()


def test_smiles_lokal_projekt_und_alte_datei(tmp_path):
    app()

    def no_net(url):
        raise AssertionError("kein Netz erwartet")
    v = view.MolView(no_net)
    v.query.setText("c1ccccc1C")
    v.search()
    assert v.molecule.formula == "C7H8" and "lokal" in v.status.text().lower()
    v.numbers.setChecked(True)
    s = json.loads(json.dumps(v.state()))
    w = view.MolView(no_net)
    w.restore(s)
    assert w.molecule == v.molecule and w.numbers.isChecked()
    w.restore({})  # Projekt ohne Molekül-Reiter
    assert w.molecule is None and w.values["smiles"].text() == "–"


def test_fehler_werden_angezeigt(tmp_path, monkeypatch):
    app()
    monkeypatch.setattr(view, "cache_dir", lambda: tmp_path)

    def down(url):
        raise ConnectionError("offline")
    v = view.MolView(down)
    v.query.setText("50-78-3")
    v.search()
    assert wait_for(lambda: v.go.isEnabled()) and "Prüfziffer" in v.status.text()
    v.query.setText("Aspirin")
    v.search()
    assert wait_for(lambda: v.go.isEnabled()) and "offline" in v.status.text()
    assert v.molecule is None


def test_schliessen_waehrend_der_abfrage(tmp_path, monkeypatch):
    app()
    monkeypatch.setattr(view, "cache_dir", lambda: tmp_path)
    gate = threading.Event()

    def slow(url):
        gate.wait(5)
        return fetch(url)
    v = view.MolView(slow)
    v.query.setText("Aspirin")
    v.search()
    v.deleteLater()
    QtWidgets.QApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)
    gate.set()
    QtTest.QTest.qWait(300)  # Ergebnis verfällt ohne Absturz


def test_molfile_oeffnen_und_einfuegen(tmp_path):
    app()
    [m] = core.resolve("CC(=O)c1ccccc1")
    p = tmp_path / "acetophenon.sdf"
    p.write_text(core.molblock(m) + "$$$$\n")
    v = view.MolView()
    v.open_path(p)
    assert v.molecule.formula == "C8H8O" and v.molecule.name == "acetophenon" and v.path == p
    QtWidgets.QApplication.clipboard().setText(core.molblock(m))
    v.paste()
    assert v.molecule.smiles == m.smiles
    v.open_path(tmp_path / "fehlt.mol")
    assert "fehlt.mol" in v.status.text()
