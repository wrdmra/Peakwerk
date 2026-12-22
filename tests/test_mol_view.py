import json
import os
import threading
from pathlib import Path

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


def test_stoffdaten_und_vorhersage(tmp_path, monkeypatch):
    """Ethanol per Name: gemessene Werte aus PUG View (gekürzte Echtdaten), Zustand flüssig, Vorhersage daneben."""
    from test_mol_pubchem import fake

    app()
    monkeypatch.setattr(view, "cache_dir", lambda: tmp_path)
    pug = fake()
    one = {"PropertyTable": {"Properties": [{"CID": 702, "SMILES": "CCO", "Title": "Ethanol"}]}}

    def fetch(url):
        if "pug_view" in url:
            return pug(url)
        if "/synonyms/" in url:
            return json.dumps({"InformationList": {"Information": [{"CID": 702, "Synonym": ["64-17-5"]}]}})
        return json.dumps(one)

    v = view.MolView(fetch)
    v.query.setText("Ethanol")
    v.search()
    assert wait_for(lambda: v.props is not None), v.data_note.text()
    text = v.data.text()
    assert "gemessen" in text and "flüssig" in text and "PubChem" in v.data_note.text()
    tm = v.props.summary("melting_point").median
    assert -120 < tm < -110 and 76 < v.props.summary("boiling_point").median < 80
    assert v.prediction.ok and "logP" in v.pred.text() and "Kritische Temperatur" in v.pred.text()


def test_vorhersage_ohne_pubchem():
    app()
    v = view.MolView(lambda url: (_ for _ in ()).throw(AssertionError("kein Netz erwartet")))
    v.query.setText("CCCCCCCCCCCCCCCCCC")  # Octadecan
    v.search()
    assert "vorhergesagt" in v.data.text() and "nur zu PubChem-Treffern" in v.data_note.text()
    v.query.setText("[Na+].CC(=O)[O-]")
    v.search()
    assert "außerhalb des Gültigkeitsbereichs" in v.pred.text() and "TPSA" in v.pred.text()


def test_cas_als_erste_eingabe_haengt_nicht():
    """Frischer Prozess, erste Eingabe eine CAS-Nummer: RDKit darf nicht erst im Hintergrund-Thread geladen werden."""
    import subprocess
    import sys

    code = (
        "import json, os\n"
        "os.environ['QT_QPA_PLATFORM'] = 'offscreen'\n"
        "from PySide6 import QtTest, QtWidgets\n"
        "app = QtWidgets.QApplication([])\n"
        "from peakwerk.mol import view\n"
        "def fetch(url):\n"
        "    if 'pug_view' in url: raise LookupError('x')\n"
        "    if '/synonyms/' in url: return json.dumps({'InformationList': {'Information': []}})\n"
        "    return json.dumps({'PropertyTable': {'Properties': [{'CID': 702, 'SMILES': 'CCO', 'Title': 'Ethanol'}]}})\n"
        "v = view.MolView(fetch)\n"
        "view.cache_dir = lambda: None\n"
        "v.query.setText('64-17-5'); v.search()\n"
        "for _ in range(200):\n"
        "    QtTest.QTest.qWait(50)\n"
        "    if v.molecule is not None: break\n"
        "print(v.molecule.formula if v.molecule else 'haengt')\n")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60)
    assert out.stdout.strip().endswith("C2H6O"), out.stdout + out.stderr


def test_zersetzung_und_sublimation_gekennzeichnet():
    """Coffein (gekürzte Echtdaten): sublimiert, kein Normalsiedepunkt – das steht dabei statt einer Vorhersage."""
    from peakwerk.mol import pubchem
    from test_mol_pubchem import fake

    app()
    v = view.MolView(lambda url: "")
    v.query.setText("CN1C=NC2=C1C(=O)N(C)C(=O)N2C")
    v.search()
    v.props = pubchem.fetch_props(2519, fake())
    v._fill()
    row = [r for r in v.data.text().split("<tr>") if "Siedepunkt" in r][0]
    assert "Sublimation" in row or "Zersetzung" in row or row.endswith("–</td></tr></table>"), row


def test_zeichnen_aktualisiert_kennungen_und_spektren():
    """Gezeichnete Änderung (verzögertes Signal) zieht Formel und Vorhersagen nach, ohne die Zeichnung neu zu laden."""
    app()
    v = view.MolView(lambda url: (_ for _ in ()).throw(AssertionError("kein Netz erwartet")))
    v.query.setText("CCO")
    v.search()
    assert len(v.editor.model.atoms) == 3
    a = v.editor.model.atoms
    ids = list(a)
    o = next(i for i in ids if a[i].element == "O")
    v.editor.model.set_element(o, "N")  # wie ein Nutzerklick
    v.editor._touch()
    assert wait_for(lambda: v.molecule.formula == "C2H7N")  # Ethylamin
    assert v.query.text() == v.molecule.smiles and v.spectra.molecule is v.molecule
    assert set(v.editor.model.atoms) == set(ids)  # Zeichnung nicht neu aufgebaut


def test_mit_messung_vergleichen(monkeypatch):
    """Echtes 1H-Spektrum (Ibuprofen) aus dem NMR-Reiter wird über die Vorhersage gelegt."""
    from peakwerk.nmr import core as nmr

    app()
    spec = nmr.load(Path(__file__).parent / "data" / "ibuprofen_1h")
    v = view.MolView(lambda url: "")
    v.compare()
    assert "Zuerst" in v.status.text()
    v.query.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    v.search()
    v.compare()
    assert "kein 1H" in v.status.text()
    monkeypatch.setattr(v, "window", lambda: type("W", (), {"views": [type("N", (), {"ds": type("D", (), {"spec": spec})()})()]})())
    v.compare()
    assert "überlagert" in v.status.text() and v.spectra.compared.get("1H")
    assert abs(v.spectra.mhz - spec.mhz) < 1 and "500" in v.spectra.freq.text()  # Multipletts für das Feld der Messung


def test_ir_mit_messung_vergleichen(monkeypatch):
    """Die echte IR-Messung wird via Schaltfläche aus dem IR-Reiter übernommen."""
    import numpy as np
    from peakwerk.ir.view import IrView

    app()
    v = view.MolView(lambda url: "")
    ir = IrView()
    monkeypatch.setattr(v, "window", lambda: type("W", (), {"views": [None, ir]})())
    v.query.setText("CC(C)=O")
    v.search()
    page = v.spectra.pages["IR"]
    v.spectra.tabs.setCurrentWidget(page)
    v.compare()
    assert "kein vergleichbares IR-Spektrum" in v.status.text()
    ir.open_path(Path(__file__).parent / "data" / "ir" / "aceton.jdx")
    ir.trans.setChecked(True)
    x, y = ir.measurement_absorbance()
    v.compare()
    assert "Messung überlagert: IR" == v.status.text()
    measured = next(i for i in page.plot.listDataItems() if i.name() == "messung")
    assert np.allclose(measured.xData, x)
    assert np.allclose(measured.yData, y / y.max())
    expected_absorbance = measured.yData.copy()
    v.spectra.ir_trans.setChecked(True)
    assert np.allclose(measured.yData, 100 * (1 - expected_absorbance))
    ir.trans.setChecked(False)
    v.compare()
    overlays = [i for i in page.plot.listDataItems() if i.name() == "messung"]
    assert len(overlays) == 1
    assert np.allclose(overlays[0].yData, 100 * (1 - expected_absorbance))
    assert v.spectra._ir_legend.isVisible()
    v.query.setText("CCO")
    v.search()
    assert not any(i.name() == "messung" for i in page.plot.listDataItems())


def test_referenz_im_reiter_oeffnen(tmp_path, monkeypatch):
    """Referenzen aus M6 landen im passenden Reiter: IR als Referenzkurve, MS/NMR als gespiegelte Striche."""
    from peakwerk.app import MainWindow
    from peakwerk.mol.references import Reference

    monkeypatch.setattr(view, "cache_dir", lambda: tmp_path / "pubchem")

    app()
    w = MainWindow()
    v = w.views[16]
    v.open_reference(Reference("ir", "Testspektrum", "NIST", "", x=[400.0 + 4 * i for i in range(500)],
                               y=[0.1 + (0.8 if 420 < i < 430 else 0) for i in range(500)]))
    ir = w.views[1]
    assert ir.path is not None and ir.path.suffix == ".csv"
    nmr_ref = Reference("nmr1h", "Ethanol", "NMRShiftDB2", "", x=[1.2, 3.7], y=[3, 2])
    v.open_reference(nmr_ref)
    assert list(w.views[0]._mol_ref.opts["x"]) == [1.2, 3.7] and w.views[0]._mol_ref.opts["height"][0] < 0
    v.open_reference(Reference("msms", "MS/MS", "MassBank", "CC BY", x=[43.0, 58.0], y=[100.0, 20.0]))
    assert list(w.views[2]._mol_ref.opts["x"]) == [43.0, 58.0]
    assert w.tabs.currentWidget() is w.views[2]
    v.query.setText("CCO")
    v.search()
    assert w.views[0]._mol_ref is None and w.views[2]._mol_ref is None  # gehörten zum vorigen Molekül


def test_echtes_fenster_vergleich_bild_und_bericht(tmp_path, monkeypatch):
    """Ohne Attrappe: Vergleich findet das geöffnete 1H-Spektrum; Bildexport und Probenbericht mit geladenem Molfile."""
    from peakwerk.app import MainWindow

    app()
    w = MainWindow()
    w.open_path(Path(__file__).parent / "data" / "ibuprofen_1h")
    v = w.views[16]
    p = tmp_path / "ibuprofen.mol"
    p.write_text(core.molblock(core.resolve("CC(C)Cc1ccc(cc1)C(C)C(=O)O")[0]))
    v.open_path(p)
    v.compare()
    assert "überlagert: 1H" in v.status.text() and v.spectra.tabs.currentWidget() is v.spectra.pages["1H"]
    w.tabs.setCurrentWidget(v)
    for name in ("a.png", "a.svg"):
        monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *a, n=name: (str(tmp_path / n), ""))
        w.export_image()
        assert (tmp_path / name).stat().st_size > 500
    assert w.sample_report(tmp_path / "bericht.pdf")
    keys = [s.toString() for a in w.actions() for s in a.shortcuts()]
    assert len(keys) == len(set(keys)) and {"F1", "Ctrl+K", "Ctrl+Shift+K", "Ctrl+B"} <= set(keys)  # doppelt = wirkungslos
    v.query.setText("CCO")
    v.search()


def test_aufraeumen_behaelt_name_und_leeren_leert():
    app()
    v = view.MolView(lambda url: "")
    seen = []
    v.molecule_changed.connect(seen.append)
    v.query.setText("CCO")
    v.search()
    assert len(seen) == 1  # früher zweimal je Suche
    v.molecule.name = "Ethanol"
    v.editor.clean()
    QtTest.QTest.qWait(600)
    assert v.molecule.name == "Ethanol" and len(seen) == 1
    v.editor.clear()
    assert wait_for(lambda: v.molecule is None) and v.query.text() == "" and "leer" in v.status.text()
    v.query.setText("CCO")
    v.search()
    v.restore({})
    assert not v.editor.model.atoms


def test_spaete_pubchem_antwort_ueberschreibt_nichts(tmp_path, monkeypatch):
    app()
    monkeypatch.setattr(view, "cache_dir", lambda: tmp_path)
    gate = threading.Event()

    def slow(url):
        gate.wait(5)
        return fetch(url)
    v = view.MolView(slow)
    v.query.setText("Aspirin")
    v.search()
    v._resolved("lokal", core.resolve("c1ccccc1"))
    v.go.setEnabled(False)
    gate.set()
    assert wait_for(lambda: v.go.isEnabled()) and v.molecule.smiles == "c1ccccc1"


def test_sdf_mit_mehreren_molekuelen(tmp_path):
    app()
    [a] = core.resolve("CCO")
    [b] = core.resolve("CC(=O)c1ccccc1")
    blocks = [core.molblock(a), "Rest\n\n\nkaputt\n", core.molblock(b)]
    p = tmp_path / "zwei.sdf"
    p.write_text("$$$$\n".join(blocks) + "$$$$\n")
    v = view.MolView()
    v.open_path(p)
    assert [v.list.item(i).text().split(" · ")[1] for i in range(v.list.count())] == ["C2H6O", "C8H8O"]
    assert v.list.item(1).text().startswith("3. ") and not v.list.isHidden() and "2" in v.status.text()
    v.list.setCurrentRow(1)
    assert v.molecule.formula == "C8H8O"
    p.write_text(core.molblock(a) + "$$$$\n")
    v.open_path(p)
    assert v.list.isHidden() and v.list.count() == 1
