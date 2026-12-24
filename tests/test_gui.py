"""Rauchtest der Oberfläche (ohne Bildschirm)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import pytest  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from peakwerk.app import MainWindow  # noqa: E402
from peakwerk.nmr import core  # noqa: E402

DATA = Path(__file__).parent / "data"


def test_start_ohne_scipy():
    """scipy, nmrglue und RDKit erst bei der ersten Auswertung laden: beim Start kosten sie ~1 s."""
    import subprocess
    import sys
    code = ("import sys, peakwerk.app; "
            "print([m for m in sys.modules if m.split('.')[0] in ('scipy', 'nmrglue', 'rdkit')])")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True).stdout
    assert out.strip() == "[]"


def test_stylesheet_ohne_ereignisfilter():
    """Das Stylesheet löst Zehntausende Ereignisse aus; liefen sie durch den Python-Filter, dauerte der Start länger."""
    from PySide6 import QtCore

    from peakwerk import style
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    areas = w.findChildren(QtWidgets.QScrollArea, "inspectorArea")
    contents = [a.widget() for a in areas]
    watch, calls = w.history.watch, []
    w.history.watch = lambda obj, e: calls.append(1) or watch(obj, e)
    before = app.styleSheet()
    try:
        style.sheet(app, w)
        assert not calls
        assert areas and [a.widget() for a in areas] == contents  # rechte Spalten wieder eingesetzt
        app.sendEvent(w, QtCore.QEvent(QtCore.QEvent.Type.User))
        assert calls  # Filter (Ablegen, Rückgängig, Kopieren) wieder aktiv
    finally:
        w.close()
        app.removeEventFilter(w)
        w.deleteLater()
        app.setStyleSheet(before)


def test_nmr_befehlszeile_und_teilung():
    """Befehlszeile ganz sichtbar (ragte rechts aus den Reitern), Spektrum klein ziehbar, aber nie ganz weg."""
    from PySide6 import QtCore
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1500, 900)
    w.show()
    QtWidgets.QApplication.processEvents()
    v = w.views[0]
    right = v.cmd.mapTo(v.tabs, QtCore.QPoint(v.cmd.width(), 0)).x()
    assert right <= v.tabs.width()
    s = v.center.widget(0)
    s.setSizes([0, 2000])
    assert s.sizes()[0] > 0
    w.close()


def test_hinweis_verschwindet_mit_daten():
    """„Noch keine Daten“ darf nach dem Laden nicht stehen bleiben (Hintergrund war zwischengespeichert)."""
    from peakwerk.plot import SpectrumPlot
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    pics = []
    for hint in ("Noch keine Daten.", ""):
        p = SpectrumPlot()
        p.hint = hint
        p.resize(400, 300)
        p.show()
        app.processEvents()
        p.grab()  # erst leer zeichnen, wie beim Programmstart
        p.plot([0, 1, 2], [0, 5, 0])
        app.processEvents()
        pics.append(p.grab().toImage())
        p.close()
    assert pics[0] == pics[1]


def test_open_and_analyse(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    assert len(v.sets) == 4
    v.list.setCurrentRow(2)  # COSY
    assert v.center.currentIndex() == 1 and v.panel2d.proj[0] is not None  # 1H der Probe als Projektion
    v.panel2d._pick()
    assert len(v.panel2d.ds.peaks) >= 8
    assert all(p.volume > 0 for p in v.panel2d.ds.peaks) and v.panel2d.table.item(0, 3).text()
    v.panel2d._wheel(120)
    for m in range(5):  # alle Projektionsarten
        v.panel2d.proj_mode.setCurrentIndex(m)
    v.panel2d.proj_mode.setCurrentIndex(0)
    v.panel2d._integrate_view()  # ganzer Bereich
    assert len(v.panel2d.ds.regions) == 1 and v.panel2d.reg_table.item(0, 2).text() == "1.000"
    v.panel2d._symmetrize()
    assert v.panel2d.ds.spec.sym and not v.panel2d.sym.isEnabled()
    v.list.setCurrentRow(1)
    v.vb.mode = "mult"
    v._range(2.40, 2.50)
    v.vb.mode = "integral"
    v._range(0.86, 0.95)
    v._pick()
    v._sino()
    assert v.no_solvent.isChecked()
    assert v.peak_table.columnCount() == 4 and v.peak_table.item(0, 3).text()
    assert "S/N =" in v.snr.text()
    v.ph0.setValue(10)
    assert v.ds.mults[0].kind == "d" and v.ds.integrals and v.ds.peaks
    csv = tmp_path / "ir.csv"
    csv.write_text("x,y\n" + "\n".join(f"{400 + 2 * i},{1.0 if abs(400 + 2 * i - 1715) > 10 else 0.2}" for i in range(1800)))
    w.open_path(csv)
    w.views[1].analyse()
    assert w.views[1].res["peaks"]
    app.processEvents()


def test_auto_and_sample_assignment():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)  # 1H
    v._auto()
    assert [m.kind for m in v.ds.mults] == ["d", "d", "q", "d", "m", "d", "d"]
    assert "0.90 (d, J = 6.6 Hz, 6H)" in v.report.toPlainText()
    v.sim.setChecked(True)  # Simulation 1. Ordnung als Überlagerung
    v.sim.setChecked(False)
    v._auto_integrals(core.read_intrng(v.ds.spec.path))  # Knopf „Aus TopSpin“
    assert len(v.ds.integrals) == 6 and v.int_table.rowCount() == 6
    v.q["nra"].setValue(6)  # qNMR: Isobutyl-CH3 (6H) gegen CH2 (Zeile 3, 2H)
    v.q["na"].setValue(6)
    v.q["nrs"].setValue(3)
    v.q["ns"].setValue(2)
    assert "Gehalt Analyt: 10" in v.q_result.text() or "Gehalt Analyt: 9" in v.q_result.text()
    from dataclasses import replace
    from peakwerk.nmr.view import Dataset
    v.add(Dataset(replace(v.ds.spec, complex_data=0.5 * v.ds.spec.complex_data)))  # zweites 1H
    v.list.item(len(v.sets) - 1).setSelected(True)  # aktuelles 1H plus Kopie
    v._difference()
    assert v.ds.spec.derived and v.list.currentRow() == len(v.sets) - 1
    v.list.setCurrentRow(1)
    v._auto_integrals()
    v._series()  # beide 1H-Spektren
    assert v._series_dialog.findChild(QtWidgets.QTableWidget).rowCount() == 3
    v._series_dialog.close()
    v.list.setCurrentRow(1)
    v.assign_sample()
    r = v._dialog.r
    assert "COSY" in r.used and len(r.carbons) >= 9
    app.processEvents()


def test_session_roundtrip(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    v._shift(0.01)
    v._auto()
    v.vb.mode = "integral"
    v._range(0.86, 0.95)
    v.vb.setXRange(0.87, 0.93, padding=0)
    v._deconvolve()  # Dublett bei 0.90 → zwei Linien
    assert len(v.ds.decon) == 2 and v.decon_table.rowCount() == 2
    v.lit_text.setPlainText("δ 7.21 (d, J = 8.1 Hz, 2H), 0.89 (d, J = 6.6 Hz, 6H)")
    v._match()
    v.panel2d.ds = None
    v.sets[2].level *= 2
    v.sets[2].regions = [[3.0, 2.0, 2.0, 1.0, 5.0]]
    v.q["mwa"].setValue(206.28)
    v.q_purity.setValue(99.5)
    f = tmp_path / "a.aprog"
    w.session_path = f
    assert w.save() and not w.changed()
    w2 = MainWindow()
    w2.load(f)
    v2 = w2.views[0]
    a, b = v.sets[1], v2.sets[1]
    assert abs(a.spec.ppm[0] - b.spec.ppm[0]) < 1e-9 and [m.text() for m in a.mults] == [m.text() for m in b.mults]
    assert b.integrals == a.integrals and b.match is not None and b.lit_text == a.lit_text
    assert b.decon == a.decon
    assert v2.sets[2].level == v.sets[2].level
    assert v2.sets[2].regions == [[3.0, 2.0, 2.0, 1.0, 5.0]]
    assert v2.q["mwa"].value() == 206.28 and v2.q_purity.value() == 99.5
    app.processEvents()


def test_ir_reference(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    for name, c in (("a.csv", 1715), ("b.csv", 1740)):
        (tmp_path / name).write_text("x,y\n" + "\n".join(
            f"{400 + 2 * i},{1.0 if abs(400 + 2 * i - c) > 10 else 0.2}" for i in range(1800)))
    w.open_path(tmp_path / "a.csv")
    iv = w.views[1]
    iv.set_reference(tmp_path / "b.csv")
    assert iv.ref is not None and "Korrelation" in iv.compare.text()
    app.processEvents()


def test_auto_integrals_and_zoom():
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(1)
    v._auto_integrals()
    assert [v.int_table.item(r, 2).text() for r in range(v.int_table.rowCount())] == \
        ["2.05", "1.99", "0.99", "1.98", "0.99", "3.00", "6.02"]  # mit Flanken integriert, CHCl3 abgezogen
    v._zoom_row(v.int_table, 2, None)
    (x0, x1), _ = v.vb.viewRange()
    assert 3.4 < min(x0, x1) < 3.6 and 3.8 < max(x0, x1) < 4.0
    assert v.si.currentText() == "64k"  # SI aus procs
    v.si.setCurrentText("16k")
    v._reprocess()
    assert len(v.ds.spec.real) == 16384 and v.si.currentText() == "16k"
    app.processEvents()


def test_open_nmr_jcamp(tmp_path):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    f = tmp_path / "ibu.jdx"
    core.write_jcamp(core.load(DATA / "ibuprofen_1h"), f)
    w = MainWindow()
    w.open_path(f)
    v = w.views[0]
    assert w.tabs.currentWidget() is v and len(v.sets) == 1 and v.ds.spec.nucleus == "1H"
    v._auto()
    assert "0.90 (d, J = 6.6 Hz, 6H)" in v.report.toPlainText()
    pdf = tmp_path / "bericht.pdf"
    v.write_pdf(pdf)
    assert pdf.read_bytes()[:5] == b"%PDF-" and pdf.stat().st_size > 20000  # mit Spektrumbild
    w.session_path = tmp_path / "j.aprog"
    assert w.save()
    w2 = MainWindow()
    w2.load(w.session_path)
    assert [m.text() for m in w2.views[0].sets[0].mults] == [m.text() for m in v.ds.mults]
    app.processEvents()


def test_command_line_and_parameters():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.views[0].open_path(DATA)
    v = w.views[0]
    v.list.setCurrentRow(0)  # 13C mit pdata
    assert any(r[1] == "NS" and r[2] == "1024" for r in v._params)
    v.param_filter.setText("ns")
    assert all("ns" in v.param_table.item(r, 1).text().lower() for r in range(v.param_table.rowCount()))
    assert v.run_command("ns").startswith("NS = 1024") and v.run_command("d1") == "D1 = 1 (acqus)"
    assert v.run_command("lb 2,5") == "lb = 2.5" and v.lb.value() == 2.5
    assert v.run_command("si 32k") == "si = 32k"
    assert "möglich" in v.run_command("si 3k") and "möglich" in v.run_command("wdw foo")
    assert v.run_command("wdw gm") == "wdw = GM"
    assert v.run_command("wdw em") == "wdw = EM"
    assert v.run_command("efp") == "efp aus FID verarbeitet und gephast"
    assert len(v.ds.spec.real) == 32768 and v.ds.spec.from_fid and v.lb.value() == 2.5
    assert v.run_command("pp") == "pp Peaks gepickt" and v.ds.peaks
    assert v.run_command("xyz").startswith("Unbekannt") and "efp" in v.run_command("help")


def test_kalibrierung_bleibt_nach_auswertung_und_neuem_signal():
    from pathlib import Path

    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(Path(__file__).parent / "data" / "ibuprofen_1h")
    v = w.views[0]
    v.evaluate()
    before = [m.nh for m in v.ds.mults]
    assert before == pytest.approx([2, 2, 1, 2, 1, 3, 6], abs=0.1)
    v.vb.mode = "mult"  # Signal von Hand dazu: die automatische H-Zuordnung bleibt
    v._range(1.58, 1.62)
    assert [m.nh for m in v.ds.mults if abs(m.center - 1.6) > 0.05] == before
    v.evaluate()  # von Hand gesetztes Multiplett bleibt mit seinen Grenzen (1.11.0)
    hand = [m for m in v.ds.mults if m.manual]
    assert len(hand) == 1 and (hand[0].lo, hand[0].hi) == pytest.approx((1.58, 1.62))
    assert "✎" in v.sig_table.item(v.ds.mults.index(hand[0]), 1).text()
    assert [m.nh for m in v.ds.mults if not m.manual] == pytest.approx(before, abs=0.1)
    v.ds.mults.remove(hand[0])
    v.evaluate()
    k = min(range(len(v.ds.mults)), key=lambda i: abs(v.ds.mults[i].center - 0.9))
    v._calibrate(v.ds.mults[k].integral, 12)  # absichtlich doppelt: alle folgen
    assert [m.nh for m in v.ds.mults] == pytest.approx([2 * x for x in before], abs=0.1)
    v.evaluate()  # neu auswerten: Kalibrierung gilt weiter, Integraltabelle = Signaltabelle
    nh = [m.nh for m in v.ds.mults]
    assert nh == pytest.approx([2 * x for x in before], abs=0.1)
    assert [float(v._int_text(r)) for *_, r in v.ds.integrals] == pytest.approx(nh, abs=0.02)
    assert [v.sig_table.item(r, 3).text() for r in range(v.sig_table.rowCount())] == [f"{x:.2f}" for x in nh]


def test_integralkurven_ueber_den_signalen():
    """Je sichtbarem Signal eine Integralkurve; die Stufenhöhe folgt der Fläche (CH3-Dublett 6 H > CH 1 H)."""
    import numpy as np
    import pyqtgraph as pg
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow
    from peakwerk.nmr.view import INT_C

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1200, 800)
    w.show()
    w.open_path(Path(__file__).parent / "data" / "ibuprofen_1h")
    v = w.views[0]
    v.evaluate()
    v._annotate()
    curves = [it for it in v._ann if isinstance(it, pg.PlotCurveItem) and it.opts["pen"].color().name() == INT_C
              and it.opts["pen"].widthF() == 1.3]
    assert len(curves) == len(v.ds.mults)
    rise = {round(float(np.mean(c.getData()[0])), 1): float(np.ptp(c.getData()[1])) for c in curves}
    assert rise[0.9] > 4 * rise[min(rise, key=lambda x: abs(x - 1.85))]


def test_seitenleisten_und_einheitliche_spektrumhoehe():
    """Alle Reiter außer NMR/Kristall: Spektrum gleich hoch; Seitenleisten links/rechts ein- und ausblendbar."""
    import pyqtgraph as pg
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow, settings

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    old = settings().value("ui/left", True, bool), settings().value("ui/right", True, bool)
    settings().setValue("ui/left", True)  # unabhängig davon, was im offenen Programm eingestellt ist
    settings().setValue("ui/right", True)
    w = MainWindow()
    w.resize(1500, 950)
    w.show()
    try:
        heights = set()
        for i, v in enumerate(w.views[1:13], 1):
            w.tabs.setCurrentIndex(i)
            QtWidgets.QApplication.processEvents()
            heights.add(max(p.height() for p in v.findChildren(pg.PlotWidget) if p.isVisible()))
        assert max(heights) - min(heights) <= 10, heights
        w.tabs.setCurrentIndex(11)
        v = w.views[11]
        width = v.plot.width()
        w.left_action.trigger()
        w.right_action.trigger()
        QtWidgets.QApplication.processEvents()
        assert not w.side.isVisible() and not w.right_button.isChecked() and w.left_open.isVisible()
        assert v.plot.width() > width + 400
        w.left_open.click()  # Leiste zu: Schalter in der Kopfzeile
        w.right_button.click()
        QtWidgets.QApplication.processEvents()
        assert w.side.isVisible() and not w.left_open.isVisible() and not w.right_button.isVisible()
        assert v.plot.width() == width
    finally:
        settings().setValue("ui/left", old[0])
        settings().setValue("ui/right", old[1])


def test_startseite(tmp_path):
    """Startseite: zuletzt Geöffnetes (absolut gemerkt) per Klick öffnen; auch eine Auswertung zu laden
    verlässt die Startseite."""
    import os

    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow, settings

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    settings().setValue("recent", [])
    w = MainWindow()
    w.show()
    cwd = os.getcwd()
    os.chdir(Path(__file__).parent)
    try:
        w.open_path(Path("data") / "ibuprofen_1h")  # relativ geöffnet
    finally:
        os.chdir(cwd)
    assert settings().value("recent", [], list)[0] == str((Path(__file__).parent / "data" / "ibuprofen_1h").resolve())
    w.show_start()
    assert w.pages.currentIndex() == 0 and w.start_list.count() == 1 and w.page_title.text() == "Start"
    w.start_list.itemClicked.emit(w.start_list.item(0))
    assert w.pages.currentIndex() == 1 and w.page_title.text() == "NMR"
    f = tmp_path / "a.aprog"
    w.session_path = f
    assert w.save()
    w.show_start()
    w.load(f)
    assert w.pages.currentIndex() == 1


def test_recovery_isolated_and_safe(tmp_path, monkeypatch):
    from peakwerk import session

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    folder = tmp_path / "Sicherungen"
    w.start_recovery(folder, offer=False)
    w._autosave()
    assert not folder.exists()
    original = tmp_path / "Original.aprog"
    assert w._save_to(original)
    old = original.read_bytes()
    w.sample["name"] = "Entwurf"
    w._autosave()
    backup = w._backup
    before = backup.read_bytes()
    with monkeypatch.context() as m:
        m.setattr(session, "save", lambda *args: pytest.fail("unverändert"))
        w._autosave()
        w.sample["name"] = "neu"
        m.setattr(session, "save", lambda *args: (_ for _ in ()).throw(OSError("voll")))
        w._autosave()
        assert "voll" in w.statusBar().currentMessage() and backup.read_bytes() == before
    other = MainWindow()
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *args: pytest.fail("aktive Sicherung"))
    other.start_recovery(folder, offer=True)
    w._timer.stop()
    w._backup_lock.unlock()  # Zurückgebliebene Datei wie nach einem Abbruch
    restored = MainWindow()
    buttons = QtWidgets.QMessageBox.StandardButton
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *args: buttons.Yes)
    restored.start_recovery(folder, offer=True)
    assert restored.sample["name"] == "Entwurf" and restored.changed()
    assert restored.session_path is None and backup.exists()
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *args: buttons.Cancel)
    assert not restored.close() and backup.exists()
    assert restored._save_to(tmp_path / "Kopie.aprog")
    assert not backup.exists() and original.read_bytes() == old
    restored.sample["name"] = "neuer Entwurf"
    restored._autosave()
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *args: buttons.Discard)
    assert restored.close() and not list(folder.glob("*.aprog"))


def test_portable_project(tmp_path):
    from peakwerk import session

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    w.open_path(DATA / "ibuprofen_13c")
    w.open_path(DATA / "ir" / "aceton.jdx")
    w.views[1].analyse()
    project = tmp_path / "Projekt"
    saved = session.export_project(w, project)
    assert str(DATA) not in saved.read_text(encoding="utf-8")
    with pytest.raises(FileExistsError):
        session.export_project(w, project)
    assert session.load(w, saved) == []
    assert len(w.views[0]._sample_sets()[1]) == 2
    assert w.views[1].res and w.views[1].path.is_relative_to(project)
    session.save(w, saved)
    import shutil
    copy = tmp_path / "Kopie"
    shutil.copytree(project, copy)
    assert session.load(w, copy / saved.name) == []
    assert all(d.spec.path.is_relative_to(copy) for d in w.views[0].sets)
    assert w.views[1].path.is_relative_to(copy)
    w.views[1].path = tmp_path / "fehlt.jdx"
    with pytest.raises(FileNotFoundError):
        session.export_project(w, tmp_path / "unvollständig")
    assert not (tmp_path / "unvollständig").exists()


def test_portable_project_keeps_reflections_and_comparison_runs(tmp_path):
    """Roadmap 1.7.0: Reflexe und gleichnamige Vergleichsläufe gehören in die Kopie."""
    from peakwerk import session

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    src = tmp_path / "quelle"
    runs = [src / name / "lauf.res" for name in ("a", "b")]
    res = DATA / "cif" / "benzol.res"
    for i, run in enumerate(runs):
        run.parent.mkdir(parents=True)
        run.write_text(res.read_text().replace("0.0389", f"0.03{i}9"))
    (src / "benzol.res").write_bytes(res.read_bytes())
    fcf = src / "struktur.fcf"
    fcf.write_text("data_x\nloop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_refln_F_squared_meas\n"
                   "_refln_F_calc\n_refln_phase_calc\n1 0 0 9 2 0\n0 1 0 16 3 0\n0 0 1 4 1 0\n")
    w = MainWindow()
    view = w.views[13]
    view.open_path(src / "benzol.res")
    view.maps.load(fcf)
    view.comparison.include(runs)
    view.comparison.runs.setCurrentIndex(1)
    view.maps.mode.setCurrentIndex(1)
    view.maps.axis.setCurrentIndex(2)
    view.maps.slider.setValue(1)
    before = view.state()
    project = tmp_path / "Projekt"
    saved = session.export_project(w, project)
    assert len(list((project / "Messdaten").rglob("lauf.res"))) == 2
    src.rename(tmp_path / "unerreichbar")
    assert session.load(w, saved) == []
    after = w.views[13].state()
    assert after["map_slice"] == before["map_slice"] == [1, 2, 1]
    assert after["comparison"]["selected"] == 1
    paths = [Path(after["path"]), Path(after["reflections"]), *map(Path, after["comparison"]["paths"])]
    assert all(p.is_relative_to(project) and p.is_file() for p in paths)
    assert "0.0319" in paths[-1].read_text()  # der zweite Lauf, nicht der gleichnamige erste
    assert str(tmp_path / "quelle") not in saved.read_text(encoding="utf-8")


def test_project_copy_overview_missing_sources(tmp_path, monkeypatch):
    """Roadmap 1.7.0 Schritt 3: fehlende Quellen neu zuordnen oder ausschließen, nie still kopieren."""
    from peakwerk import session
    import json

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    box = QtWidgets.QMessageBox
    src = tmp_path / "quelle"
    src.mkdir()
    res = DATA / "cif" / "benzol.res"
    runs = [src / f"lauf{i}.res" for i in range(3)]
    for run in runs:
        run.write_bytes(res.read_bytes())
    ir = src / "probe.jdx"
    ir.write_bytes((DATA / "ir" / "aceton.jdx").read_bytes())
    w = MainWindow()
    w.views[1].open_path(ir)
    w.views[13].open_path(runs[0])
    w.views[13].comparison.include(runs[1:])
    w.views[13].comparison.runs.setCurrentIndex(1)
    assert session.project_overview(w) == (4, sum(p.stat().st_size for p in [ir, *runs]), [])
    ir.unlink()
    runs[1].unlink()
    count, _, missing = session.project_overview(w)
    assert count == 2 and missing == [str(ir), str(runs[1])]
    with pytest.raises(FileNotFoundError):  # ohne Entscheidung keine Kopie
        session.export_project(w, tmp_path / "unvollständig")
    assert not (tmp_path / "unvollständig").exists()

    project = tmp_path / "Projekt"
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *a: (str(project), ""))
    monkeypatch.setattr(QtWidgets.QFileDialog, "getOpenFileName", lambda *a: (str(DATA / "ir" / "aceton.jdx"), ""))
    answers = iter([box.StandardButton.Cancel])
    monkeypatch.setattr(box, "question", lambda *a: next(answers))
    w.export_project()
    assert not project.exists()
    asked = []
    answers = iter([box.StandardButton.Yes, box.StandardButton.No, box.StandardButton.Ok])
    monkeypatch.setattr(box, "question", lambda *a: asked.append(a[2]) or next(answers))
    w.export_project()
    assert "3 Messdateien" in asked[-1] and str(runs[1]) in asked[-1]
    data = json.loads((project / "Auswertung.aprog").read_text(encoding="utf-8"))
    assert data["ir"]["path"].endswith("aceton.jdx")
    cmp = data["cif"]["comparison"]
    assert len(cmp["paths"]) == 1 and cmp["selected"] == 0 and cmp["paths"][0].endswith("lauf2.res")
    assert cmp["notes"] == ["", ""] and cmp["preferred"] is None


def test_old_project_copy_external_references(tmp_path, monkeypatch):
    """Roadmap 1.7.0 Schritt 4: Kopien bis 1.6.0 verweisen auf Reflexe und Läufe außerhalb des Projekts."""
    import json
    from peakwerk import session

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    box = QtWidgets.QMessageBox
    src = tmp_path / "quelle"
    src.mkdir()
    res = DATA / "cif" / "benzol.res"
    (src / "benzol.res").write_bytes(res.read_bytes())
    (src / "lauf.res").write_bytes(res.read_bytes())
    fcf = src / "struktur.fcf"
    fcf.write_text("data_x\nloop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_refln_F_squared_meas\n"
                   "_refln_F_calc\n_refln_phase_calc\n1 0 0 9 2 0\n0 1 0 16 3 0\n0 0 1 4 1 0\n")
    w = MainWindow()
    w.views[13].open_path(src / "benzol.res")
    w.views[13].maps.load(fcf)
    w.views[13].comparison.include([src / "lauf.res"])
    saved = session.export_project(w, tmp_path / "Projekt")
    data = json.loads(saved.read_text(encoding="utf-8"))
    data["cif"]["reflections"] = str(fcf)  # so speicherte 1.6.0
    data["cif"]["comparison"]["paths"] = [str(src / "lauf.res")]
    saved.write_text(json.dumps(data), encoding="utf-8")
    assert session.external_references(saved) == [str(fcf), str(src / "lauf.res")]
    errors = session.load(w, saved)
    assert len(errors) == 2 and all("außerhalb der Projektkopie" in e for e in errors)

    src.rename(tmp_path / "weg")  # zweiter Rechner: Originale fehlen, keine Karte aus fremder Quelle
    assert session.load(w, saved) and w.views[13].maps.grid is None
    ersatz = tmp_path / "ersatz.fcf"
    ersatz.write_bytes((tmp_path / "weg" / "struktur.fcf").read_bytes())
    monkeypatch.setattr(QtWidgets.QFileDialog, "getOpenFileName", lambda *a: (str(ersatz), ""))
    answers = iter([box.StandardButton.Yes, box.StandardButton.No])
    monkeypatch.setattr(box, "question", lambda *a: next(answers))
    w = MainWindow()  # ohne ungespeicherte Änderungen, sonst fragt das Fenster zuerst danach
    assert w.load(saved)
    assert w.views[13].maps.path == ersatz and w.views[13].maps.grid is not None
    assert w.views[13].comparison.runs.count() == 0

    data["cif"]["reflections"] = "Messdaten/../../fremd.fcf"
    saved.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(ValueError):
        session.load(w, saved, exclude=[str(src / "lauf.res")])


def test_session_change_isolated_and_failed_load_keeps_original(tmp_path, monkeypatch):
    from peakwerk import session

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    empty = tmp_path / "leer.aprog"
    session.save(w, empty)
    w.open_path(DATA / "ir" / "aceton.jdx")
    w.views[1].analyse()
    w.views[2].formula.setText("C3H6O")
    w.session_path = tmp_path / "probe.aprog"
    assert w.save()
    previous = w.session_path
    messages = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *args: messages.append(args[-1]))
    broken = tmp_path / "kaputt.aprog"
    broken.write_text('{"nmr": [], "uv": 123}')
    w.load(broken)
    assert messages and w.session_path == previous and w.views[1].res
    w.sample["name"] = "ungespeichert"
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *args: QtWidgets.QMessageBox.StandardButton.Cancel)
    w.load(empty)
    assert w.changed() and w.views[1].res and w.session_path == previous
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *args: QtWidgets.QMessageBox.StandardButton.Discard)
    w.load(empty)
    assert not w.views[1].path and not w.views[1].res and not w.views[2].formula.text()
    assert not w.changed() and w.session_path == empty
    monkeypatch.setattr(QtWidgets.QFileDialog, "getSaveFileName", lambda *args: (str(tmp_path / "new.aprog"), ""))
    monkeypatch.setattr(session, "save", lambda *args: (_ for _ in ()).throw(OSError("gesperrt")))
    assert not w.save_as() and w.session_path == empty and "gesperrt" in messages[-1]


def test_aenderung_in_jedem_reiter_und_fehlermeldung(tmp_path, monkeypatch):
    """Schließen fragt auch bei Änderungen außerhalb des NMR (hier: gemerkte Kristall-Messung); Fehler hinter
    Knöpfen erscheinen im Fenster statt nur in der (im Build fehlenden) Konsole."""
    from PySide6 import QtCore, QtWidgets

    from peakwerk import app as appmod
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.resize(1000, 700)
    w.show()
    assert not w.changed()
    w.open_path(Path(__file__).parent / "data" / "cif" / "sucrose.cif")
    w.session_path = tmp_path / "a.aprog"
    assert w.save() and not w.changed()
    v = w.views[13]
    pl = v.plot
    i, j = pl._bonds[0]
    for k in (i, j):
        pl._clicked(pl.box.mapViewToScene(QtCore.QPointF(pl._p[k, 0], pl._p[k, 1])))
    v.keep_measure()
    assert w.changed()
    shown = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "exec", lambda box: shown.append(box.text()))
    try:
        raise PermissionError("gesperrt")
    except PermissionError as e:
        appmod.show_error(type(e), e, e.__traceback__)
    assert shown and "gesperrt" in shown[0]


def test_strukturaufklaerung_kuerzel_im_messreihenfenster(monkeypatch):
    """Strg+Umschalt+K öffnet die Strukturaufklärung auch, wenn das Fenster „Messreihe“ aktiv ist."""
    from PySide6 import QtCore, QtTest

    from peakwerk import candidate_view

    opened = []
    monkeypatch.setattr(candidate_view.CandidateDialog, "exec", lambda self: opened.append(1) or 0)
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.show()
    series = w.series_dialog()
    series.activateWindow()
    series.setFocus()
    QtWidgets.QApplication.processEvents()
    QtTest.QTest.keyClick(series, QtCore.Qt.Key.Key_K,
                          QtCore.Qt.KeyboardModifier.ControlModifier | QtCore.Qt.KeyboardModifier.ShiftModifier)
    assert opened == [1]
    for key in (QtCore.Qt.Key.Key_Shift, QtCore.Qt.Key.Key_Control):  # sonst bleibt Umschalt für spätere Tests gedrückt
        QtTest.QTest.keyRelease(w, key)
    assert QtWidgets.QApplication.keyboardModifiers() == QtCore.Qt.KeyboardModifier.NoModifier
    series.close()
    series.deleteLater()
    w.hide()


def test_differenz_in_sitzung(tmp_path):
    import json

    import numpy as np

    from peakwerk import session

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA / "ibuprofen_1h")
    w.open_path(DATA / "ibuprofen_1h")
    v = w.views[0]
    v.sets[1].spec.ph0 = 30.0  # Quellen verschieden (und gespeichert), sonst wäre die Differenz null
    v.sets[1].spec.update()
    v.list.setCurrentRow(0)
    v.list.item(1).setSelected(True)
    v._difference()
    assert len(v.sets) == 3 and v.sets[2].spec.derived
    v.list.setCurrentRow(2)
    v.vb.mode = "integral"
    v._auto()
    v._range(1.0, 2.0)
    v.open_path(DATA / "ibuprofen_1h")  # hinter der Differenz geöffnet und gewählt
    assert v.list.currentRow() == 3 and session.to_dict(w, tmp_path)["current"] == 2  # Differenzen laden zuletzt
    w.views[0].sets.pop()
    v.list.takeItem(3)
    v.list.setCurrentRow(2)
    d = v.sets[2]
    f = tmp_path / "d.aprog"
    session.save(w, f)
    data = json.loads(f.read_text(encoding="utf-8"))
    assert len(data["nmr"]) == 2 and data["nmr_diff"][0]["a"] == 0 and data["nmr_diff"][0]["b"] == 1
    w2 = MainWindow()
    assert session.load(w2, f) == []
    d2 = w2.views[0].sets[2]
    assert d2.spec.derived and np.allclose(d2.spec.real, d.spec.real) and d2.integrals == d.integrals
    assert d2.diff[2] == d.diff[2] and len(d2.peaks) == len(d.peaks)
    # Quelle fehlt: Differenz weg, Hinweis, kein Absturz
    data["nmr"][1]["path"] = str(tmp_path / "fehlt")
    f2 = tmp_path / "e.aprog"
    f2.write_text(json.dumps(data), encoding="utf-8")
    w3 = MainWindow()
    errors = session.load(w3, f2)
    assert len(w3.views[0].sets) == 1 and any("Differenz weggelassen" in e for e in errors)
    # alte Sitzung ohne Feld
    del data["nmr_diff"]
    data["nmr"][1]["path"] = data["nmr"][0]["path"]
    f3 = tmp_path / "alt.aprog"
    f3.write_text(json.dumps(data), encoding="utf-8")
    w4 = MainWindow()
    assert session.load(w4, f3) == [] and len(w4.views[0].sets) == 2
