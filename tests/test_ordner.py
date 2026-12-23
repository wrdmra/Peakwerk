"""W4: Ordner durchsuchen, öffnen und beobachten."""
import os
import shutil
import threading
import time
from pathlib import Path

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from peakwerk import ordner  # noqa: E402

DATA = Path(__file__).parent / "data"


def mixed(root: Path) -> Path:
    """Gemischter Probenordner aus Kopien der Testdaten, mit Umlauten und Leerzeichen."""
    probe = root / "Probe Müller 7"
    shutil.copytree(DATA / "ibuprofen_1h", probe / "NMR" / "10")
    shutil.copytree(DATA / "ibuprofen_13c", probe / "NMR" / "11")
    for folder, sub in (("ir", "IR Spektren"), ("ms", "MS"), ("cv", "CV"), ("epr", "EPR"), ("cif", "Kristall"),
                        ("xrd", "XRD"), ("mol", "Struktur")):
        if (DATA / folder).is_dir():
            shutil.copytree(DATA / folder, probe / sub)
    return probe


def snapshot(root: Path) -> dict:
    return {p: (p.stat().st_mtime_ns, p.read_bytes() if p.is_file() else b"") for p in root.rglob("*")}


def test_gemischter_ordner(tmp_path):
    probe = mixed(tmp_path)
    before = snapshot(probe)
    result = ordner.scan(probe)
    found = {f.path.relative_to(probe).as_posix(): f for f in result.funde}
    assert found["NMR"].method == "nmr" and found["NMR"].experiments == 2  # beide Experimente, ein Eintrag
    assert not any("acqus" in name or name.endswith("/fid") for name in found)
    assert found["IR Spektren/aceton.jdx"].method == "ir"
    assert found["Kristall/sucrose.cif"].method == "cif"
    methods = {f.method for f in result.funde if f.sure}
    assert {"nmr", "ir", "ms", "cif", "epr", "cv"} <= methods
    assert not any(f.path.suffix == ".par" for f in result.funde)  # Begleitdatei
    assert not ordner.only_nmr(result)
    assert snapshot(probe) == before


def test_reiner_bruker_ordner(tmp_path):
    shutil.copytree(DATA / "ibuprofen_1h", tmp_path / "p" / "1")
    shutil.copytree(DATA / "ibuprofen_13c", tmp_path / "p" / "2")
    (tmp_path / "p" / "notizen.txt").write_text("Probe aus Ansatz 3\n", encoding="utf-8")
    assert ordner.only_nmr(ordner.scan(tmp_path / "p"))


def test_leer_gesperrt_sitzung_versteckt_tiefe_grenze(tmp_path):
    (tmp_path / "leer.jdx").write_bytes(b"")
    shutil.copy(DATA / "ir" / "aceton.jdx", tmp_path / "gesperrt.jdx")
    shutil.copy(DATA / "ir" / "aceton.jdx", tmp_path / ".versteckt.jdx")
    (tmp_path / "Auswertung.aprog").write_text("{}", encoding="utf-8")
    (tmp_path / "20260101-101010-{12345678-1234-1234-1234-123456789012}.aprog").write_text("{}", encoding="utf-8")
    deep = tmp_path / "1" / "2" / "3" / "4" / "5"
    deep.mkdir(parents=True)
    shutil.copy(DATA / "ir" / "aceton.jdx", deep / "zutief.jdx")
    shutil.copy(DATA / "ir" / "aceton.jdx", deep.parent / "noch.jdx")
    handle = None
    if os.name == "nt":
        import msvcrt

        handle = open(tmp_path / "gesperrt.jdx", "r+b")
        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1000)
    try:
        result = ordner.scan(tmp_path)
    finally:
        if handle:
            handle.close()
    names = {f.path.name: f for f in result.funde}
    skipped = {p.name: r for p, r in result.skipped}
    assert skipped["leer.jdx"] == ordner.R_EMPTY
    if handle:
        assert skipped["gesperrt.jdx"] == ordner.R_LOCKED
    assert set(names) - {"gesperrt.jdx"} == {"Auswertung.aprog", "noch.jdx"}
    assert names["Auswertung.aprog"].method == "session" and result.too_deep
    assert ordner.scan(tmp_path, max_files=1).truncated


def test_verknuepfung_wird_nicht_verfolgt(tmp_path):
    target = tmp_path / "ziel"
    target.mkdir()
    shutil.copy(DATA / "ir" / "aceton.jdx", target / "a.jdx")
    root = tmp_path / "wurzel"
    root.mkdir()
    if os.name != "nt":
        (root / "link").symlink_to(target, target_is_directory=True)
    else:
        import _winapi

        _winapi.CreateJunction(str(target), str(root / "link"))
    assert not ordner.scan(root).funde


def test_cloud_datei_wird_nicht_gelesen(tmp_path, monkeypatch):
    path = tmp_path / "a.jdx"
    path.write_text("x", encoding="utf-8")
    monkeypatch.setattr("builtins.open", lambda *a, **k: pytest.fail("Inhalt gelesen"))
    fund = ordner.classify(ordner.Entry(path, 1, 0, 0x400000), ordner.Result())
    assert not fund.sure and fund.reason == ordner.R_CLOUD


def test_tabellen(tmp_path):
    (tmp_path / "uv.csv").write_text("Wavelength (nm),Abs\n" + "".join(f"{x},0.5\n" for x in range(200, 800, 2)),
                                     encoding="utf-8")
    (tmp_path / "zahlen.csv").write_text("".join(f"{x},0.5\n" for x in range(200, 800, 2)), encoding="utf-8")
    (tmp_path / "text.csv").write_text("Name;Kommentar\nA;gut\n", encoding="utf-8")
    found = {f.path.name: f for f in ordner.scan(tmp_path).funde}
    assert found["uv.csv"].method == "uv" and found["uv.csv"].sure
    assert not found["zahlen.csv"].sure and found["zahlen.csv"].reason == ordner.R_RANGE
    assert found["text.csv"].method is None and found["text.csv"].reason == ordner.R_NOTABLE


def test_abbrechen(tmp_path):
    (tmp_path / "a.jdx").write_text("x", encoding="utf-8")
    cancel = threading.Event()
    cancel.set()
    assert ordner.scan(tmp_path, cancel).cancelled


def test_beobachten_wartet_auf_fertige_datei(tmp_path):
    shutil.copy(DATA / "ir" / "aceton.jdx", tmp_path / "alt.jdx")
    watch = ordner.Watch(tmp_path, gap=3)
    assert watch.poll(now=0) == []
    data = (DATA / "ir" / "aceton.jdx").read_bytes()
    new = tmp_path / "neu.jdx"
    new.write_bytes(data[:100])
    assert watch.poll(now=10) == []
    new.write_bytes(data[:500])  # wächst
    assert watch.poll(now=14) == []
    new.write_bytes(data)
    assert watch.poll(now=18) == []
    assert watch.poll(now=19) == []  # Abstand noch zu klein
    assert [f.path.name for f in watch.poll(now=22)] == ["neu.jdx"]
    assert watch.poll(now=30) == []  # nur einmal melden
    exp = tmp_path / "5"
    exp.mkdir()
    shutil.copy(DATA / "ibuprofen_1h" / "acqus", exp / "acqus")
    assert watch.poll(now=40) == [] and watch.poll(now=50) == []  # noch ohne fid
    shutil.copy(DATA / "ibuprofen_1h" / "fid", exp / "fid")
    watch.poll(now=60)
    assert [f.method for f in watch.poll(now=70)] == ["nmr"]


# ------------------------------------------------------------------ Oberfläche

@pytest.fixture
def window():
    from PySide6 import QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    w = MainWindow()
    yield w
    from peakwerk import ordner_view

    ordner_view.stop(w)
    w.deleteLater()
    app.processEvents()


@pytest.mark.slow
def test_reiner_nmr_ordner_oeffnet_ohne_rueckfrage(window, tmp_path, monkeypatch):
    from peakwerk import ordner_view

    monkeypatch.setattr(ordner_view.FolderDialog, "exec", lambda self: pytest.fail("Rückfrage"))
    shutil.copytree(DATA / "ibuprofen_1h", tmp_path / "p" / "1")
    assert window.open_path(tmp_path / "p")
    assert window.views[0].ds is not None


@pytest.mark.slow
def test_nmr_ordner_oeffnet_alle_spektren(window, tmp_path, monkeypatch):
    """Mehrere Proben in Unterordnern, dazu Notizen und ein IR-Spektrum: alle NMR-Spektren ohne Auswahlfeld."""
    from PySide6 import QtWidgets

    from peakwerk import ordner_view
    from peakwerk.app import NmrView

    root = tmp_path / "Messungen"
    for probe in ("A1", "A2", "Gruppe/B1"):  # verschieden tief
        for name, nr in (("ibuprofen_1h", "1"), ("ibuprofen_13c", "10"), ("ibuprofen_13c", "2")):
            shutil.copytree(DATA / name, root / probe / nr)
    (root / "Tabelle.csv").write_text("".join(f"{x},0.5\n" for x in range(200, 800, 2)), encoding="utf-8")
    view = window.views[0]
    expected = [f"{p} / {n}" for p in ("A1", "A2", "B1") for n in (1, 2, 10)]

    refuse = lambda self: pytest.fail("Auswahlfeld")  # noqa: E731
    monkeypatch.setattr(ordner_view.FolderDialog, "exec", refuse)
    assert window.open_path(root)  # Startseite, nur eine geratene Tabelle daneben
    assert [d.name.split("–")[0].strip() for d in view.sets] == expected and view.list.currentRow() == 0
    assert window.statusBar().currentMessage()  # die Tabelle wird genannt

    shutil.copytree(DATA / "ir", root / "IR")
    window._show(NmrView)
    assert window.open_path(root)  # gemischt, aber im NMR-Reiter
    assert len(view.sets) == 18 and view.list.currentRow() == 9
    monkeypatch.setattr(QtWidgets.QFileDialog, "getExistingDirectory", lambda *a, **k: str(root))
    view.open_dialog()
    assert len(view.sets) == 27

    def accept(dialog):  # von der Startseite: Fundliste, alle Proben schon angehakt
        rows = [i for i, m in enumerate(dialog.methods) if m == "nmr"]
        assert len(rows) == 3 and all(dialog.on[i] for i in rows)
        top = next(t for t, m, _ in dialog.tops if m == "nmr")
        top.setCheckState(0, ordner_view.QtCore.Qt.CheckState.Unchecked)
        assert not any(dialog.on[i] for i in rows)
        top.setCheckState(0, ordner_view.QtCore.Qt.CheckState.Checked)
        assert all(dialog.on[i] for i in rows)
        for i, m in enumerate(dialog.methods):
            dialog.on[i] = m == "nmr"
        return QtWidgets.QDialog.DialogCode.Accepted

    monkeypatch.setattr(ordner_view.FolderDialog, "exec", accept)
    window.pages.setCurrentIndex(0)
    assert window.open_path(root)
    assert len(view.sets) == 36


@pytest.mark.slow
def test_fundliste_und_oeffnen(window, tmp_path, monkeypatch):
    from PySide6 import QtCore, QtWidgets

    from peakwerk import ordner_view

    probe = mixed(tmp_path)
    shutil.copy(DATA / "ir" / "toluol.jdx", probe / "toluol.jdx")
    before = snapshot(probe)
    seen = {}

    def accept(dialog):
        seen["chosen"] = dialog.chosen()
        methods = [m for _, m in seen["chosen"]]
        assert methods.count("ir") >= 2 and methods.count("cif") == 1  # IR wird verglichen, CIF nur eine
        ticked = next(i for i, f in enumerate(dialog.funde) if dialog.on[i] and f.method == "cif")
        other = next(i for i, m in enumerate(dialog.methods) if m == "cif" and not dialog.on[i])
        dialog._check(other, True)
        assert dialog.on[other] and not dialog.on[ticked]
        dialog.rows[other].setSelected(True)
        assert dialog.method_box.currentData() == "cif"
        dialog._assign(None)
        assert not dialog.on[other] and dialog.methods[other] is None
        dialog.rows[ticked].setCheckState(0, QtCore.Qt.CheckState.Checked)  # wie ein Klick aufs Häkchen
        assert dialog.on[ticked]
        return QtWidgets.QDialog.DialogCode.Accepted

    monkeypatch.setattr(ordner_view.FolderDialog, "exec", accept)
    monkeypatch.setattr(QtWidgets.QMessageBox, "exec", lambda self: QtWidgets.QMessageBox.StandardButton.No)
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a, **k: pytest.fail(str(a[1:])))
    window.pages.setCurrentIndex(0)  # von der Startseite; im NMR-Reiter öffnen nur die NMR-Spektren
    assert window.open_path(probe)
    assert len(window.vergleich["ir"]["samples"]) >= 2
    assert window.views[0].ds is not None
    assert snapshot(probe) == before
    assert QtCore.QCoreApplication.instance()


@pytest.mark.slow
def test_grosser_ordner_blockiert_nicht(window, tmp_path, monkeypatch):
    from PySide6 import QtCore, QtWidgets

    from peakwerk import ordner_view

    text = (DATA / "ir" / "aceton.jdx").read_bytes()
    for i in range(5000):
        folder = tmp_path / f"Ordner {i // 250}"
        folder.mkdir(exist_ok=True)
        (folder / f"s{i}.jdx").write_bytes(text)
    done = []
    monkeypatch.setattr(ordner_view.FolderDialog, "exec", lambda self: done.append(len(self.funde)) or 0)
    monkeypatch.setattr(ordner_view, "WAIT_MS", 0)  # immer der Weg im Hintergrund, auch auf schnellen Rechnern
    ticks = []
    timer = QtCore.QTimer()
    timer.timeout.connect(lambda: ticks.append(time.monotonic()))
    timer.start(50)
    start = time.monotonic()
    assert window.open_path(tmp_path)
    returned = time.monotonic() - start
    while not done and time.monotonic() - start < 120:
        QtWidgets.QApplication.processEvents(QtCore.QEventLoop.ProcessEventsFlag.AllEvents, 50)
    total = time.monotonic() - start
    gap = max((b - a for a, b in zip(ticks, ticks[1:])), default=0.0)
    print(f"\n5000 Dateien: {total:.1f} s, Rückkehr nach {returned:.2f} s, größte Pause {gap:.2f} s")
    assert done == [5000] and returned < 2 and gap < 2


@pytest.mark.slow
def test_beobachten_meldet_und_oeffnet_nicht_selbst(window, tmp_path, monkeypatch):
    from PySide6 import QtCore, QtWidgets

    from peakwerk import ordner_view

    watcher = window._watcher = ordner_view.Watcher(window, tmp_path)
    watcher.watch.gap = 0.1

    def pump(until, limit=15.0):
        end = time.monotonic() + limit
        while not until() and time.monotonic() < end:
            QtWidgets.QApplication.processEvents(QtCore.QEventLoop.ProcessEventsFlag.AllEvents, 50)
        assert until()

    pump(lambda: watcher.watch.known is not None)
    shutil.copy(DATA / "ir" / "aceton.jdx", tmp_path / "neu.jdx")
    watcher.poll()
    pump(lambda: bool(watcher.new))
    ir = window._show(window.views[1].__class__)
    assert ir.path is None  # nichts ungefragt geöffnet
    watcher.open_new()
    assert ir.path == tmp_path / "neu.jdx"
    ordner_view.stop(window)
    assert window._watcher is None


def test_protokoll_ist_keine_messung(tmp_path):
    """SHELX-Bericht: „Wavelength“ und „Absorption“ im Text machen noch kein UV/Vis-Spektrum."""
    lines = ["Crystal data and structure refinement for test.", "", "      Temperature                       100(2) K", "",
             "      Wavelength                        0.71073 A", "",
             "      Absorption coefficient            1.234 mm^-1", "",
             "      Crystal size                      0.090 x 0.040 x 0.040 mm", "",
             "      Theta range for data collection   2.204 to 27.494 deg.", "",
             "      Limiting indices                  -23<=h<=23, -9<=k<=9, -30<=l<=30", ""]
    (tmp_path / "bericht.txt").write_text("\n".join(lines * 3), encoding="utf-8")
    assert [(f.method, f.sure) for f in ordner.scan(tmp_path).funde] == [(None, False)]
