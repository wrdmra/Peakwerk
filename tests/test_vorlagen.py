"""Z1 „Auswerten wie zuletzt“: Übertragen ergibt Zahl für Zahl dasselbe wie das Einstellen von Hand."""
import json
import os
import shutil
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from peakwerk import session, vorlagen, vorlagen_view  # noqa: E402

DATA = Path(__file__).parent / "data"
INDEX = {key: i for i, key in session.KEYS.items()}
EXAMPLE = Path(__file__).parent.parent / "peakwerk" / "beispiel" / "Messdaten"


@pytest.fixture(autouse=True)
def ablage(tmp_path, monkeypatch):
    monkeypatch.setattr(vorlagen, "storage_path", lambda: tmp_path / "ablage" / "vorlagen.json")
    from peakwerk import tabelle_view

    monkeypatch.setattr(tabelle_view, "open_table", lambda *a: None)  # sonst wartet der Spaltendialog
    for name in ("information", "warning"):
        monkeypatch.setattr(QtWidgets.QMessageBox, name, staticmethod(lambda *a, **k: None))
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _peaks(x, centers, width):
    return sum(h * np.exp(-(((x - c) / width) ** 2)) for c, h in centers)


def _table(path, x, y, head="x,y"):
    path.write_text(head + "\n" + "\n".join(f"{a:.6g},{b:.6g}" for a, b in zip(x, y)), encoding="utf-8")
    return path


def _file(method, folder, name="probe"):
    folder.mkdir(parents=True, exist_ok=True)
    out = folder / f"{name}_{method}.csv"
    rng = np.random.default_rng(1)
    if method == "nmr":
        return DATA / "ibuprofen_1h"
    if method == "ir":
        return shutil.copy2(DATA / "ir" / "ethanol.jdx", folder / f"{name}.jdx") and folder / f"{name}.jdx"
    if method == "ms":
        return shutil.copy2(DATA / "ms" / "ethylbenzene_ei.jdx", folder / f"{name}.jdx") and folder / f"{name}.jdx"
    if method == "xrd":
        return DATA / "xrd" / "XRD-918-16_10.xrdml"
    if method == "cv":
        return DATA / "cv" / "gamry_cv.dta"
    if method == "epr":
        return EXAMPLE / "4" / "EPR_CuSO4" / "CuSO4_001.par"
    if method == "cif":
        return DATA / "cif" / "test.cif"
    if method == "uv":
        x = np.arange(200, 700.1, 1.0)
        return _table(out, x, _peaks(x, [(260, 0.8), (340, 0.3), (500, 0.1)], 20) + 0.02, "Wavelength (nm),Abs")
    if method == "chrom":
        x = np.arange(0, 10, 0.01)
        return _table(out, x, _peaks(x, [(0.5, 30), (3, 100), (5, 8), (9, 40)], 0.08) + rng.normal(0, 0.05, len(x)),
                      "Time (min),Signal (mAU)")
    if method == "thermal":
        x = np.arange(30, 800, 1.0)
        return _table(out, x, 100 - 20 / (1 + np.exp(-(x - 200) / 8)) - 30 / (1 + np.exp(-(x - 500) / 12)),
                      "Temperature (C),Mass (%)")
    if method == "pl":
        x = np.arange(320, 700.1, 1.0)
        return _table(out, x, _peaks(x, [(400, 900), (520, 250)], 25) + 2, "Wavelength (nm),Intensity")
    if method == "raman":
        x = np.arange(100, 3200.1, 2.0)
        return _table(out, x, _peaks(x, [(300, 200), (1000, 900), (1600, 120)], 12) + rng.normal(0, 1, len(x)) + 50,
                      "Raman shift (cm-1),Intensity")
    if method == "cd":
        x = np.arange(190, 400.1, 1.0)
        return _table(out, x, _peaks(x, [(210, 12), (260, -8), (330, 1.5)], 12), "Wavelength (nm),CD (mdeg)")
    if method == "decay":
        x = np.arange(0, 100, 0.2)
        return _table(out, x, np.round(1000 * np.exp(-x / 8) + 200 * np.exp(-x / 30) + 3), "Time (ns),Counts")
    if method == "dls":
        tau = np.logspace(-6, 0, 80)
        d = np.logspace(0, 4, 60)
        dist = np.exp(-((np.log10(d) - 2) / 0.15) ** 2)
        rows = ["Size Classes (d.nm),Intensity (Percent),Correlation Delay Times (µs),Correlation Data"]
        for i, t in enumerate(tau):
            a = f"{d[i]:.4f},{dist[i]:.6f}" if i < len(d) else ","
            rows.append(f"{a},{t * 1e6:.6g},{0.9 * np.exp(-2 * 4000 * t):.6g}")
        out.write_text("\n".join(rows), encoding="utf-8")
        return out
    raise KeyError(method)


def _set(v, **values):
    for name, value in values.items():
        w = getattr(v, name)
        if isinstance(value, bool):
            w.setChecked(value)
        elif isinstance(value, str):
            w.setText(value)
        else:
            w.setValue(value)


HAND = {
    "ir": dict(prom=0.2, base=True),
    "ms": dict(tol=12.0, elements="CHNOS"),
    "uv": dict(lo=300.0, rel=0.2, d=0.5),
    "chrom": dict(t_from=1.0, t_to=8.0, min_pct=1.0, snr=20.0),
    "thermal": dict(min_loss=25.0, rel=0.2),
    "xrd": dict(min_rel=8.0, instr=0.05, k=1.0),
    "pl": dict(lo=450.0, rel=0.3),
    "cv": dict(rel=0.3, area=0.07),
    "decay": dict(n=2, lo=5.0, hi=80.0),
    "epr": dict(rel=0.3),
    "raman": dict(lo=500.0, rel=0.3, width=100.0),
    "cd": dict(d=0.5, lo=230.0, rel=0.3),
    "cif": dict(grow=True, show_h=False, show_poly=True),
    "dls": dict(t=30.0, eta=1.1, theta=90.0),
}


def _window(method, path):
    from peakwerk.app import MainWindow

    w = MainWindow()
    i = INDEX[method]
    w.tabs.setCurrentIndex(i)
    w.views[i].open_path(path)
    w.history.commit()
    return w, w.views[i]


def _result(v):
    tables = [[[t.item(r, c).text() if t.item(r, c) else "" for c in range(t.columnCount())]
               for r in range(t.rowCount())] for t in v.findChildren(QtWidgets.QTableWidget)]
    metrics = v.metrics.text() if hasattr(v, "metrics") else ""
    state = {k: x for k, x in v.state().items() if k != "path"}
    return state, tables, metrics


def _by_hand(w, v, method):
    _set(v, **HAND[method])
    if hasattr(v, "analyse"):
        v.analyse()
    w.history.commit()


@pytest.mark.parametrize("method", sorted(HAND))
def test_uebertragen_wie_von_hand(method, tmp_path):
    path = _file(method, tmp_path)
    w1, v1 = _window(method, path)
    before = _result(v1)
    _by_hand(w1, v1, method)
    hand = _result(v1)
    assert hand != before, "die Handeinstellung muss etwas ändern, sonst prüft der Test nichts"
    settings = vorlagen_view.current(w1, INDEX[method])

    w2, v2 = _window(method, path)
    notes = vorlagen_view.apply(w2, INDEX[method], settings)
    assert all("aus Vorlage" in n for n in notes), notes  # nur die Hinweise auf übernommene Messparameter
    assert _result(v2) == hand
    stack = w2.history.stack(str(INDEX[method]))
    assert stack.can_undo
    w2.history.step(name=str(INDEX[method]))
    assert not stack.can_undo  # genau ein Schritt
    assert _result(v2) == before


def test_nmr_wie_von_hand_und_auf_mehrere(tmp_path):
    second = tmp_path / "zweite" / "1"
    shutil.copytree(DATA / "ibuprofen_1h", second)
    regions = [(7.0, 7.3), (1.0, 1.6)]
    w1, v1 = _window("nmr", DATA / "ibuprofen_1h")
    v1.bl.setChecked(not v1.ds.spec.baseline)
    v1._baseline(v1.bl.isChecked())
    v1._auto_integrals(regions)
    hand = [[r[0], r[1], r[2]] for r in v1.ds.integrals], v1.ds.int_ref, v1.ds.spec.baseline
    settings = vorlagen_view.current(w1, 0)

    w2, v2 = _window("nmr", DATA / "ibuprofen_1h")
    v2.open_path(second)
    w2.history.commit()
    v2.list.setCurrentRow(0)
    v2.list.selectAll()
    assert len(vorlagen_view._marked(v2)) == 2
    old = [(d.integrals, d.spec.baseline) for d in v2.sets]
    assert vorlagen_view.apply(w2, 0, settings) == []
    for d in v2.sets:
        assert ([list(r) for r in d.integrals], d.int_ref, d.spec.baseline) == hand
    w2.history.step(name="0")
    assert [(d.integrals, d.spec.baseline) for d in v2.sets] == old
    assert not w2.history.stack("0").can_undo


def test_keine_einwaage_namen_ergebnisse(tmp_path):
    w, v = _window("uv", _file("uv", tmp_path, "Geheimprobe"))
    v.formula.setText("C10H8")
    v.conc.setValue(12.5)
    v.conc_m.setValue(4.2)
    v.analyse()
    saved = json.dumps(vorlagen_view.current(w, INDEX["uv"]))
    for word in ("Geheimprobe", "C10H8", "12.5", "4.2", "path", "calibration", "formula", "conc"):
        assert word not in saved
    w, v = _window("thermal", _file("thermal", tmp_path, "Geheimprobe"))
    v.mass.setValue(7.7)
    assert "mass" not in vorlagen_view.current(w, INDEX["thermal"])
    w, v = _window("chrom", _file("chrom", tmp_path, "Geheimprobe"))
    v.dilution.setValue(3.0)
    v.conditions.setText("Geheimprobe")
    got = vorlagen_view.current(w, INDEX["chrom"])
    assert not {"dilution", "istd_conc", "quant", "conditions", "detector", "path", "overlays"} & set(got)


def test_bereich_ausserhalb_wird_gemeldet_und_nicht_angewendet(tmp_path):
    w, v = _window("chrom", _file("chrom", tmp_path))
    problems = vorlagen_view.apply(w, INDEX["chrom"], {"t_from": 2.0, "t_to": 30.0})
    assert len(problems) == 1 and "30" in problems[0]
    assert v.t_from.value() == 2.0 and v.t_to.value() == 0.0
    state, _ = vorlagen.merge("decay", {"unit": "ns", "lo": 0.0, "hi": 50.0}, {"unit": "µs", "lo": 1.0}, (0, 100), file={"unit": "ns"})
    assert state == {"unit": "ns", "lo": 0.0, "hi": 50.0}  # Datei nennt ns: auch die µs-Grenzen nicht
    keep, lost = vorlagen.regions_inside([[1, 2], [20, 21]], (0, 12))
    assert keep == [[1, 2]] and len(lost) == 1


def test_wie_vorige_und_vorgabe(tmp_path):
    from peakwerk.app import MainWindow

    a, b, c = (_file("uv", tmp_path, n) for n in "abc")
    w = MainWindow()
    w._show(type(w.views[INDEX["uv"]]))  # Spektrentabellen öffnet der Reiter, der vorn ist
    w.open_path(a)
    v = w.views[INDEX["uv"]]
    v.lo.setValue(300.0)
    w.history.commit()
    w.open_path(b)
    v.lo.setValue(200.0)
    w.history.commit()
    w._vorlage_zuletzt["uv"]["lo"] = 300.0  # ohne Umschalten behält der Reiter seine Felder
    vorlagen_view.wie_vorige(w)
    assert v.lo.value() == 300.0
    vorlagen.save("uv", "hoch", {"lo": 420.0})
    vorlagen.set_default("uv", "hoch")
    w.open_path(c)
    assert v.lo.value() == 420.0
    w.history.step(name=str(INDEX["uv"]))
    assert v.lo.value() != 420.0
    vorlagen.set_default("uv", None)
    v.lo.setValue(210.0)
    w.open_path(a)
    assert v.lo.value() == 210.0


def test_vorgabe_aendert_geladene_sitzung_nicht(tmp_path):
    from peakwerk.app import MainWindow

    w = MainWindow()
    w._show(type(w.views[INDEX["uv"]]))
    w.open_path(_file("uv", tmp_path))
    v = w.views[INDEX["uv"]]
    v.lo.setValue(280.0)
    session.save(w, tmp_path / "alt.aprog")
    vorlagen.save("uv", "hoch", {"lo": 420.0})
    vorlagen.set_default("uv", "hoch")
    w2 = MainWindow()
    assert w2.load(tmp_path / "alt.aprog")
    w2.history.commit()
    assert w2.views[INDEX["uv"]].lo.value() == 280.0


def test_kaputte_vorlagendatei(tmp_path):
    from peakwerk.app import MainWindow

    path = vorlagen.storage_path()
    path.parent.mkdir(parents=True)
    path.write_text("{kaputt", encoding="utf-8")
    w = MainWindow()
    w.open_path(_file("uv", tmp_path))
    assert vorlagen.names("uv") == [] and vorlagen.default("uv") is None
    with pytest.raises(ValueError):
        vorlagen.save("uv", "neu", {})
    assert path.read_text(encoding="utf-8") == "{kaputt"


def test_fenster_und_messreihe(tmp_path, monkeypatch):
    w, v = _window("uv", _file("uv", tmp_path))
    v.lo.setValue(300.0)
    d = vorlagen_view.VorlagenDialog(w)
    monkeypatch.setattr(QtWidgets.QInputDialog, "getText", staticmethod(lambda *a, **k: ("Lang", True)))
    d.save()
    assert vorlagen.names("uv") == ["Lang"] and d.name() == "Lang"
    d.standard.setChecked(True)
    d.set_default(True)
    assert vorlagen.default("uv")["lo"] == 300.0
    monkeypatch.setattr(QtWidgets.QInputDialog, "getText", staticmethod(lambda *a, **k: ("Kurz", True)))
    d.rename()
    assert vorlagen.names("uv") == ["Kurz"] and vorlagen.default("uv")["lo"] == 300.0
    v.lo.setValue(220.0)
    d.apply()
    assert v.lo.value() == 300.0
    w.series_dialog()
    w._series.saved_template(choice="UV/Vis: Kurz")
    assert w.series["template"]["uv"]["lo"] == 300.0
    monkeypatch.setattr(QtWidgets.QMessageBox, "question",
                        staticmethod(lambda *a, **k: QtWidgets.QMessageBox.StandardButton.Yes))
    d.delete()
    assert vorlagen.names("uv") == [] and vorlagen.default("uv") is None


# ------------------------------------------------------------------ Messparameter: die Datei gewinnt

def _xy(path, x, y, head=""):
    path.write_text(head + "".join(f"{a:.6g},{b:.6g}\n" for a, b in zip(x, y)), encoding="utf-8")
    return path


def _raman(path, head=""):
    x = np.arange(100, 3200.1, 2.0)
    return _xy(path, x, _peaks(x, [(1000, 900)], 12) + 50, head + "Raman shift (cm-1),Intensity\n")


def test_raman_laser(tmp_path):
    w, v = _window("raman", _raman(tmp_path / "mit.csv", "Laser: 785 nm\n"))
    old = v.laser.currentText()
    notes = vorlagen_view.apply(w, INDEX["raman"], {"laser": "633"})
    assert v.laser.currentText() == old and "Datei 785 nm, Vorlage 633 nm" in notes[0], notes
    w, v = _window("raman", _raman(tmp_path / "ohne.csv"))
    notes = vorlagen_view.apply(w, INDEX["raman"], {"laser": "633"})
    assert v.laser.currentText() == "633" and notes == ["Laser aus Vorlage: 633 nm"]


def test_xrd_anode_und_geraetebreite(tmp_path):
    w, v = _window("xrd", DATA / "xrd" / "XRD-918-16_10.xrdml")
    own = v.anode.currentText()
    other = "Co Kα" if own != "Co Kα" else "Cu Kα"
    notes = vorlagen_view.apply(w, INDEX["xrd"], {"anode": other, "instr": 0.07})
    assert v.anode.currentText() == own and any("Datei behalten" in n for n in notes), notes
    assert v.instr.value() == 0.07 and "Gerätebreite aus Vorlage: 0.07 °" in notes  # steht in keiner Datei
    x = np.arange(10, 80, 0.05)
    w, v = _window("xrd", _xy(tmp_path / "ohne.xy", x, _peaks(x, [(26.6, 1000), (50, 300)], 0.1) + 5))
    notes = vorlagen_view.apply(w, INDEX["xrd"], {"anode": "Co Kα"})
    assert v.anode.currentText() == "Co Kα" and notes == ["Anode aus Vorlage: Co Kα"]


def test_decay_und_cd_einheit(tmp_path):
    t = np.arange(0, 100, 0.2)
    counts = np.round(1000 * np.exp(-t / 8) + 3)
    w, v = _window("decay", _xy(tmp_path / "mit.csv", t, counts, "Time (ns),Counts\n"))
    old = (v.unit.currentText(), v.lo.value(), v.hi.value())
    notes = vorlagen_view.apply(w, INDEX["decay"], {"unit": "µs", "lo": 5.0, "hi": 50.0})
    assert (v.unit.currentText(), v.lo.value(), v.hi.value()) == old and "Datei ns, Vorlage µs" in notes[0]
    w, v = _window("decay", _xy(tmp_path / "ohne.csv", t, counts, "x,y\n"))
    notes = vorlagen_view.apply(w, INDEX["decay"], {"unit": "µs", "lo": 5.0, "hi": 50.0})
    assert v.unit.currentText() == "µs" and v.lo.value() == 5.0 and "Zeiteinheit aus Vorlage: µs" in notes

    x = np.arange(190, 400.1, 1.0)
    y = _peaks(x, [(210, 12), (260, -8)], 12)
    w, v = _window("cd", _xy(tmp_path / "cd_mit.csv", x, y, "Wavelength (nm),CD (mdeg)\n"))
    notes = vorlagen_view.apply(w, INDEX["cd"], {"unit": "ΔA"})
    assert v.unit.currentText() == "mdeg" and "Datei mdeg, Vorlage ΔA" in notes[0]
    w, v = _window("cd", _xy(tmp_path / "cd_ohne.csv", x, y, "x,y\n"))
    notes = vorlagen_view.apply(w, INDEX["cd"], {"unit": "ΔA", "d": 0.2})
    assert v.unit.currentText() == "ΔA" and v.d.value() == 0.2
    assert notes == ["Einheit aus Vorlage: ΔA", "Schichtdicke aus Vorlage: 0.2 cm"]


@pytest.mark.parametrize("method, settings, expected", [
    ("uv", {"d": 0.5}, ["Schichtdicke aus Vorlage: 0.5 cm"]),
    ("cv", {"area": 0.07}, ["Elektrodenfläche aus Vorlage: 0.07 cm²"]),
    ("dls", {"t": 30.0, "theta": 90.0}, ["Temperatur aus Vorlage: 30 °C", "Streuwinkel aus Vorlage: 90 °"]),
])
def test_uebertragene_messparameter_werden_gemeldet(method, settings, expected, tmp_path):
    w, v = _window(method, _file(method, tmp_path))
    assert vorlagen_view.apply(w, INDEX[method], settings) == expected
    assert all(v.state()[k] == x for k, x in settings.items())


def test_nie_uebertragen(tmp_path):
    for method, gone in (("epr", {"nu"}), ("thermal", {"rate", "kind"}), ("cv", {"ref", "ref_name"})):
        w, v = _window(method, _file(method, tmp_path))
        assert not gone & set(vorlagen_view.current(w, INDEX[method]))
        state = v.state()
        assert not gone & set(vorlagen.FIELDS[method])
        new, _ = vorlagen.merge(method, state, {k: 1.0 for k in gone})  # auch nicht aus alten Vorlagendateien
        assert new == state


def test_vorgabe_ueber_oeffnen_knopf(tmp_path, monkeypatch):
    from PySide6 import QtCore
    from PySide6.QtTest import QTest

    from peakwerk.app import MainWindow

    path = _raman(tmp_path / "mit.csv", "Laser: 785 nm\n")
    vorlagen.save("raman", "v", {"lo": 500.0, "laser": "633"})
    vorlagen.set_default("raman", "v")
    w = MainWindow()
    w.show()
    w._leave_start()
    w.tabs.setCurrentIndex(INDEX["raman"])
    v = w.views[INDEX["raman"]]
    old = v.laser.currentText()
    monkeypatch.setattr(QtWidgets.QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (str(path), "")))
    button = next(b for b in v.findChildren(QtWidgets.QPushButton) if "ffnen" in b.text())
    QTest.mouseClick(button, QtCore.Qt.MouseButton.LeftButton)
    QTest.qWait(700)  # der Verlauf erkennt die neue Messung kurz nach dem Klick
    assert v.path == path and v.lo.value() == 500.0 and v.laser.currentText() == old
    assert "Datei behalten" in w.statusBar().currentMessage()


def test_nmr_verarbeitung_aus_der_fid(tmp_path):
    w1, v1 = _window("nmr", DATA / "ibuprofen_1h")
    v1.lb.setValue(2.0)
    v1.wdw.setCurrentIndex(1)
    v1.si.setCurrentIndex(3)
    v1._reprocess()
    assert v1.ds.spec.from_fid
    settings = vorlagen_view.current(w1, 0)

    w2, v2 = _window("nmr", DATA / "ibuprofen_1h")
    before = v2.ds.spec
    assert vorlagen_view.apply(w2, 0, settings) == []
    a, b = v1.ds.spec, v2.ds.spec
    assert b.from_fid and b.lb == 2.0 and all(b.proc[k] == a.proc[k] for k in ("WDW", "GB", "SSB", "SI"))
    assert len(b.real) == len(a.real) and np.allclose(b.real, a.real) and np.allclose(b.ppm, a.ppm)
    w2.history.step(name="0")
    assert v2.ds.spec.from_fid == before.from_fid and len(v2.ds.spec.real) == len(before.real)
    assert np.array_equal(v2.ds.spec.real, before.real)
