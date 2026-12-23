"""Karte aus einer Reihe (Y6): Raster ohne Extrapolation, Schnitte, Streulinien, Zahl der Beiträge, Sitzung."""

import os

import numpy as np
import pytest

from peakwerk import karte

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


def _map(k: int, noise: float, seed: int = 1) -> np.ndarray:
    """40 Spektren × 300 Punkte aus ``k`` Gauß-Banden mit unterschiedlichem Zeitverlauf."""
    x, t = np.linspace(300, 600, 300), np.linspace(0, 1, 40)
    bands = [np.exp(-((x - c) / 18) ** 2) for c in (360, 430, 500)]
    course = [np.exp(-3 * t), 1 - np.exp(-2 * t), t ** 2]
    z = sum(np.outer(course[i], bands[i]) for i in range(k))
    return z + np.random.default_rng(seed).normal(0, noise, z.shape)


@pytest.mark.parametrize("k", [1, 2, 3])
@pytest.mark.parametrize("noise", [0.0, 0.01])
def test_zahl_der_beitraege(k, noise):
    s, rest, sigma, found = karte.contributions(_map(k, noise))
    assert found == k
    assert rest[k - 1] <= max(1.1 * noise, 1e-6) and (noise == 0 or 0.7 * noise < sigma < 1.3 * noise)


def test_matrix_ohne_extrapolation_und_schnitte():
    a = (np.array([0.0, 1, 2, 3]), np.array([1.0, 2, 3, 4]))
    b = (np.array([1.5, 2.5, 3.5, 4.5]), np.array([10.0, 20, 30, 40]))
    x, z = karte.matrix([a, b])
    assert x[0] == 0 and x[-1] == 4.5
    assert np.isnan(z[0][x > 3]).all() and np.isnan(z[1][x < 1.5]).all()
    assert np.isnan(karte.cut_x([a, b], 4.0)[0]) and karte.cut_x([a, b], 2.0).tolist() == [3.0, 15.0]
    assert karte.cut_value(np.array([0.0, 10.0, 100.0]), 40.0) == 1
    same_x, same = karte.matrix([a, (a[0], a[1] * 2)])
    assert np.array_equal(same_x, a[0]) and np.array_equal(same[1], a[1] * 2)


def test_bild_massstaeblich():
    values = np.array([0.0, 1.0, 10.0])
    x = np.array([1.0, 2.0, 3.0])
    img, (x0, y0, w, h) = karte.image(values, x, np.array([[0.0] * 3, [1.0] * 3, [2.0] * 3]))
    assert (x0, y0, w, h) == (0.5, -0.5, 3.0, 15.0)
    centers = y0 + (np.arange(len(img)) + 0.5) * h / len(img)
    assert set(img[centers < 0.5, 0]) == {0.0} and set(img[(centers > 0.5) & (centers < 5.5), 0]) == {1.0}
    assert set(img[centers > 5.5, 0]) == {2.0}


def test_streulinien():
    ex = np.array([300.0, 350.0])
    lines = {label: (lo, hi) for label, lo, hi in karte.scatter_lines(ex, "H2O")}
    assert lines["Rayleigh 1. Ordnung"][0].tolist() == [300, 350]
    assert lines["Rayleigh 2. Ordnung"][0].tolist() == [600, 700]
    (label, (lo, hi)), = [(k, v) for k, v in lines.items() if k.startswith("Raman")]
    assert lo == pytest.approx(1e7 / (1e7 / ex - 3200)) and hi == pytest.approx(1e7 / (1e7 / ex - 3600))
    x = np.arange(280.0, 720.0)
    mask = karte.scatter_mask(x, ex, "–", 5)
    assert x[mask[0]].tolist() == [*range(295, 306), *range(595, 606)]


def test_vorschlag(tmp_path):
    f = tmp_path / "probe_25°C.csv"
    f.write_text("Excitation: 365 nm\nnm,I\n400,1\n401,2\n")
    assert karte.suggest(f, "", "ex", "nm") == (365.0, "Dateikopf")
    assert karte.suggest(f, "", "temp", "°C") == (25.0, "Dateiname")
    assert karte.suggest(f, "Ex_320.00", "ex", "nm") == (320.0, "Spaltenkopf")
    assert karte.suggest(f, "340", "ex", "nm") == (340.0, "Spaltenkopf")
    assert karte.suggest(f, "5 min", "time", "min") == (5.0, "Spaltenkopf")
    assert karte.suggest(f, "Spalte 3", "time", "min") == (None, "")


def test_vorschlag_mit_vorzeichen():
    for head in ("-20", "−20", "−20 °C", "-20 °C", "T = -20 °C"):
        assert karte.suggest("a.csv", head, "temp", "°C") == (-20.0, "Spaltenkopf"), head
    assert karte.suggest("probe-20°C.csv", "", "temp", "°C")[0] == 20  # Bindestrich
    assert karte.suggest("a.csv", "-5", "time", "min") == (None, "")


def test_ir_absorbanz_nicht_normiert(tmp_path):
    x = np.arange(500, 4000, 4.0)
    a = [h * np.exp(-((x - 1700) / 15) ** 2) for h in (0.8, 0.2)]
    many, one = tmp_path / "reihe.csv", tmp_path / "eins.csv"
    np.savetxt(many, np.c_[x, 100 * 10 ** -a[0], 100 * 10 ** -a[1]], delimiter=",", comments="",
               header="Wavenumber (cm-1),%T 1 min,%T 2 min")
    np.savetxt(one, np.c_[x, 100 * 10 ** -a[1]], delimiter=",", comments="", header="Wavenumber (cm-1),%T")
    found = karte.load_file("ir", many, karte.names("ir", many))
    assert [y.max() for _, y in found.values()] == pytest.approx([0.8, 0.2], abs=1e-6)
    assert karte.load_file("ir", one, [""])[""][1].max() == pytest.approx(0.2, abs=1e-6)
    assert karte.vergleich.load("ir", many, "%T 2 min")[1].max() == pytest.approx(1)  # im Vergleich wie Einzeldateien


def test_viele_spalten(tmp_path):
    f = tmp_path / "reihe.csv"
    f.write_text("nm,300,320\n400,1,200\n401,2,100\n402,3,50\n")
    assert karte.names("pl", f) == ["300", "320"]
    got = karte.load_file("pl", f, ["320"])["320"]
    assert got[0].tolist() == [400, 401, 402] and got[1].tolist() == [200, 100, 50]
    from peakwerk import vergleich

    assert vergleich.load("pl", f, "320")[1].tolist() == [200, 100, 50]
    assert vergleich.load("pl", f)[1].tolist() == [1, 2, 3]  # ohne Spalte wie bisher


@pytest.fixture
def window(tmp_path):
    from PySide6.QtCore import QSettings
    from PySide6 import QtWidgets

    old = QSettings.defaultFormat()
    QSettings.setDefaultFormat(QSettings.Format.IniFormat)
    QSettings.setPath(QSettings.Format.IniFormat, QSettings.Scope.UserScope, str(tmp_path / "ini"))
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    w = MainWindow()
    yield w
    w.deleteLater()
    app.processEvents()
    QSettings.setDefaultFormat(old)


def test_fenster_sitzung_rueckgaengig(window, tmp_path):
    from peakwerk import session

    nm = np.arange(400.0, 500.0)
    files = []
    for t in (0, 1, 2, 5, 20):
        f = tmp_path / f"reihe_{t}min.csv"
        y = np.exp(-t / 5) * np.exp(-((nm - 450) / 10) ** 2) * 100
        f.write_text("nm,I\n" + "\n".join(f"{a},{b:.4f}" for a, b in zip(nm, y)))
        files.append({"path": str(f), "spectrum": "", "value": float(t), "name": f.stem})
    window.karte.update(method="pl", kind="time", unit="min", files=files[::-1])
    window.series_map()
    d = window._karte_dialog
    assert d.values.tolist() == [0, 1, 2, 5, 20]
    d._cut("cut_y", 4.0)  # nächstes gemessenes Spektrum: 5 min, unverändert
    from peakwerk import vergleich

    x, y = vergleich.load("pl", files[3]["path"])
    assert np.array_equal(d.hcurve.getData()[0], x) and np.array_equal(d.hcurve.getData()[1], y)
    d._cut("cut_x", 450.0)
    assert d.vpoints.getData()[1] == pytest.approx(100 * np.exp(-d.values / 5), abs=1e-3)
    d._set("model", "o1")
    assert "1. Ordnung" in d.fit_text.text()
    d.write_matrix(tmp_path / "m.csv")
    rows = (tmp_path / "m.csv").read_text(encoding="utf-8-sig").splitlines()
    assert len(rows) == 6 and rows[1].startswith("0,")
    d.to_compare()
    assert window.vergleich["pl"]["samples"][0]["path"] == files[3]["path"]

    window.history.commit()
    d._set("model", "line")
    window.history.commit()
    window.history.step(False, "karte")
    assert window.karte["model"] == "o1" and d.model.currentData() == "o1"

    target = tmp_path / "s.aprog"
    session.save(window, target)
    window.karte = {}
    session.load(window, target)
    assert window.karte["files"] == files[::-1] and window.karte["model"] == "o1"


def test_alte_sitzung_ohne_karte(window, tmp_path):
    import json

    from peakwerk import session

    target = tmp_path / "alt.aprog"
    session.save(window, target)
    data = json.loads(target.read_text(encoding="utf-8"))
    del data["karte"]
    target.write_text(json.dumps(data), encoding="utf-8")
    window.karte = {"files": [], "method": "uv"}
    session.load(window, target)
    assert window.karte == {}


def test_hinzufuegen_mit_bestaetigung(window, tmp_path, monkeypatch):
    from peakwerk import abbildung_view, karte_view

    f = tmp_path / "reihe.csv"
    f.write_text("nm,0 min,5 min\n400,1,2\n401,2,3\n402,3,4\n")
    asked = []
    monkeypatch.setattr(karte_view.MapDialog, "_ask", lambda self, title, *a: {"Methode": "uv"}.get(title, "time"))
    monkeypatch.setattr(karte_view, "choose_spectra", lambda parent, path, names, on=None: names)
    monkeypatch.setattr(karte_view, "enter_values", lambda parent, names, values, *a: asked.append(values) or values)
    window.series_map()
    d = window._karte_dialog
    d.add_paths([f])
    assert asked == [[0.0, 5.0]] and d.values.tolist() == [0, 5]  # Vorschlag aus dem Spaltenkopf, dann bestätigt
    seen = []
    monkeypatch.setattr(abbildung_view, "exportieren", lambda *a: seen.append(d.hline.isVisible()))
    d.export_image()
    assert seen == [False] and d.hline.isVisible()
    monkeypatch.setattr(karte_view, "enter_values", lambda *a: None)  # abgebrochen: keine Werte, keine Karte
    d._set_kind("temp")
    assert not d.spectra and "fehlen" in d.info.text()
