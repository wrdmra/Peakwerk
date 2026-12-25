"""Öffnen und Laden ohne unnötige Arbeit (Durchsicht nach 2.17.1)."""
import os
from pathlib import Path

import numpy as np
import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6 import QtWidgets  # noqa: E402

DATA = Path(__file__).parent / "data"
EXAMPLE = Path(__file__).parent.parent / "peakwerk" / "beispiel" / "Beispiel.aprog"


@pytest.fixture
def window():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    w = MainWindow()
    yield w
    w._saved = w._state()


def test_laden_nimmt_leere_reiter_und_baut_sonst_neue(window, monkeypatch):
    from peakwerk import display

    empty = list(window.views)
    assert window.load(EXAMPLE) and window.views == empty  # nichts geöffnet: kein Neubau
    first = window._saved = window._state()
    applied = []
    monkeypatch.setattr(display, "apply", applied.append)
    assert window.load(EXAMPLE) and not set(window.views) & set(empty)  # sonst mischten sich zwei Proben
    assert window._state() == first
    # die gespeicherten Anzeige-Einstellungen gelten auch für die neuen Reiter
    assert applied == [v for v in window.views if display.method_of(v) in display.NAMES]


def test_abgebrochenes_laden_laesst_leere_reiter_zurueck(window, monkeypatch):
    from peakwerk import session

    def broken(w, data, path):
        w.views[0].open_path(DATA / "ibuprofen_1h")
        raise ValueError("kaputt")

    blank = window._state()
    monkeypatch.setattr(session, "_restore", broken)
    with pytest.raises(ValueError):
        session.load(window, EXAMPLE)
    assert window._state() == blank and window.tabs.count() == len(window.views)


def test_ordner_beobachten_aus_dem_menue(window, tmp_path, monkeypatch):
    """Der Menüeintrag rief die Funktion ohne Schalterstellung auf und brach immer ab."""
    monkeypatch.setattr(QtWidgets.QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: str(tmp_path)))
    window.watch_action.trigger()
    assert window._watcher and window.watch_action.isChecked()
    window.watch_action.trigger()
    assert not window._watcher and not window.watch_action.isChecked()


def test_sitzung_phast_nicht_unnoetig(monkeypatch):
    from peakwerk.nmr import core

    monkeypatch.setattr(core.Spectrum, "autophase", lambda self: pytest.fail("Phase kommt aus der Sitzung"))
    s = core.load(DATA / "nmr" / "epicatechin_1h.jdf", phase=False)
    s.ph0, s.ph1, s.baseline = 10.0, 5.0, True
    s.update()
    assert len(s.real) == len(s.ppm)


def test_basislinie_wie_polyfit():
    from peakwerk.nmr import core

    P = np.polynomial.polynomial
    rng = np.random.default_rng(1)
    x = np.linspace(-1, 1, 20_000)
    base = 3 - 2 * x + 4 * x**3 - x**5
    y = base + rng.normal(0, 0.05, x.size) + 50 * np.exp(-((x - 0.2) / 0.01) ** 2)
    fit = core.baseline_poly(y, 5)
    assert abs(fit - base).max() < 0.02
    mask = abs(y - fit) < 0.15  # dieselbe Lösung wie polyfit auf den signalfreien Punkten
    assert np.allclose(core.baseline_poly(y[mask], 5, rounds=1), P.polyval(np.linspace(-1, 1, mask.sum()), P.polyfit(
        np.linspace(-1, 1, mask.sum()), y[mask], 5)), atol=1e-10)


def test_dateierkennung_liest_nur_einmal(tmp_path, monkeypatch):
    from peakwerk import app

    calls = []
    monkeypatch.setattr(app, "_sniffed", lambda p: calls.append(p))
    p = tmp_path / "a.csv"
    p.write_text("1,2\n")
    app.sniffed(p), app.sniffed(p)
    assert len(calls) == 1
    p.write_text("1,2\n3,4\n")  # geändert: neu lesen
    app.sniffed(p)
    assert len(calls) == 2 and app.sniffed(tmp_path / "fehlt.csv") is None


@pytest.mark.skipif(os.name != "nt", reason="Laufwerksbuchstaben")
def test_gemerkte_netzpfade_halten_nicht_auf(tmp_path, monkeypatch):
    from peakwerk import app_basis

    assert app_basis.available(str(tmp_path)) and not app_basis.available(str(tmp_path / "fehlt"))
    monkeypatch.setattr(Path, "exists", lambda self: pytest.fail("Netzpfad angefasst"))
    assert app_basis.available(r"\\server\freigabe\probe")
