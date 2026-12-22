import numpy as np
import pytest

from peakwerk.pl import core

A = np.array([0.02, 0.04, 0.06, 0.08, 0.10])
X = np.arange(400, 650, 1.0)


def _f(a, slope, off=0.0):
    return off + slope * (1 - 10 ** -np.asarray(a))


def test_reihe_mit_bekanntem_phi():
    # Φ = 0,30 gegen 0,60 ± 0,02: halbe Steigung; Untergrund stört nicht, weil der Achsenabschnitt frei ist
    s, r = core.fit_series(A, _f(A, 500, 3.0)), core.fit_series(A, _f(A, 1000))
    y = core.quantum_yield_series(s, r, 1.333, 1.333, 0.60, 0.02, 0.002)
    assert y.phi == pytest.approx(0.30) and y.budget["Brechungsindex"] == 0
    assert y.u == pytest.approx(0.30 * 0.02 / 0.60, rel=1e-3) and max(y.budget, key=y.budget.get) == "Φ Standard"
    assert s.offset and not r.offset and not (s.curved or r.curved or s.high)
    other = core.quantum_yield_series(s, r, 1.361, 1.333, 0.60, 0, 0.002)
    assert other.phi == pytest.approx(0.30 * (1.361 / 1.333) ** 2)
    assert other.budget["Brechungsindex"] == pytest.approx(other.phi * 2 * 0.002 * np.hypot(1 / 1.361, 1 / 1.333))


def test_warnungen():
    a = np.array([0.03, 0.08, 0.15, 0.25, 0.4])
    bent = core.fit_series(a, _f(a, 1000) * 10 ** (-a / 2))  # innerer Filter
    assert bent.curved and bent.high == 3
    with pytest.raises(ValueError):
        core.fit_series([0.02, 0.04], [1, 2])


def test_unsicherheit_deckt_in_der_simulation():
    """95-%-Bereich gegen Simulation: Rauschen auf den Flächen, gestreuter Standardwert, verschiedene Lösungsmittel."""
    rng = np.random.default_rng(1)
    hits, phis, us, n = 0, [], [], 2000
    for _ in range(n):
        s = core.fit_series(A, _f(A, 500) + rng.normal(0, 0.8, A.size))
        r = core.fit_series(A, _f(A, 1000) + rng.normal(0, 1.2, A.size))
        y = core.quantum_yield_series(s, r, 1.361 + rng.normal(0, 0.002), 1.333 + rng.normal(0, 0.002),
                                      0.60 + rng.normal(0, 0.012), 0.012, 0.002)
        truth = 0.30 * (1.361 / 1.333) ** 2
        hits += abs(y.phi - truth) <= y.expanded
        phis.append(y.phi)
        us.append(y.u)
    print(f"Deckung {hits / n:.3f}, Streuung {np.std(phis):.5f}, u {np.sqrt(np.mean(np.square(us))):.5f}")
    assert 0.93 <= hits / n <= 0.975
    assert np.sqrt(np.mean(np.square(us))) == pytest.approx(np.std(phis), rel=0.06)


def test_korrekturkurve_nie_doppelt(tmp_path):
    raw = "\n".join(f"{a};{10.0}" for a in X)
    (tmp_path / "roh.csv").write_text("Wavelength (nm);Intensity\n" + raw)
    (tmp_path / "fertig.csv").write_text("Correction: On\nWavelength (nm);Intensity\n" + raw)
    (tmp_path / "horiba.csv").write_text("Wavelength (nm);S1c\n" + raw)
    (tmp_path / "basis.csv").write_text("Baseline corrected\nWavelength (nm);Intensity\n" + raw)
    (tmp_path / "nicht.csv").write_text("Spectra not corrected\nWavelength (nm);Intensity\n" + raw)
    (tmp_path / "k.csv").write_text("450;2\n600;2")
    assert [core.corrected_in_head(tmp_path / f"{n}.csv") for n in ("roh", "fertig", "horiba", "basis", "nicht")] == [
        None, True, True, None, False]
    c = core.load_correction(tmp_path / "k.csv")
    x, y = core.load(tmp_path / "roh.csv", c)
    assert (x[0], x[-1]) == (450, 600) and y == pytest.approx(20)  # außerhalb der Kurve abgeschnitten
    assert core.load(tmp_path / "fertig.csv", c)[1] == pytest.approx(10)
    assert core.load(tmp_path / "roh.csv", {**c, "divide": True})[1] == pytest.approx(5)
    (tmp_path / "null.csv").write_text("450;0\n600;1")
    with pytest.raises(ValueError):
        core.load_correction(tmp_path / "null.csv")


def test_reiter(tmp_path):
    import os

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk import session, xlsx
    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    band = np.exp(-0.5 * ((X - 500) / 25) ** 2)
    files = {}
    for group, slope in (("probe", 500), ("standard", 1000)):
        for i, a in enumerate(A):
            path = tmp_path / f"{group}{i}.csv"
            path.write_text("\n".join(f"{w};{v:.6f}" for w, v in zip(X, _f(a, slope) * band)))
            files.setdefault(group, []).append(path)
    (tmp_path / "k.csv").write_text("400;2\n649;2")
    w = MainWindow()
    v = w.views[7]
    v.open_path(files["probe"][0])
    assert v.phi is None and v.u_phi_ref.value() == 0
    v.standard.setCurrentIndex(2)  # Chininsulfat 0,1 M HClO4: 0,60 ± 0,02
    v.solvent.setCurrentText("H2O")
    assert v.u_phi_ref.value() == 0.02
    v.open_series()
    for group, paths in files.items():
        v.add_series(group, paths)
        for row, a in zip(v.series[group], A):
            row["a"] = float(a)
    v.analyse()
    assert v.phi == pytest.approx(0.30, rel=1e-4)
    assert "ΦF = 0.300 ± 0.020 (quinine sulfate, dilution series, 95 %)" in v.exp_line()
    assert "Ohne Detektorkorrektur" in v.info.text()
    d = v._series_dialog
    assert d.tables["probe"].rowCount() == 5
    before = v.series["probe"][0]["f"]
    v.set_correction(core.load_correction(tmp_path / "k.csv"))
    v.set_correction(dict(v.correction))  # zweites Laden korrigiert nicht noch einmal
    assert v.series["probe"][0]["f"] == pytest.approx(2 * before) and v.y.max() == pytest.approx(2 * _f(0.02, 500), rel=1e-3)
    assert v.phi == pytest.approx(0.30, rel=1e-4) and "Detektorkorrektur angewendet" in v.info.text()
    xlsx.write(tmp_path / "q.xlsx", d.sheets())
    session.save(w, tmp_path / "s.aprog")
    w2 = MainWindow()
    assert session.load(w2, tmp_path / "s.aprog") == []
    assert w2.views[7].state() == v.state() and w2.views[7].exp_line() == v.exp_line()
    v.set_correction(None)
    assert v.y.max() == pytest.approx(_f(0.02, 500), rel=1e-3)
    v.open_path(files["probe"][1])  # neue Probe: ihre Reihe fehlt noch, die des Standards bleibt
    assert v.series["probe"] == [] and len(v.series["standard"]) == 5 and v.result is None
