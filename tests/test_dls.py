import numpy as np
import pytest

from peakwerk.dls import core

D = np.geomspace(0.4, 10000, 70)  # Größenklassen wie beim Zetasizer
SIG = 0.3


def _lognormal(median=100.0, s=SIG):
    return np.exp(-0.5 * (np.log(D / median) / s) ** 2)


def _g2(d_nm, pdi=0.0, beta=0.9, t_c=25.0, eta=0.8872):
    """g2(τ) zu einem Teilchen mit hydrodynamischem Durchmesser d_nm (Wasser, 633 nm, 173°)."""
    dcoef = core.KB * (t_c + 273.15) / (3 * np.pi * eta * 1e-3 * d_nm * 1e-9)
    gamma = dcoef * core.q_vector() ** 2
    tau = np.geomspace(0.5e-6, 3 / gamma, 150)  # nur so weit, wie die Kumulantenreihe abfällt
    return tau, 1 + beta * np.exp(-2 * gamma * tau + pdi * gamma ** 2 * tau ** 2)


def test_kennzahlen_lognormal():
    st = core.stats(D, _lognormal())
    assert st.d50 == pytest.approx(100, rel=0.01)
    assert st.d10 == pytest.approx(100 * np.exp(-1.2816 * SIG), rel=0.01)
    assert st.d90 == pytest.approx(100 * np.exp(1.2816 * SIG), rel=0.01)
    assert st.mean == pytest.approx(100 * np.exp(SIG ** 2 / 2), rel=0.01)  # arithmetischer Mittelwert
    assert st.mode == pytest.approx(100, rel=0.08)  # nächste Klasse
    assert st.span == pytest.approx(2 * np.sinh(1.2816 * SIG), rel=0.02)
    assert core.stats(D, np.zeros_like(D)) is None


def test_kumulanten_bekannter_radius():
    tau, g2 = _g2(100.0)
    cu = core.cumulants(tau, g2)
    assert cu.z == pytest.approx(100, rel=1e-3)
    assert abs(cu.pdi) < 1e-3 and cu.beta == pytest.approx(0.9, rel=1e-3)
    tau, g2 = _g2(50.0, pdi=0.2)
    cu = core.cumulants(tau, g2)
    assert cu.z == pytest.approx(50, rel=1e-3) and cu.pdi == pytest.approx(0.2, abs=1e-3)
    # 90°-Gerät bei 40 °C: Viskosität und Streuvektor gehen richtig ein
    q90 = core.q_vector(1.33, 633, 90)
    dcoef = core.KB * 313.15 / (3 * np.pi * 0.653e-3 * 80e-9)
    t = np.geomspace(1e-6, 3 / (dcoef * q90 ** 2), 100)
    cu = core.cumulants(t, 1 + 0.5 * np.exp(-2 * dcoef * q90 ** 2 * t), 40, 0.653, 1.33, 633, 90)
    assert cu.z == pytest.approx(80, rel=1e-3)
    assert core.cumulants(tau, np.ones_like(tau)) is None


def test_laden_zetasizer_spalten(tmp_path):
    tau, g2 = _g2(100.0)
    p = tmp_path / "dls.txt"
    rows = ["Size Classes (d.nm)\tIntensity (Percent)\tVolume (Percent)\tCorrelation Delay Times (µs)\tCorrelation Data"]
    inten, vol = _lognormal(), _lognormal(80)
    for i in range(max(len(D), len(tau))):
        c = [f"{D[i]:.4f}\t{inten[i]:.6f}\t{vol[i]:.6f}" if i < len(D) else "\t\t"]
        c.append(f"{tau[i] * 1e6:.6g}\t{g2[i] - 1:.6g}" if i < len(tau) else "\t")
        rows.append("\t".join(c))
    p.write_text("\n".join(rows), encoding="utf-8")
    d = core.load(p)
    assert set(d.dist) == {"intensity", "volume"} and len(d.d) == 70
    assert d.dist["intensity"].sum() == pytest.approx(100)
    assert d.tau[0] == pytest.approx(0.5e-6, rel=1e-4) and d.g2[0] == pytest.approx(g2[0], rel=1e-5)  # g2 − 1 → g2
    assert core.cumulants(d.tau, d.g2).z == pytest.approx(100, rel=1e-3)
    # ohne Kopf, Semikolon und Dezimalkomma
    q = tmp_path / "ohne_kopf.csv"
    q.write_text("\n".join(f"{a:.4f};{b:.6f}".replace(".", ",") for a, b in zip(D, inten)), encoding="utf-8")
    assert core.stats(core.load(q).d, core.load(q).dist["intensity"]).d50 == pytest.approx(100, rel=0.01)
    bad = tmp_path / "leer.txt"
    bad.write_text("nur Text\n")
    with pytest.raises(ValueError):
        core.load(bad)


def test_zeile():
    st = core.stats(D, _lognormal())
    cu = core.cumulants(*_g2(100.0, pdi=0.1))
    line = core.exp_line(st, cu)
    assert line.startswith("DLS (25 °C, 173°, 633 nm): Z-average 100 nm, PDI 0.10; intensity-weighted mean 105 nm")
    assert "D10/D50/D90 = 67.6/100/148 nm" in line and line.endswith(".")
    assert core.exp_line(None, None) == ""
    assert core.exp_line(None, cu) == "DLS (25 °C, 173°, 633 nm): Z-average 100 nm, PDI 0.10."


def test_reiter_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    from peakwerk import session
    from peakwerk.app import MainWindow
    from peakwerk.dls.view import DlsView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    tau, g2 = _g2(100.0, pdi=0.1)
    p = tmp_path / "dls.csv"
    rows = ["Size Classes (d.nm),Intensity (Percent),Number (Percent),Correlation Delay Times (µs),Correlation Data"]
    inten, num = _lognormal(), _lognormal(60)
    for i in range(len(tau)):
        a = f"{D[i]:.4f},{inten[i]:.6f},{num[i]:.6f}" if i < len(D) else ",,"
        rows.append(f"{a},{tau[i] * 1e6:.6g},{g2[i] - 1:.6g}")
    p.write_text("\n".join(rows), encoding="utf-8")
    w = MainWindow()
    v = next(view for view in w.views if isinstance(view, DlsView))
    assert isinstance(v, DlsView)
    v.open_path(p)
    assert "Kopfzeile: Size" in v.name.text().replace("\u200b", "")
    assert v.cu.z == pytest.approx(100, rel=1e-3) and v.st.d50 == pytest.approx(100, rel=0.01)
    assert v.table.rowCount() == 2 and v.g2_plot.isVisibleTo(v)
    assert 10 < len(v.bars.opts["x0"]) < 70 and np.all(v.bars.opts["height"] > 0)
    z = {m.label.format: m.zValue() for m in v._marks if hasattr(m, "label") and hasattr(m.label, "format")}
    assert z["D50"] > max(z["D10"], z["D90"])  # D10/D90 laufen nicht durch „D50“
    v.basis.setCurrentIndex(v.basis.findData("number"))
    assert v.st.d50 == pytest.approx(60, rel=0.01) and "number-weighted mean" in v.exp_line()
    v.t.setValue(40)  # wärmer bei gleicher Viskosität: größerer Durchmesser
    assert v.cu.z == pytest.approx(100 * 313.15 / 298.15, rel=1e-3)
    assert v.exp_line() in w.characterisation_text()
    v.write_pdf(tmp_path / "dls.pdf")
    assert (tmp_path / "dls.pdf").stat().st_size > 0
    s = tmp_path / "a.aprog"
    session.save(w, s)
    w2 = MainWindow()
    assert session.load(w2, s) == []
    restored = next(view for view in w2.views if isinstance(view, DlsView))
    assert restored.exp_line() == v.exp_line()


def _zeilen_export(path, sep, rows):
    """Zeilenweiser Zetasizer-Export: je Messung eine Zeile mit nummerierten Spalten."""
    tau, g2 = _g2(100.0)
    n_t = len(tau)
    head = ["Sample Name"] + [f"Sizes[{i + 1}] (d.nm)" for i in range(len(D))] \
        + [f"Intensity[{i + 1}] (Percent)" for i in range(len(D))] \
        + [f"Correlation Delay Times[{i + 1}] (µs)" for i in range(n_t)] \
        + [f"Correlation Data[{i + 1}]" for i in range(n_t)]
    lines = [sep.join(head)]
    for name, med in rows:
        p = np.exp(-0.5 * (np.log(D / med) / SIG) ** 2)
        lines.append(sep.join([name, *map(str, D), *map(str, p), *map(str, tau * 1e6), *map(str, g2 - 1)]))
    path.write_text("\n".join(lines), encoding="utf-8")


@pytest.mark.parametrize("sep", ["\t", ","])
def test_zeilenexport(tmp_path, sep):
    f = tmp_path / "z.csv"
    _zeilen_export(f, sep, [("A", 100.0), ("B", 200.0)])
    d = core.load(f)
    assert len(d.d) == len(D) and d.dist["intensity"].sum() == pytest.approx(100)
    assert core.stats(d.d, d.dist["intensity"]).d50 == pytest.approx(100, rel=0.01)
    assert core.cumulants(d.tau, d.g2).z == pytest.approx(100, rel=1e-3)  # µs → s, g2−1 → g2
    assert core.stats(*(lambda x: (x.d, x.dist["intensity"]))(core.load(f, row=1))).d50 == pytest.approx(200, rel=0.01)
    with pytest.raises(ValueError, match="Messung 3"):
        core.load(f, row=2)


def test_zeilenexport_ohne_messzeile(tmp_path):
    f = tmp_path / "z.csv"
    f.write_text("Sample Name\tSizes[1] (d.nm)\tSizes[2] (d.nm)\tIntensity[1]\n")
    with pytest.raises(ValueError, match="keine Messzeile"):
        core.load(f)


def test_dispersionsmittel_gegen_nist_zwischenwerte():
    """Interpolation gegen NIST-WebBook-Werte bei Temperaturen, die nicht in der Stützstellentabelle stehen."""
    from peakwerk.dls import solvents

    nist = {"water": (0.94315, 0.68462), "toluene": (0.56924, 0.47817), "hexane": (0.30543, 0.26426),
            "heptane": (0.40098, 0.34198), "cyclohexane": (0.9305, 0.72818), "methanol": (0.56396, 0.45662)}
    for key, values in nist.items():
        for t, eta in zip((22.5, 37.5), values):
            assert solvents.properties(key, t)[0] == pytest.approx(eta, rel=1e-3), (key, t)
    # Ethanol, Literaturwerte 25 °C rund 1,08 mPa·s, 20 °C rund 1,19 mPa·s
    assert solvents.properties("ethanol", 25)[0] == pytest.approx(1.084, abs=0.002)
    assert solvents.properties("ethanol", 20)[0] == pytest.approx(1.192, abs=0.002)
    assert solvents.properties("water", 61) is None
    # Lorentz–Lorenz gegen gemessene n: Wasser 24 °C (Daimon), Cyclohexan 40 °C (Kerl, Differenz zu 20 °C)
    assert solvents.properties("water", 24)[1] == pytest.approx(1.33172, abs=1e-4)
    d = solvents.properties("cyclohexane", 40)[1] - solvents.properties("cyclohexane", 20)[1]
    assert d == pytest.approx(1.41357 - 1.42538, abs=1e-3)


def test_dispersionsmittel_in_der_oberflaeche():
    from PySide6 import QtWidgets
    from peakwerk.dls.view import DlsView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = DlsView()
    assert v.solvent.currentData() == "" and v.eta.value() == 0.8872
    v.solvent.setCurrentIndex(v.solvent.findData("toluene"))
    assert v.eta.value() == pytest.approx(0.5522)
    v.t.setValue(40)
    assert v.eta.value() == pytest.approx(0.4653, abs=1e-4)
    state = v.state()
    v.eta.setValue(1.0)  # überschrieben: gilt als „von Hand“
    assert v.solvent.currentData() == ""
    v.restore(state, None)
    assert v.solvent.currentData() == "toluene" and v.eta.value() == pytest.approx(0.4653, abs=1e-4)
    v.restore({"t": 25.0, "eta": 0.8872, "n": 1.33}, None)  # alte Sitzung
    assert v.solvent.currentData() == "" and v.eta.value() == 0.8872
