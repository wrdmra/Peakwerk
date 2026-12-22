"""V9: Größe und Einheit aus den Spaltenköpfen, Umrechnung beim Lesen, Vorauswahl der Achsen."""

import numpy as np
import pytest
from types import SimpleNamespace

from peakwerk import tabelle
from peakwerk.cd import core as cd
from peakwerk.decay import core as decay
from peakwerk.pl import core as pl
from peakwerk.raman import core as raman
from peakwerk.thermal import core as thermal
from peakwerk.uv import core as uv
from peakwerk.xrd import core as xrd

HC = uv.HC_EV_NM

LABELS = [
    ("Wavelength (nm)", "wavelength", "nm"), ("Wavelength", "wavelength", ""), ("Wellenlänge [nm]", "wavelength", "nm"),
    ("Wellenlänge/µm", "wavelength", "um"), ("Lambda (nm)", "wavelength", "nm"), ("nm", "wavelength", "nm"),
    ("Abs", "abs", ""), ("Abs.", "abs", ""), ("Absorption", "abs", ""), ("Absorbance (AU)", "abs", ""),
    ("Extinktion", "abs", ""), ("Absorbance (mAU)", "abs", "mau"), ("%T", "trans", "%"),
    ("Transmittance (%)", "trans", "%"), ("Transmission", "trans", ""), ("%R", "refl", "%"),
    ("Energy (eV)", "energy", "ev"), ("Energie / eV", "energy", "ev"), ("eV", "energy", "ev"),
    ("Wavenumber cm-1", "wavenumber", "cm-1"), ("Wellenzahl (cm⁻¹)", "wavenumber", "cm-1"), ("1/cm", "wavenumber", "cm-1"),
    ("Raman shift (cm-1)", "raman_shift", "cm-1"), ("Size / d.nm", "size", "nm"), ("Size Classes (d.nm)", "size", "nm"),
    ("Number %", "dist", "%"), ("Potential (mV)", "potential", "mV"), ("Current/µA", "current", "uA"),
    ("Temp./°C", "temperature", "C"), ("Temperature (K)", "temperature", "K"), ("Temperatur [°C]", "temperature", "C"),
    ("Heat Flow (mW)", "heatflow", "mW"), ("DSC /(mW/mg)", "heatflow", "W/g"), ("Weight (%)", "mass", "%"),
    ("Weight (mg)", "mass", "mg"), ("Field (G)", "field", "G"), ("Magnetic Field [mT]", "field", "mT"),
    ("Time (µs)", "time", "us"), ("Zeit [ms]", "time", "ms"), ("t / ns", "time", "ns"), ("RT (min)", "time", "min"),
    ("Counts", "counts", ""), ("d-spacing (Å)", "d", "å"), ("Q (1/Å)", "q", "1/å"), ("q / nm⁻¹", "q", "1/nm"),
    ("2Theta", "twotheta", "°"), ("m/z", "mz", ""), ("mAU", "signal", "mau"), ("CD (mdeg)", "cd", "mdeg"),
    # Gegenbeispiele: nichts auf Verdacht
    ("T", "", ""), ("Absolut 5", "", ""), ("Abs. Intensity", "counts", None), ("Probe 1", "", ""), ("Signal", "", ""),
    ("d (nm)", "", ""), ("Stokes shift (cm-1)", "", ""), ("Absorption coefficient", "", ""), ("Sample T2", "", ""),
    ("Template", "", ""), ("Intensity", "", ""), ("Heating rate (K/min)", "", ""), ("", "", ""),
]


@pytest.mark.parametrize("label,q,unit", LABELS)
def test_spaltenkopf(label, q, unit):
    got = tabelle.quantity(label)
    assert got[0] == ("" if unit is None else q)
    assert unit is None or got[1] == unit


def _write(path, text, encoding="utf-8"):
    path.write_bytes(text.encode(encoding))
    return path


def _rows(head, x, y, sep=","):
    return "\n".join([head, *(f"{a:.8g}{sep}{b:.8g}" for a, b in zip(x, y))]) + "\n"


def test_kopfformen(tmp_path):
    x, y = [200, 201, 202], [0.1, 0.2, 0.3]
    for head, enc in (("# Wavelength (nm),Abs", "utf-8"), ("Wellenlänge,Extinktion\nnm,", "cp1252"),
                      ("Wavelength,Absorbance\nnm,AU", "utf-16"), ("Probe A,\nWavelength (nm),Abs", "utf-8")):
        got = tabelle.kopf(_write(tmp_path / "a.csv", _rows(head, x, y), enc))
        assert [s.q for s in got] == ["wavelength", "abs"], head
    # Angabe mit Wert ist kein Spaltenkopf, ein Probenname keine Größe
    assert tabelle.kopf(_write(tmp_path / "b.csv", _rows("Energy,3.5 eV", x, y))) == []
    assert [s.q for s in tabelle.kopf(_write(tmp_path / "c.csv", _rows("Absolut 5,Probe", x, y)))] == ["", ""]
    assert tabelle.kopf(_write(tmp_path / "d.csv", _rows("", x, y))) == []


def test_uv_andere_einheiten(tmp_path):
    nm = np.linspace(250, 700, 451)
    a = 0.8 * np.exp(-((nm - 400) / 30) ** 2) + 0.01
    base = uv.load(_write(tmp_path / "a.csv", _rows("Wavelength (nm),Abs", nm, a)))
    for name, head, x, y in (("t", "Wavelength (nm),%T", nm, 100 * 10 ** -a),
                             ("f", "Wavelength (nm),Transmittance", nm, 10 ** -a),
                             ("e", "Energy (eV),Abs", HC / nm, a), ("w", "Wavenumber cm-1,Abs", 1e7 / nm, a),
                             ("u", "Wavelength (µm),Abs", nm / 1000, a), ("m", "Wavelength (nm),Abs (mAU)", nm, a * 1000)):
        got = uv.load(_write(tmp_path / f"{name}.csv", _rows(head, x, y)))
        np.testing.assert_allclose(got[0], base[0], rtol=1e-6, err_msg=head)
        np.testing.assert_allclose(got[1], base[1], rtol=1e-5, atol=1e-7, err_msg=head)
        assert [round(b.nm) for b in uv.bands(*got)] == [400], head


def test_uv_mehrere_spalten_und_regel(tmp_path):
    ev = HC / np.linspace(300, 600, 50)
    t = np.linspace(20, 90, 50)
    text = "Energy (eV),%T,%T\n" + "\n".join(f"{a:.6f},{b:.4f},{b:.4f}" for a, b in zip(ev, t))
    path = _write(tmp_path / "m.csv", text)
    for _, x, y in uv.spectra(path):
        assert x[0] == pytest.approx(300, abs=0.01) and y.max() == pytest.approx(-np.log10(0.2), abs=1e-3)
    # Regel aus dem Tabellendialog geht vor, nichts wird doppelt umgerechnet
    rez = tabelle.guess(tabelle.lines(path), "uv")
    assert (rez["xunit"], rez["yunit"]) == ("eV", "%T")
    tabelle.remember(path, rez)
    try:
        assert uv.load(path)[1].max() == pytest.approx(-np.log10(0.2), abs=1e-3)
    finally:
        tabelle.REGELN.clear()


def test_pl_und_cd_in_ev(tmp_path):
    nm = np.linspace(400, 700, 301)
    i = np.exp(-((nm - 520) / 25) ** 2) + 0.05
    base = pl.load(_write(tmp_path / "a.csv", _rows("Wavelength (nm),Intensity", nm, i)))
    # Dichte je eV bzw. je cm⁻¹ = Dichte je nm · |dλ/dx|
    for head, unit, x in (("Energy (eV),Intensity", "eV", HC / nm), ("Wavenumber (cm-1),Intensity", "cm-1", 1e7 / nm)):
        got = pl.load(_write(tmp_path / "b.csv", _rows(head, x, i * uv.jacobian(nm, unit))))
        np.testing.assert_allclose(got[0], base[0], rtol=1e-6)
        np.testing.assert_allclose(got[1], base[1], rtol=1e-5)
    got = cd.load(_write(tmp_path / "c.csv", _rows("Energy (eV),Δε", HC / nm, i)))
    np.testing.assert_allclose(got[0], nm, rtol=1e-6)
    np.testing.assert_allclose(got[1], i, rtol=1e-6)
    assert cd.file_unit(tmp_path / "c.csv") == "Δε"


def test_raman_in_nm(tmp_path):
    shift = np.linspace(200, 3200, 301)
    y = np.arange(301.0)
    nm = raman.scattered_nm(shift, 785)
    path = _write(tmp_path / "a.csv", _rows("Wavelength (nm),Intensity", nm, y))
    np.testing.assert_allclose(raman.load(path, 785)[0], shift, rtol=1e-6)
    with pytest.raises(ValueError, match="Laserwellenlänge"):
        raman.load(path)
    _write(path, "Laser: 785 nm\n" + path.read_text(encoding="utf-8"))
    np.testing.assert_allclose(raman.load(path, 532)[0], shift, rtol=1e-6)


def test_thermal_kelvin_und_mw(tmp_path):
    t = np.linspace(30, 200, 400)
    q = -2.0 * np.exp(-((t - 100) / 5) ** 2)
    base = thermal.load(_write(tmp_path / "a.csv", _rows("Temperature (°C),Heat Flow (mW)", t, q)))
    for head in ("Temperature (K),Heat Flow (mW)", "Temp./K,Heat Flow (mW)", "Temperature,Heat Flow\nK,mW"):
        path = _write(tmp_path / "b.csv", _rows(head, t + thermal.KELVIN, q))
        got = thermal.load(path)
        np.testing.assert_allclose(got[0], base[0], rtol=1e-6, err_msg=head)
        np.testing.assert_allclose(got[1], base[1], rtol=1e-6)
        assert thermal.signal_unit(path) == "mW"
    ev = thermal.dsc(base[0], base[1], unit="mW")
    assert ev and ev[0].enthalpy is None
    with_mass = thermal.dsc(base[0], base[1], mass_mg=5.0, unit="mW")
    assert with_mass[0].enthalpy == pytest.approx(thermal.dsc(base[0], base[1] / 5.0)[0].enthalpy)


def test_lebensdauer_zeiteinheiten(tmp_path):
    t = np.linspace(0, 50, 200)
    y = 1000 * np.exp(-t / 10) + 1
    for head, x, unit in (("Time (ns),Counts", t, "ns"), ("Time (µs),Counts", t, "µs"), ("Time (ms),Counts", t, "ms"),
                          ("Time (s),Counts", t * 1e-9, "ns"), ("Time (µs),Counts", t * 1e-5, "µs")):
        path = _write(tmp_path / "a.csv", _rows(head, x, y))
        assert decay.file_unit(path) == unit
        np.testing.assert_allclose(decay.load(path)[0], x * 1e9 if "(s)" in head else x, rtol=1e-6)


def test_pxrd_d_und_q(tmp_path):
    tt = np.linspace(10, 80, 701)
    y = np.arange(701.0)
    lam = xrd.ANODES["Mo Kα"]
    theta = np.radians(tt / 2)
    d = lam / (2 * np.sin(theta))
    q = 4 * np.pi * np.sin(theta) / lam
    for head, v in (("d-spacing (Å),Counts", d), ("Q (1/Å),Counts", q), ("q (nm^-1),Counts", q * 10)):
        path = _write(tmp_path / "a.xy", _rows(head, v, y))
        got, yy, info = xrd.read(path, lam)
        np.testing.assert_allclose(got, tt, rtol=1e-6, err_msg=head)
        np.testing.assert_allclose(yy, y)
        assert info["assumed"]
        _write(path, f"Wavelength = {lam:.6f}\n" + path.read_text(encoding="utf-8"))
        got, _, info = xrd.read(path)  # Wellenlänge aus der Datei
        np.testing.assert_allclose(got, tt, rtol=1e-5)
        assert not info["assumed"] and info["anode"] == "Mo Kα"


def test_achsen_je_methode():
    def keys(method, *labels):
        return tabelle.axes(method, [tabelle.Spalte(s, *tabelle.quantity(s)) for s in labels])

    assert keys("uv", "Energy (eV)", "%T") == ("eV", "T")
    assert keys("uv", "Wavelength (nm)", "Abs") == (None, None)
    assert keys("ir", "Wavelength (µm)", "Absorbance") == ("um", "A")
    assert keys("thermal", "Temperature (K)", "Weight (%)") == ("K", None)
    assert keys("xrd", "Q (1/Å)", "Counts") == ("Q", None)
    assert keys("epr", "Field (G)", "Signal") == ("G", None)
    assert keys("cv", "Potential (mV)", "Current (µA)") == ("mV", None)
    assert keys("chrom", "Time (s)", "mAU") == ("s", None)


def test_ansicht_vorauswahl_nutzerwahl_und_sitzung(tmp_path):
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.uv.view import UvView
    from peakwerk.vergleich_view import CompareView

    ev = HC / np.linspace(300, 600, 50)
    t = np.linspace(20, 90, 50)
    a = _write(tmp_path / "t.csv", _rows("Energy (eV),%T", ev, t))
    b = _write(tmp_path / "n.csv", _rows("", np.linspace(300, 600, 50), t / 100))
    v = UvView()
    keys = lambda w: (w.x_axis.currentData(), w.y_axis.currentData())  # noqa: E731
    v.open_path(a)
    assert keys(v) == ("eV", "T") and "Kopfzeile: Energy (eV), %T" in v.name.text().replace("\u200b", "")
    v.open_path(b)  # nennt nichts: Vorgabe
    assert keys(v) == ("nm", "A") and "Kopfzeile" not in v.name.text()
    v.y_axis.setCurrentIndex(v.y_axis.findData("norm"))
    v.y_axis.activated.emit(v.y_axis.currentIndex())  # Nutzerwahl
    v.open_path(a)
    assert keys(v) == ("nm", "norm") and not v.auto_axes_button.isHidden()
    state = v.state()
    w = UvView()
    w.restore(state, a)
    assert keys(w) == ("nm", "norm") and w.axes_by_user
    v.auto_axes_button.click()
    assert keys(v) == ("eV", "T") and not v.axes_by_user and v.auto_axes_button.isHidden()
    # alte Sitzung mit gespeicherter Vorgabe behält sie, auch wenn die Datei anderes nennt
    w = UvView()
    w.restore(dict(state, x_axis="nm", y_axis="A", axes_by_user=False), a)
    assert keys(w) == ("nm", "A")

    sample = lambda p: {"path": str(p), "spectrum": "", "on": True, "color": 0, "name": p.stem}  # noqa: E731
    dialog = SimpleNamespace(add_dialog=lambda: None)
    state = {"samples": []}
    c = CompareView(dialog, "uv", state)
    c.add([a, b])
    assert keys(c) == ("eV", "T") and state["x_axis"] == "eV"
    c = CompareView(dialog, "uv", {"samples": [sample(a)], "x_axis": "nm", "y_axis": "A"})
    assert keys(c) == ("nm", "A")


def test_thermal_ansicht_mw_ohne_einwaage(tmp_path):
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.thermal.view import ThermalView

    t = np.linspace(30, 200, 400)
    q = -2.0 * np.exp(-((t - 100) / 5) ** 2)
    v = ThermalView()
    v.open_path(_write(tmp_path / "a.csv", _rows("Temperature (K),Heat Flow (mW)", t + thermal.KELVIN, q)))
    assert (v.x_axis.currentData(), v.y_axis.currentData()) == ("K", "mW")
    assert v.result and all(e.enthalpy is None for e in v.result)


def test_raman_ansicht_rechnet_bei_neuem_laser_neu(tmp_path):
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.raman.view import RamanView

    nm = np.linspace(800, 1000, 201)
    v = RamanView()
    v.laser.setCurrentText("785")
    v.open_path(_write(tmp_path / "a.csv", _rows("Wavelength (nm),Intensity", nm, np.arange(201.0))))
    assert v.x_axis.currentData() == "nm" and v.x.min() == pytest.approx(1e7 / 785 - 1e7 / 800)
    v.laser.setCurrentText("532")
    assert v.x.min() == pytest.approx(1e7 / 532 - 1e7 / 800)


def test_absorption_unter_eins_ohne_vorsatz():
    from PySide6 import QtWidgets
    from peakwerk.plot import make_plot

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])  # noqa: F841
    plot, _ = make_plot("λ / nm")
    axis = plot.getPlotItem().getAxis("left")
    axis.setLabel("Absorption A")
    axis.setRange(0, 0.9)
    assert axis.autoSIPrefixScale == 1.0 and "x0.001" not in axis.labelString()


def test_messreihe_d_spalte_mit_eingestellter_strahlung(tmp_path):
    """d-Werte dürfen nicht von der gewählten Strahlung abhängen."""
    from peakwerk import series

    d = np.linspace(1.5, 5.0, 4000)
    y = 5 + 1000 * np.exp(-((d - 3.0) / 0.01) ** 2)
    p = tmp_path / "d.csv"
    p.write_text("d-spacing (Å),Intensity\n" + "\n".join(f"{a:.5f},{b:.3f}" for a, b in zip(d, y)), encoding="utf-8")
    for anode in ("Cu Kα", "Mo Kα"):
        top = max(series._xrd(str(p), {"anode": anode})["reflexes"], key=lambda r: r[2])
        assert abs(top[1] - 3.0) < 0.01, anode
