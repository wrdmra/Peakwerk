"""Y1: Belege aus offenen Messdaten (Herkunft der Auszüge in tests/data/y1/QUELLE.md) und die dabei gefundenen Fehler."""

from pathlib import Path

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk import tabelle, xlsx
from peakwerk.cv import core as cv
from peakwerk.nmr import relax
from peakwerk.uv import calibration, core as uv
from peakwerk.xrd import core as xrd

DATA = Path(__file__).parent / "data" / "y1"


def _app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_synchrotron_wellenlaenge_aus_dem_kopf():
    """Si SRM 640c (a = 5,4311946 Å) bei λ = 0,412359 Å; früher rechnete der Reiter still mit Cu Kα."""
    tt, y, info = xrd.read(DATA / "si640c_11bm_auszug.xy")
    assert info["wavelength"] == 0.412359 and xrd.wavelength_of(info["anode"]) == 0.412359
    r220 = max(xrd.reflexes(tt[tt > 10], y[tt > 10], info["wavelength"]), key=lambda r: r.height)
    assert r220.d * np.sqrt(8) == pytest.approx(5.4311946, abs=3e-4)


def test_eigene_wellenlaenge_bleibt_in_der_sitzung():
    from peakwerk.xrd.view import XrdView

    _app()
    view = XrdView()
    view.open_path(DATA / "si640c_11bm_auszug.xy")
    assert view.anode.currentText() == "λ = 0.412359 Å"
    state = view.state()
    del xrd.ANODES["λ = 0.412359 Å"]  # neuer Programmstart
    other = XrdView()
    other.restore(state, DATA / "si640c_11bm_auszug.xy")
    assert other.anode.currentText() == "λ = 0.412359 Å"
    other.restore({**state, "anode": "Cu Kα"}, DATA / "si640c_11bm_auszug.xy")  # von Hand gewählt
    assert other.anode.currentText() == "Cu Kα"
    assert other.refl[0].d == pytest.approx(1.540598 / 2 / np.sin(np.radians(other.refl[0].two_theta / 2)), rel=1e-4)
    assert xrd.anode_name(0.4100) == "λ = 0.410000 Å"  # rastet nicht auf 0,412359 ein
    assert xrd.anode_name(1.5418) == "Cu Kα" and xrd.anode_name(1.5418, exact=True) == "λ = 1.541800 Å"


def test_integral_mit_oertlicher_basislinie():
    """Versetzte, schräge Basislinie je Zeile darf das Integral nicht ändern (DOSY: D des Lösungsmittels war bis 66 % falsch)."""
    x = np.linspace(-1, 1, 201)
    peak = np.exp(-(x / 0.15) ** 2)
    sl = slice(0, len(x))
    assert relax.region_integral(peak + 0.4 + 0.3 * x, sl) == pytest.approx(relax.region_integral(peak, sl), rel=1e-6)
    assert relax.region_integral(peak, sl) == pytest.approx(peak.sum(), rel=1e-3)


def test_uv_verduennungsreihe_rhodamin_b():
    spectra = uv.spectra(DATA / "rhodamin_b_verduennung.csv")  # UTF-16, Tab, 1100 → 190 nm
    conc = [float(name.split("R")[0].strip("%")) / 10 for name, _, _ in spectra]  # mg/L, Stamm 10 mg/L
    cal = calibration.calibrate(conc, [np.interp(554, x, y) for _, x, y in spectra])
    assert len(spectra) == 9 and cal.r2 > 0.999
    assert cal.slope == pytest.approx(0.206, abs=0.002)  # L/mg


def _rows():
    e = np.r_[np.linspace(0, 0.6, 40), np.linspace(0.6, 0, 40)]
    return [(float(v), float(1e-5 * np.sin(5 * v + k / 40))) for k, v in enumerate(e)]


def test_cv_aus_tabellenblatt_mit_notizen_und_einheitenzeile(tmp_path):
    head = ["", "Vorschub [mV/s]", "", "Vorschub [mV/s]", ""]
    rows = [["", "20", "", "50", ""], ["", "Potential vs. Ag/AgCl", "Current", "Potential vs. Ag/AgCl", "Current"],
            ["", "V", "A", "V", "A"]]
    rows += [["", f"{e}", f"{i}", f"{e}", f"{2 * i}", "", "Notiz" if k < 5 else ""] for k, (e, i) in enumerate(_rows())]
    path = tmp_path / "cv.xlsx"
    xlsx.write(path, [("Blatt1", head, rows)])
    e, i = cv.load(path)
    assert len(e) == 80 and e.max() == pytest.approx(0.6)  # keine „20 mV/s“ als Messpunkt, keine Zeile verloren
    assert cv.current_factor(path) == 1.0 and cv.column_pairs(path) == 2


def test_cv_gegenpeak_auf_geneigtem_untergrund():
    """Gegenpeak knapp unter der Schwelle: mit Partner kein „irreversibel“, ohne Partner weiter keiner."""
    from peakwerk.cv import core

    up = np.linspace(0, 0.6, 600)
    e = np.r_[up, up[::-1]]
    def back(h):
        return 0.6 * up[::-1] - h * np.exp(-((up[::-1] - 0.22) / 0.04) ** 2)
    ox = np.exp(-((up - 0.3) / 0.04) ** 2)
    assert [c.e_half is None for c in core.couples(core.peaks(e, np.r_[ox, back(0.25)]))] == [False]
    assert [c.kind for c in core.couples(core.peaks(e, np.r_[ox, back(0.0)]))] == ["irreversibel"]


def test_utf16_export(tmp_path):
    path = tmp_path / "cv.csv"
    path.write_bytes("\r\n".join(["Potential (V)\tCurrent (µA)"] + [f"{e}\t{i}" for e, i in _rows()]).encode("utf-16"))
    assert len(cv.load(path)[0]) == 80 and cv.current_factor(path) == 1e-6
    assert tabelle.read_text(path).startswith("Potential (V)")


def test_dosy_korrektur_ist_voreingestellt_und_standards_warnen():
    from peakwerk import tabledialog
    from peakwerk.nmr.dosy_map_view import DosyMapPanel
    from peakwerk.pl import core as pl

    _app()
    assert DosyMapPanel().shape.isChecked()
    assert tabledialog.dosy_dialog().params["apply"].isChecked()
    warned = {s.name for s in pl.STANDARDS if s.warn}
    assert warned == {"coumarin 153", "IR-26"}
