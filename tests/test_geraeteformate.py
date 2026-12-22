"""Geräteformate der Abnahme (R2): selbst erzeugte Dateien im Format der Gerätesoftware, erfundene Zahlen."""
import numpy as np

from peakwerk.dls import core as dls


def _zetasizer(path, basis="Number", blocks=((2.0, 0.0), (3.0, 60.0)), extra=((10.0, 40.0),)):
    """Zwei Blöcke nebeneinander, der zweite kürzer (Tab-getrennt)."""
    a, b = list(blocks), list(extra)
    head = "\t".join(["Size\tMean\tStd Dev\t"] * 2).rstrip("\t")
    unit = "\t".join([f"d.nm\t{basis} %\t{basis} %\t"] * 2).rstrip("\t")
    lines = [head, unit]
    for i in range(max(len(a), len(b))):
        cells = []
        for block in (a, b):
            cells += [f"{block[i][0]:.4g}" if block[i][0] < 1000 else "1.000e4", f"{block[i][1]}", "1.5", ""] \
                if i < len(block) else ["", "", "", ""]
        lines.append("\t".join(cells).rstrip("\t"))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_dls_bloecke(tmp_path):
    f = _zetasizer(tmp_path / "a.txt", extra=((1.0, 0.0), (10000.0, 40.0)))
    d = dls.load(f)
    assert dls.sniff(f)
    assert list(d.d) == [1.0, 2.0, 3.0, 10000.0]
    assert list(d.dist) == ["number"]
    np.testing.assert_allclose(d.dist["number"], [0, 0, 60, 40])  # Summe 100: unverändert
    np.testing.assert_allclose(d.std["number"], 1.5)
    st = dls.stats(d.d, d.dist["number"])
    assert st.mode == 3.0 and abs(st.mean - (0.6 * 3 + 0.4 * 10000)) < 1e-6


def test_dls_sniff_fremd(tmp_path):
    f = tmp_path / "x.csv"
    f.write_text("Size,Intensity\n1,2\n", encoding="utf-8")
    assert not dls.sniff(f)


def test_dls_oberflaeche(tmp_path):
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.dls.view import DlsView

    v = DlsView()
    v.open_path(_zetasizer(tmp_path / "a.txt"))
    assert "Z-Average" not in v.metrics.text()
    assert "umgerechnet" in v.info.text() and "number-weighted" in v.exp_line()
    assert len(v.errors.opts["x"]) == 2


def _cary(path, names=("Baseline 100%T", "Leer", "Probe λ"), lengths=(5, 8, 6)):
    """Cary-WinUV-CSV mit mehreren, verschieden langen Spektren und Methodentext (cp1252, erfundene Zahlen)."""
    rows = [",".join(f"{n}," for n in names).replace("λ", "1") + ",", "Wavelength (nm),Abs," * len(names)]
    for i in range(max(lengths)):
        rows.append("".join(f"{600 - 50 * i},{0.1 * (k + 1) + (3.5 if k == 2 and i == 2 else 0.01 * i):.4f},"
                            if i < n else ",," for k, n in enumerate(lengths)))
    path.write_bytes(("\r\n".join(rows) + "\r\n\r\nScan Software Version: 0.0 (°C)\r\n1,2,3\r\n").encode("cp1252"))
    return path


def test_cary_mehrere_spektren(tmp_path):
    from peakwerk.uv import core as uv

    f = _cary(tmp_path / "a.csv")
    s = uv.spectra(f)
    assert [n for n, _, _ in s] == ["Baseline 100%T", "Leer", "Probe 1"]
    assert [len(x) for _, x, _ in s] == [5, 8, 6]
    assert uv.sniff(f)
    x, y = uv.load(f)  # vorgewählt: erstes Spektrum, das keine Basislinie ist
    assert x[0] == 250 and x[-1] == 600 and y[-1] == 0.2
    x, y = uv.load(f, "Probe 1")
    assert len(x) == 6 and abs(y.max() - 3.8) < 1e-9
    g = tmp_path / "b.csv"
    g.write_text("400,0.1\n500,0.2\n", encoding="utf-8")
    assert uv.spectra(g) == [] and not uv.sniff(g)


def test_cary_oberflaeche(tmp_path):
    from PySide6 import QtCore, QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.uv.view import UvView

    f = _cary(tmp_path / "a.csv")
    v = UvView()
    v.open_path(f)
    assert v.spectrum.currentText() == "Leer" and "Leer" in v.name.text() and not v.sat.text()
    v.spectrum.setCurrentText("Probe 1")
    v.overlay_list.item(1).setCheckState(QtCore.Qt.CheckState.Checked)
    assert v.sat.text() and len(v._overlay_curves) == 1
    assert "Probe 1" in v.exp_line() or not v.bands
    w = UvView()
    w.restore(v.state(), f)
    assert w.spectrum.currentText() == "Probe 1" and w._checked() == ["Leer"] and len(w._overlay_curves) == 1
    g = tmp_path / "b.csv"
    g.write_text("400,0.1\n500,0.2\n600,0.1\n", encoding="utf-8")
    w.open_path(g)
    assert not w._checked() and not w._overlay_curves and w._spectrum() == ""


def test_spalten_hinweis(tmp_path):
    from peakwerk import ui
    from peakwerk.ms import core as ms

    a, b = tmp_path / "a.csv", tmp_path / "b.csv"
    a.write_text("x,y1,y2\n1,2,3\n2,3,4\n", encoding="utf-8")
    b.write_text("1;2,5\n2;3,5\n", encoding="utf-8")
    assert ms.column_count(a) == 3 and ms.column_count(b) == 2
    assert "3" in ui.column_note(a) and ui.column_note(b) == ""
    np.testing.assert_allclose(ms.read_spectrum(a)[1], [2, 3])


def _ir_csv(path, first="0,000000e+000"):
    """';', Dezimalkomma, Exponent, ohne Kopf, %T, erster Punkt 0 (erfundene Banden bei 1600 und 2550 cm⁻¹)."""
    x = np.arange(400.0, 4000.0, 2.0)
    t = 98 - 40 * np.exp(-((x - 1600) / 15) ** 2) - 20 * np.exp(-((x - 2550) / 10) ** 2)
    rows = [f"{a:.6e};{b:.6e}".replace(".", ",") for a, b in zip(x, t)]
    rows[0] = rows[0].split(";")[0] + ";" + first
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


def test_ir_randnull(tmp_path):
    from peakwerk.ir import core as ir
    from peakwerk.ir.core import irlib

    f = _ir_csv(tmp_path / "a.CSV")
    ir.install()
    x, y, _ = irlib.load(str(f))
    assert x[0] > 400 and ir.hint(f) == ir.EDGE_HINT
    i = int(np.argmin(np.abs(np.array(x) - 1600)))
    assert y[i] > 0.99  # stärkste Bande: ohne Bereinigung läge sie weit unter dem Artefakt (A = 4)
    g = _ir_csv(tmp_path / "b.csv", first="9,800000e+001")
    assert ir.hint(g) == "" and irlib.load(str(g))[0][0] == 400


def test_ir_oberflaeche(tmp_path):
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.ir.view import IrView

    v = IrView()
    v.open_path(_ir_csv(tmp_path / "a.CSV"))
    assert "exakt 0" in v.name.text()
    v.analyse()
    assert v.res is not None


def _jmod(path, solvent_sign=-1, phc=(20.0, -40.0)):
    """Bruker-Ordner eines jmod-Spektrums (erfunden): Linien mit beiden Vorzeichen, in procs die nötige Phase."""
    n, sw = 4096, 20000.0
    t = np.arange(n) / sw
    fid = sum(a * np.exp(2j * np.pi * f * t - t * 30) for a, f in ((solvent_sign, 145.0), (3, -4000.0), (-2, 5000.0)))
    path.joinpath("pdata", "1").mkdir(parents=True)
    raw = np.empty(2 * n, "<i4")
    raw[0::2], raw[1::2] = (fid.real * 1e5).astype(int), (fid.imag * 1e5).astype(int)
    raw.tofile(path / "fid")
    acq = {"TD": 2 * n, "BYTORDA": 0, "DTYPA": 0, "DECIM": 1, "DSPFVS": 20, "GRPDLY": 0.001, "SW_h": sw, "SFO1": 125.0,
           "O1": 9500.0, "SW": sw / 125.0, "NUC1": "<13C>", "SOLVENT": "<CDCl3>", "PULPROG": "<jmod>"}
    path.joinpath("acqus").write_text("".join(f"##${k}= {v}\n" for k, v in acq.items()) + "##END=\n")
    path.joinpath("pdata", "1", "procs").write_text(f"##$PHC0= {phc[0]}\n##$PHC1= {phc[1]}\n##$SI= {n}\n##END=\n")
    return path


def test_jmod_phase_aus_topspin(tmp_path):
    from peakwerk.nmr import core

    s = core.load(_jmod(tmp_path / "1", phc=(0.001, 0.0)), from_fid=True)
    assert s.ph1 == 0 and abs((s.ph0 + 0.001 + 180) % 360 - 180) < 1e-6
    # erfundene Linien: +3 und −2; ACME hätte sie nicht gleichzeitig gelten lassen
    assert s.real.min() < -0.5 * s.real.max() < 0
    assert core.jmod_sign(s) == -1  # Lösungsmittellinie (Amplitude −1) bei 77,16 ppm
    s.autophase()
    assert abs((s.ph0 + 0.001 + 180) % 360 - 180) < 1e-6
    t = core.load(tmp_path / "1", from_fid=True)
    t.from_fid = False
    t.autophase()
    assert (t.ph0, t.ph1) == (0, 0)
    assert core.jmod_sign(core.load(_jmod(tmp_path / "2", solvent_sign=1, phc=(0.001, 0.0)), from_fid=True)) == 1


def test_se_zeile():
    from peakwerk.nmr import core

    s = core.Spectrum(complex_data=np.zeros(8, complex), ppm=np.linspace(800, 0, 8), mhz=95.4, solvent="CDCl3",
                      nucleus="77Se", path=None, pulprog="zg", title="", from_fid=False)
    assert core.peak_report(s, [core.Peak(412.34, 1.0)]) == "⁷⁷Se NMR (95 MHz, CDCl3) δ 412.3."


def test_res_spezielle_lage_und_reitende_h():
    from peakwerk.cif import core

    res = """TITL x in P-1
CELL 0.71073 10 10 10 90 90 90
ZERR 2 0 0 0 0 0 0
LATT 1
SFAC C H
UNIT 4 4
FVAR 1
C1 1 0.0 0.0 0.0 10.5 0.04
H1 2 0.2 0.1 0.1 11.0 -1.5
C2 1 0.3 0.3 0.3 11.0 0.05
HKLF 4
END
"""
    d, lps = core.shelx(res)
    a = {s[0]: s for s in core._sites(lps)}
    assert a["C1"][3] == 1.0 and a["C2"][3] == 1.0  # auf dem Inversionszentrum: sof 0,5 × Ordnung 2
    assert abs(a["H1"][4] - 0.06) < 1e-9


def test_dls_fehlerbalken_weg_beim_naechsten_export(tmp_path):
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.dls.view import DlsView

    v = DlsView()
    v.open_path(_zetasizer(tmp_path / "a.txt"))
    g = tmp_path / "b.csv"
    g.write_text("10,20\n20,30\n30,50\n", encoding="utf-8")
    v.open_path(g)
    assert not len(v.errors.opts["x"]) and not len(v.errors.opts["height"])
    v.errors.boundingRect()


def test_dls_spektrum_ohne_kopf_abgelehnt(tmp_path):
    import pytest

    with pytest.raises(ValueError, match="Spektrum"):
        dls.load(_ir_csv(tmp_path / "a.csv"))


def _transmission(path, n=1000, y=lambda x: 90 - 40 * np.exp(-((x - 1700) / 30) ** 2)):
    x = np.linspace(400, 4000, n)
    path.write_text("\n".join(f"{a:.4f};{b:.4f}".replace(".", ",") for a, b in zip(x, y(x))), encoding="utf-8")
    return path


def test_ir_ohne_kopf_am_inhalt_erkannt(tmp_path):
    from peakwerk.ir import core as ir

    assert ir.sniff(_transmission(tmp_path / "t.csv"))
    # Banden nach oben (Raman oder Extinktion) und zu kurze Listen bleiben mehrdeutig
    assert not ir.sniff(_transmission(tmp_path / "r.csv", y=lambda x: 1 + 90 * np.exp(-((x - 1000) / 9) ** 2)))
    assert not ir.sniff(_transmission(tmp_path / "k.csv", n=50))


def test_uv_tabelle_mit_mehreren_messspalten(tmp_path):
    from peakwerk.uv import core as uv

    f = tmp_path / "a.txt"
    f.write_text("Messung vom Montag\nnm\tProbe A\tProbe B\n" + "\n".join(
        f"{300 + 10 * i}\t0,{i}1\t0,{i}2" for i in range(9)) + "\n\nEnde\n", encoding="utf-8")
    s = uv.spectra(f)
    assert [n for n, _, _ in s] == ["Probe A", "Probe B"]
    assert uv.load(f, "Probe B")[1][3] == 0.32 and uv.load(f)[1][3] == 0.31
    g = tmp_path / "paare.csv"  # x-Spalte je Messung, ohne Kopf
    g.write_text("\n".join(f"{500 - i},{i}.5,{500 - i},{i}.7" for i in range(4)), encoding="utf-8")
    assert [(n, list(y)) for n, _, y in uv.spectra(g)] == [("Spalte 2", [3.5, 2.5, 1.5, 0.5]), ("Spalte 4", [3.7, 2.7, 1.7, 0.7])]
    g.write_text("500,1\n510,2\n", encoding="utf-8")
    assert uv.spectra(g) == []


def test_hineinziehen_oeffnet_den_richtigen_reiter(tmp_path):
    """Gerätedateien öffnen unabhängig vom gewählten Reiter richtig, auch von der Startseite."""
    from PySide6 import QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    w = MainWindow()
    files = {"DlsView": _zetasizer(tmp_path / "d.txt"), "IrView": _transmission(tmp_path / "i.csv"), "UvView": tmp_path / "u.csv"}
    _cary(files["UvView"])
    for start in ("DlsView", "RamanView", None):
        for name, f in files.items():
            if start:
                w._leave_start()
                w.tabs.setCurrentWidget(next(v for v in w.views if type(v).__name__ == start))
            else:
                w.show_start()
            w.open_paths([f])
            assert type(w.tabs.currentWidget()).__name__ == name and w.tabs.currentWidget().path == f.resolve()
