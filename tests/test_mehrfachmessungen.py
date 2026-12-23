"""Dateien mit mehreren Messungen: je Format nach der Beschreibung gebaut (BRML zusätzlich aus der echten Datei)."""
import os
import re
import struct
import zipfile
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import numpy as np
import pytest

from peakwerk import series, uebersicht
from peakwerk.chrom import core as chrom
from peakwerk.epr import core as epr
from peakwerk.ir import opus
from peakwerk.ms import core as ms
from peakwerk.uv import core as uv
from peakwerk.xrd import core as xrd

DATA = Path(__file__).parent / "data"
BRML = DATA / "xrd" / "23-012-AG_2thomegascan_long.brml"


def xrdml(path, scans, tag="intensities"):
    body = "".join(
        f'<scan><dataPoints><positions axis="2Theta"><startPosition>{a}</startPosition><endPosition>{a + 1}</endPosition>'
        f"</positions>{'<beamAttenuationFactors>' + f + '</beamAttenuationFactors>' if f else ''}"
        f'<commonCountingTime>2</commonCountingTime><{tag} unit="counts">{y}</{tag}></dataPoints></scan>'
        for a, y, f in scans)
    path.write_text(f"<xrdMeasurements><xrdMeasurement>{body}</xrdMeasurement></xrdMeasurements>", encoding="utf-8")
    return path


def test_xrdml_scans_und_abschwaecher(tmp_path):
    p = xrdml(tmp_path / "a.xrdml", [(10, "4 16 4", ""), (30, "4 25 4", "1 100 1")], "counts")
    assert [e[0] for e in xrd.measurements(p)] == ["Scan 1", "Scan 2"]
    tt, y, info = xrd.read(p)
    assert tt[0] == 10 and list(y) == [2, 8, 2] and info["n_scans"] == 2 and "attenuation" not in info
    tt, y, info = xrd.read(p, name="Scan 2")
    assert tt[0] == 30 and list(y) == [2, 1250, 2] and info["attenuation"] == ("applied", 100)
    assert list(xrd.counting_sigma(p, "Scan 2")) == [1, 250, 1]  # √25·100/2
    # Übersicht: nimmt die erste und sagt es
    sample = {"name": "a", "files": {"xrd": str(p)}}
    results, status = series.evaluate(sample, {}, ("xrd",))
    assert status == {"xrd": "ok"} and results["xrd"]["of"] == 2
    ser = series.fill({"samples": [sample | {"results": results, "status": status}]})
    assert "2 Messungen" in uebersicht.table(ser, ["xrd:size"])[0][1][0].note
    # <intensities> gelten als korrigiert: y bleibt, σ über die gezählten Impulse
    q = xrdml(tmp_path / "b.xrdml", [(10, "4 2500 4", "1 100 1")])
    assert xrd.read(q)[1][1] == 1250 and xrd.counting_sigma(q)[1] == 250
    assert xrd.measurements(q) == []


def test_brml_echt_abschwaecher_und_zwei_scans(tmp_path):
    tt, y, info = xrd.read(BRML)
    assert info["attenuation"] == ("stored", 8.3) and "n_scans" not in info
    hit = int(np.argmax(y))  # 1 s je Schritt: σ = √(y/8,3)·8,3
    assert xrd.counting_sigma(BRML)[hit] == pytest.approx(np.sqrt(y[hit] * 8.3))
    two = tmp_path / "two.brml"
    with zipfile.ZipFile(BRML) as z, zipfile.ZipFile(two, "w") as out:
        raw = z.read("Experiment0/RawData0.xml")
        out.writestr("Experiment0/RawData0.xml", raw)
        out.writestr("Experiment0/RawData1.xml", raw)
    assert [e[0] for e in xrd.measurements(two)] == ["Scan 1", "Scan 2"]
    assert np.array_equal(xrd.read(two, name="Scan 2")[1], y)


def test_ras_und_rasx(tmp_path):
    p = tmp_path / "a.ras"
    p.write_text("*RAS_DATA_START\n" + "".join(
        f'*RAS_HEADER_START\n*HW_XG_WAVE_LENGTH_ALPHA1 "{lam}"\n*RAS_HEADER_END\n*RAS_INT_START\n{a} 5 1\n{a + 1} 7 {f}\n'
        "*RAS_INT_END\n" for a, lam, f in ((10, 1.540593, 1), (20, 0.7093, 3))) + "*RAS_DATA_END\n")
    assert len(xrd.measurements(p)) == 2
    assert xrd.read(p)[2]["anode"] == "Cu Kα"
    tt, y, info = xrd.read(p, name="Scan 2")
    assert list(tt) == [20, 21] and list(y) == [5, 7] and info["anode"] == "Mo Kα"  # Faktor nicht angewendet
    assert info["attenuation"] == ("unapplied", 3)
    r = tmp_path / "a.rasx"
    with zipfile.ZipFile(r, "w") as z:
        for i in (0, 1):
            z.writestr(f"Data{i}/Profile{i}.txt", f"{i + 1}0 1 1\n{i + 1}1 2 1\n")
    assert len(xrd.measurements(r)) == 2 and xrd.read(r, name="Scan 2")[0][0] == 20


def test_mgf_und_jcamp(tmp_path):
    m = tmp_path / "a.mgf"
    m.write_text("BEGIN IONS\nTITLE=eins\n100 1\nEND IONS\nBEGIN IONS\nTITLE=zwei\n200 2\n201 3\nEND IONS\n")
    assert [e[0] for e in ms.measurements(m)] == ["eins", "zwei"]
    with pytest.warns(UserWarning, match="2 Spektren"):
        assert list(ms.read_spectrum(m)[0]) == [100]
    assert list(ms.read_spectrum(m, "zwei")[0]) == [200, 201]
    block = "##TITLE={}\n##DATA TYPE=MASS SPECTRUM\n##YFACTOR={}\n##PEAK TABLE=(XY..XY)\n{},1\n##END=\n"
    j = tmp_path / "a.jdx"
    j.write_text("##TITLE=Sammlung\n##DATA TYPE=LINK, MASS SPECTRUM\n" + block.format("A", 1, 50) + block.format("B", 10, 60)
                 + "##END=\n")
    assert [e[0] for e in ms.measurements(j)] == ["A", "B"]
    x, y = ms.read_spectrum(j, "B")
    assert list(x) == [60] and list(y) == [10]
    assert ms.measurements(DATA / "ms" / "ethylbenzene_ei.jdx") == []


def test_epr_2d(tmp_path):
    (tmp_path / "a.DSC").write_text("#DESC\nXPTS 3\nXMIN 3000\nXWID 100\nYPTS 2\nYMIN 0\nYWID 10\nYUNI 'dB'\n"
                                    "BSEQ BIG\nIRFMT D\n")
    np.arange(6, dtype=">f8").tofile(tmp_path / "a.DTA")
    p = tmp_path / "a.DSC"
    assert [e[0] for e in epr.measurements(p)] == ["Spur 1 (0 dB)", "Spur 2 (10 dB)"]
    assert list(epr.read(p)[1]) == [0, 1, 2]
    assert list(epr.read(p, "Spur 2 (10 dB)")[1]) == [3, 4, 5]
    (tmp_path / "b.par").write_text("HCF 3400\nHSW 100\nANZ 6\nSSX 3\nSSY 2\n")
    np.arange(6, dtype=">f4").tofile(tmp_path / "b.spc")
    assert list(epr.read(tmp_path / "b.par", "Spur 2")[1]) == [3, 4, 5]
    assert epr.measurements(DATA / "epr" / "CuSO4_001.par") == []


def opus_file(path, spectra):
    """Kopf, Verzeichnis, je Spektrum Parameterblock und Datenblock (Kanal = laufende Nummer)."""
    def par(name, typ, fmt, v):
        return name.encode().ljust(4, b"\0") + struct.pack("<HH", typ, struct.calcsize(fmt) // 2) + struct.pack(fmt, v)
    start = 24 + 12 * 2 * len(spectra)
    entries, data = b"", b""
    for ch, y in enumerate(spectra):
        p = (par("NPT", 0, "<i", len(y)) + par("FXV", 1, "<d", 4000.0) + par("LXV", 1, "<d", 400.0)
             + par("DXU", 3, "<4s", b"WN") + b"END\0" + struct.pack("<HH", 0, 0))
        for datatype, blob in ((opus.AB + opus.PARAM, p), (opus.AB, np.array(y, "<f4").tobytes())):
            entries += struct.pack("<4BII", datatype, ch, 0, 0, len(blob) // 4, start + len(data))
            data += blob
    path.write_bytes(opus.MAGIC + bytes(8) + struct.pack("<3i", 24, 0, 2 * len(spectra)) + entries + data)
    return path


def test_opus_und_vergleich(tmp_path):
    from peakwerk import vergleich

    p = opus_file(tmp_path / "a.0", [list(range(1, 51)), list(range(50, 0, -1))])
    assert [e[0] for e in opus.measurements(p)] == ["AB 1", "AB 2"]
    assert opus.read(p)[1][0] == 50 and opus.read(p, "AB 2")[1][0] == 1
    assert vergleich.spectrum_names("ir", p) == ["AB 1", "AB 2"]
    with opus.selected(p, "AB 2"):
        assert opus.read(p)[1][0] == 1
    assert opus.read(p)[1][0] == 50
    a = vergleich.load("ir", p, "")[1]
    b = vergleich.load("ir", p, "AB 2")[1]
    assert not np.array_equal(a, b)


def test_spc_unterspektren(tmp_path):
    head = struct.pack("<BBBbIddI", 0, 0x4B, 0, -128, 3, 200.0, 400.0, 2) + bytes([3, 2])
    body = b"".join(bytes(32) + np.array(y, "<f4").tobytes() for y in ([.1, .2, .3], [.4, .5, .6]))
    p = tmp_path / "a.spc"
    p.write_bytes(head.ljust(512, b"\0") + body)
    names = [n for n, _, _ in uv.spectra(p)]
    assert names == ["Unterspektrum 1", "Unterspektrum 2"]
    assert uv.load(p)[1][0] == pytest.approx(.1) and uv.load(p, names[1])[1][0] == pytest.approx(.4)


def test_chrom_paare_und_2d_cdf(tmp_path):
    from scipy.io import netcdf_file

    p = tmp_path / "a.csv"
    p.write_text("Time (min),UV,Time (min),RI\n0,1,0.5,10\n1,2,1.5,20\n2,3,,\n")
    assert chrom.channels(p) == [(1, "UV"), (3, "RI")]
    t, y = chrom.load(p, 3)
    assert list(t) == [0.5, 1.5] and list(y) == [10, 20]
    assert list(chrom.load(p, 1)[0]) == [0, 1, 2]
    c = tmp_path / "a.cdf"
    with netcdf_file(c, "w") as nc:
        nc.createDimension("n", 3)
        nc.createDimension("c", 2)
        nc.createVariable("ordinate_values", "f", ("n", "c"))[:] = [[1, 10], [2, 20], [3, 30]]
        nc.createVariable("actual_sampling_interval", "f", ())[...] = 60
    assert chrom.channels(c) == [(1, "Kanal 1"), (2, "Kanal 2")]
    assert list(chrom.load(c, 2)[1]) == [10, 20, 30] and list(chrom.load(c)[0]) == [0, 1, 2]


@pytest.mark.parametrize("suffix,module", [(".xrdml", xrd), (".brml", xrd), (".rasx", xrd), (".ras", xrd), (".mgf", ms),
                                           (".jdx", ms), (".dsc", epr), (".0", opus), (".spc", uv), (".cdf", chrom)])
def test_kaputt_meldet_statt_abzustuerzen(tmp_path, suffix, module):
    p = tmp_path / f"x{suffix}"
    p.write_bytes(b"\x0a\x0a\xfe\xfe kaputt" if suffix == ".0" else b"kaputt")
    if module is uv:
        assert uv.spectra(p) == []
    elif module is chrom:
        assert chrom.channels(p) == []
    else:
        assert module.measurements(p) == []
    reader = {xrd: xrd.read, ms: ms.read_spectrum, epr: epr.read, opus: opus.read, uv: uv.load, chrom: chrom.load}[module]
    with pytest.raises((OSError, ValueError)):
        reader(p)


def test_oberflaeche_dialog_sitzung_vergleich(tmp_path, monkeypatch):
    from PySide6 import QtCore, QtWidgets

    from peakwerk import ui
    from peakwerk.ir.view import IrView
    from peakwerk.xrd.view import XrdView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    p = xrdml(tmp_path / "a.xrdml", [(10, " ".join(["4"] * 50), ""), (30, " ".join(["9"] * 50), "")])
    asked = []
    monkeypatch.setattr(ui, "choose_measurement", lambda view, path, entries, *a, **k: asked.append(entries) or "Scan 2")
    v = XrdView()
    v.open_path(p)
    assert len(asked) == 1 and v.tt[0] == 30 and v.state()["spectrum"] == "Scan 2"
    assert "Scan 2" in v.name.text() and not v.choose_button.isHidden()
    w = XrdView()
    w.restore(v.state(), p)
    w.restore({"spectrum": ""}, p)  # ältere Sitzung: erste Messung, kein Dialog
    assert len(asked) == 1 and w.tt[0] == 10
    o = opus_file(tmp_path / "b.0", [list(np.linspace(0, 1, 50)), list(np.linspace(1, 0, 50))])
    monkeypatch.setattr(ui, "choose_measurement", lambda *a, **k: "AB 2")
    ir = IrView()
    ir.open_path(o)
    assert ir.state()["spectrum"] == "AB 2" and opus.read(o)[1][0] == 0
    opus.choose(o, "")


def test_pxrd_d_und_q_spalte(tmp_path):
    """Bragg von Hand: 2θ = 2·asin(λ/2d), Q = 2π/d; Wellenlänge aus dem Kopf der Datei."""
    import math

    from peakwerk.xrd import core

    d = [4.0, 3.0, 2.0]
    want = sorted(2 * math.degrees(math.asin(1.5406 / (2 * v))) for v in d)
    for head, values in (("d (Å)", d), ("Q (1/Å)", [2 * math.pi / v for v in d])):
        path = tmp_path / "x.csv"
        path.write_text(f"Wavelength = 1.5406\n{head};Intensity\n" + "\n".join(f"{v:.6f};{i}" for i, v in enumerate(values, 1)), "utf-8")
        tt, _, info = core.read(path)
        assert tt.tolist() == pytest.approx(want, abs=1e-3) and info["wavelength"] == 1.5406
