"""Thermo/Galactic SPC, Bruker OPUS und JCAMP-DX (UV/Raman): synthetische Dateien nach Spezifikation."""

import struct

import numpy as np
import pytest

from peakwerk import spc
from peakwerk.ir import core as ir
from peakwerk.ir import irlib, opus
from peakwerk.raman import core as raman
from peakwerk.uv import core as uv


def make_spc(path, y, first, last, fexper=0, fxtype=1, fytype=2, flags=0, x=None, fexp=-128, nsub=1, order="<",
             ver=0x4B, ints=False):
    """Neues SPC-Format: 512-Byte-Kopf, optional x-Array, Unterdateikopf, y als Float32 bzw. skalierte Ganzzahl."""
    n = len(y)
    h = bytearray(512)
    h[0], h[1], h[2] = flags | (0x80 if x is not None else 0), ver, fexper
    struct.pack_into("b", h, 3, fexp)
    struct.pack_into(order + "Idd", h, 4, n, first, last)
    struct.pack_into(order + "I", h, 24, nsub)
    h[28], h[29] = fxtype, fytype
    body = b"" if x is None else np.asarray(x, order + "f4").tobytes()
    sub = bytearray(32)
    struct.pack_into(order + "BbHfffII", sub, 0, 0, 0, 0, 0, 0, 0, n, 0)
    if ints:
        data = np.round(np.asarray(y) / 2.0 ** (fexp - 32)).astype(order + "i4").tobytes()
    else:
        data = np.asarray(y, order + "f4").tobytes()
    spec = bytes(sub) + data
    path.write_bytes(bytes(h) + body + spec * nsub)
    return path


X = np.linspace(4000, 450, 1776)
Y = 1 + np.exp(-((X - 1715) / 20) ** 2)


def test_spc_ir_gleichmaessig(tmp_path):
    f = make_spc(tmp_path / "a.spc", Y, 4000, 450, fexper=4, fxtype=1)
    s = spc.read(f)
    assert len(s.x) == 1776 and s.x[0] == 4000 and s.x[-1] == 450
    assert np.allclose(s.y, Y, atol=1e-6)
    assert spc.method(f) == "ir" and ir.sniff(f) and not uv.sniff(f) and not raman.sniff(f)


def test_spc_ir_in_irlib(tmp_path):
    f = make_spc(tmp_path / "a.SPC", Y, 4000, 450, fexper=4, fxtype=2 - 1, fytype=spc.ABSORBANCE)
    x, y, _ = map(np.asarray, irlib.load(str(f)))
    assert x[0] == pytest.approx(450) and x[-1] == pytest.approx(4000)  # aufsteigend
    assert x[np.argmax(y)] == pytest.approx(1715, abs=3) and y.max() == 1.0 and y.min() == pytest.approx(0, abs=1e-6)


def test_spc_transmission_wird_absorbanz(tmp_path):
    t = 100 - 60 * np.exp(-((X - 1715) / 20) ** 2)
    f = make_spc(tmp_path / "t.spc", t, 4000, 450, fexper=4, fytype=spc.TRANSMITTANCE)
    x, y, _ = map(np.asarray, irlib.load(str(f)))
    assert x[np.argmax(y)] == pytest.approx(1715, abs=3)  # Minimum der Transmission = Bande


def test_spc_explizite_x_und_ganzzahl(tmp_path):
    x = np.sort(np.random.default_rng(1).uniform(200, 800, 300))
    y = np.exp(-((x - 450) / 30) ** 2)
    f = make_spc(tmp_path / "u.spc", y, x[0], x[-1], fexper=6, fxtype=3, x=x, fexp=1, ints=True)
    s = spc.read(f)
    assert np.allclose(s.x, x, atol=1e-3) and np.allclose(s.y, y, atol=1e-6)
    xu, yu = uv.load(f)
    assert xu[np.argmax(yu)] == pytest.approx(450, abs=5) and uv.sniff(f) and not ir.sniff(f)


def test_spc_msb_und_unterspektren(tmp_path):
    f = make_spc(tmp_path / "m.spc", Y, 4000, 450, fexper=4, order=">", ver=0x4C, nsub=3, flags=0x04)
    s = spc.read(f)
    assert s.nsub == 3 and np.allclose(s.y, Y, atol=1e-6) and "3 Unterspektren" in s.hint
    assert "Unterspektren" in ir.hint(f) and uv.hint(f) and raman.hint(f)


def test_spc_raman(tmp_path):
    x = np.linspace(100, 3200, 1500)
    y = 5 + 100 * np.exp(-((x - 1580) / 10) ** 2)
    f = make_spc(tmp_path / "r.spc", y[::-1], 3200, 100, fexper=10, fxtype=13, fytype=4)
    xr, yr = raman.load(f)
    assert xr[0] == 100 and xr[-1] == 3200 and xr[np.argmax(yr)] == pytest.approx(1580, abs=3)
    assert raman.sniff(f) and not ir.sniff(f) and not uv.sniff(f)
    # allgemeiner Experimenttyp, aber Raman-Einheit
    assert raman.sniff(make_spc(tmp_path / "r0.spc", y, 100, 3200, fexper=0, fxtype=13))


def test_spc_nir_und_allgemein_nm_gehoert_keinem(tmp_path):
    for t, xt in ((5, 3), (0, 3)):
        f = make_spc(tmp_path / f"n{t}.spc", Y, 1100, 2500, fexper=t, fxtype=xt)
        assert not (ir.sniff(f) or uv.sniff(f) or raman.sniff(f))


def test_spc_fehler(tmp_path):
    alt = make_spc(tmp_path / "alt.spc", Y, 4000, 450, ver=0x4D)
    with pytest.raises(ValueError, match="Altes SPC"):
        spc.read(alt)
    f = make_spc(tmp_path / "kurz.spc", Y, 4000, 450, fexper=4)
    f.write_bytes(f.read_bytes()[:900])
    with pytest.raises(ValueError, match="abgeschnitten"):
        spc.read(f)
    with pytest.raises(ValueError):
        irlib.load(str(f))
    txt = tmp_path / "x.spc"
    txt.write_text("keine SPC-Datei " * 100)
    with pytest.raises(ValueError):
        spc.read(txt)
    assert not (ir.sniff(txt) or uv.sniff(txt) or raman.sniff(txt)) and not ir.sniff(tmp_path / "gibtsnicht.spc")


# ---- OPUS

def make_opus(path, y, fxv, lxv, dxu="WN", csf=1.0, extra_blocks=()):
    """Kopf, Verzeichnis, Datenblock AB (11) mit Parameterblock (27) – Aufbau wie in der Formatbeschreibung."""
    def par(name, v):
        n = name.encode().ljust(4, b"\0")
        if isinstance(v, str):
            d = v.encode() + b"\0"
            d += b"\0" * (-len(d) % 4)
            return n + struct.pack("<HH", 2, len(d) // 2) + d
        if isinstance(v, int):
            return n + struct.pack("<HHi", 0, 2, v)
        return n + struct.pack("<HHd", 1, 4, v)
    p = b"".join([par("NPT", len(y)), par("FXV", fxv), par("LXV", lxv), par("CSF", csf), par("DXU", dxu), par("END", 0)])
    data = np.asarray(y, "<f4").tobytes() + b"\0" * 4  # OPUS hängt ein Wort an
    blocks = [((11, 4, 0, 0), data), ((27, 4, 0, 0), p), *extra_blocks]
    start = 24 + 12 * len(blocks)
    head = MAGIC_HEAD + struct.pack("<3i", 24, 40, len(blocks))
    dire, body, off = b"", b"", start
    for t, d in blocks:
        dire += bytes(t) + struct.pack("<II", len(d) // 4, off)
        body += d
        off += len(d)
    path.write_bytes(head + dire + body)
    return path


MAGIC_HEAD = b"\x0a\x0a\xfe\xfe" + struct.pack("<d", 920622.0)


def test_opus_ab(tmp_path):
    x = np.linspace(4003.5, 696.8, 2573)
    y = 0.05 + 0.2 * np.exp(-((x - 1715) / 15) ** 2)
    f = make_opus(tmp_path / "probe.0", y, 4003.5, 696.8)
    xo, yo = opus.read(f)
    assert len(xo) == 2573 and xo[0] == pytest.approx(696.8) and xo[-1] == pytest.approx(4003.5)
    assert yo[np.argmax(yo)] == pytest.approx(0.25, abs=1e-3) and xo[np.argmax(yo)] == pytest.approx(1715, abs=2)
    assert ir.sniff(f) and ir.sniff(make_opus(tmp_path / "probe.0000", y, 4003.5, 696.8))
    xi, yi, _ = map(np.asarray, irlib.load(str(f)))
    assert xi[np.argmax(yi)] == pytest.approx(1715, abs=3)


def test_opus_csf_und_kein_ab(tmp_path):
    y = np.linspace(0, 1, 50)
    assert opus.read(make_opus(tmp_path / "c.1", y, 4000, 400, csf=2.0))[1].max() == pytest.approx(2.0)
    # Interferogramm (DXU = PNT) zählt nicht
    with pytest.raises(ValueError, match="kein Absorbanzspektrum"):
        opus.read(make_opus(tmp_path / "i.0", y, 0, 49, dxu="PNT"))
    f = make_opus(tmp_path / "k.2", y, 4000, 400)
    f.write_bytes(f.read_bytes()[:150])
    with pytest.raises(ValueError):
        irlib.load(str(f))


def test_sniff_opus_negativ(tmp_path):
    csv = tmp_path / "x.csv"
    csv.write_text("4000,0.1\n3999,0.2\n")
    num = tmp_path / "text.1"
    num.write_text("kein OPUS")
    assert not (ir.sniff(csv) or ir.sniff(num) or uv.sniff(csv) or raman.sniff(csv))


# ---- JCAMP-DX

def jdx(path, dtype, xunits, ytext, first, last, yunits="ABSORBANCE"):
    path.write_text(f"##TITLE=Test\n##JCAMP-DX=4.24\n##DATA TYPE={dtype}\n##XUNITS={xunits}\n##YUNITS={yunits}\n"
                    f"##FIRSTX={first}\n##LASTX={last}\n##NPOINTS={len(ytext)}\n##XFACTOR=1\n##YFACTOR=1\n"
                    "##XYDATA=(X++(Y..Y))\n" + "\n".join(f"{first + (last - first) * i / (len(ytext) - 1):.4f} {v}"
                                                         for i, v in enumerate(ytext)) + "\n##END=\n")
    return path


def test_jcamp_uv(tmp_path):
    x = np.linspace(200, 700, 251)
    y = np.round(np.exp(-((x - 300) / 20) ** 2), 5)
    f = jdx(tmp_path / "u.jdx", "UV/VIS SPECTRUM", "NANOMETERS", y, 200, 700)
    xu, yu = uv.load(f)
    assert xu[0] == pytest.approx(200) and xu[-1] == pytest.approx(700) and xu[np.argmax(yu)] == pytest.approx(300, abs=3)
    assert uv.sniff(f) and not raman.sniff(f) and not ir.sniff(f)


def test_jcamp_raman(tmp_path):
    x = np.linspace(100, 3000, 291)
    y = np.round(10 + 90 * np.exp(-((x - 1000) / 10) ** 2), 4)
    f = jdx(tmp_path / "r.dx", "RAMAN SPECTRUM", "1/CM", y, 100, 3000, "INTENSITY")
    xr, yr = raman.load(f)
    assert xr[0] == pytest.approx(100) and xr[np.argmax(yr)] == pytest.approx(1000, abs=10)
    assert raman.sniff(f) and not uv.sniff(f) and not ir.sniff(f)


def test_jcamp_ir_bleibt_ir_und_nmr_ms_nie(tmp_path):
    y = [0.1] * 30
    f = jdx(tmp_path / "i.jdx", "INFRARED SPECTRUM", "1/CM", y, 600, 4000)
    assert ir.sniff(f) and not uv.sniff(f) and not raman.sniff(f)
    for dt in ("NMR SPECTRUM", "MASS SPECTRUM", "LINK"):
        g = jdx(tmp_path / "x.jdx", dt, "HZ", y, 1, 30)
        assert not (uv.sniff(g) or raman.sniff(g) or ir.sniff(g))
        if dt != "LINK":
            with pytest.raises(ValueError):
                uv.load(g)
            with pytest.raises(ValueError):
                raman.load(g)


def test_sniff_csv_negativ(tmp_path):
    f = tmp_path / "s.csv"
    f.write_text("nm;A\n200;0,1\n201;0,2\n")
    assert not (uv.sniff(f) or raman.sniff(f) or ir.sniff(f))
    assert uv.load(f)[0][0] == 200  # CSV-Leser unverändert
