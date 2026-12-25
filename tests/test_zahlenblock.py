"""Reine Zahlentabellen werden am Stück gelesen (``tabelle.block``): gleiches Ergebnis wie Zeile für Zeile."""

from pathlib import Path

import numpy as np
import pytest

from peakwerk import tabelle
from peakwerk.chrom import core as chrom
from peakwerk.cv import core as cv
from peakwerk.ir import core as ir
from peakwerk.ms import core as ms
from peakwerk.thermal import core as thermal

N = 1500


def _text(head: str, sep: str, dec: str = ".", extra: str = "") -> str:
    rows = (sep.join(f"{v:.4f}".replace(".", dec) for v in (400 + i * 2.5, 90 - 50 * (700 < i < 720), i % 7))
            for i in range(N))
    return head + "\n".join(rows) + "\n" + extra


FAELLE = {
    "komma": _text("Time (min),A,B\n", ",", "."),
    "semikolon_dezimalkomma": _text("Zeit/s;A;B\n", ";", ","),
    "tab": _text("Gerät 7\n\nTemperature (°C)\tMass (%)\tHeat (mW)\n", "\t", ","),
    "leerraum": _text("Potential (V) Current (A)\n", " "),
    "absteigend": "x,y\n" + "".join(f"{N - i},{i % 5}\n" for i in range(N)),
    "nan": _text("a,b,c\n", ",", ".", "nan,1,2\n"),
    "leere_zelle": _text("a,b,c\n", ",", ".", "1,,2\n"),
    "fuss": _text("a,b,c\n", ",", ".", "Ende\n"),
    "nur_kopf": "a,b\n",
}


def _alles(p: Path) -> list:
    def lies(f):
        try:
            r = f()
        except ValueError as e:
            return str(e)
        return [x.tolist() if isinstance(x, np.ndarray) else x for x in r] if isinstance(r, (tuple, list)) else r

    def tab():
        text = tabelle.lines(p)
        rez = tabelle.guess(text)
        return rez, *tabelle.columns(text, rez)

    def temp():
        a, art, segs = thermal.read(p)
        return a, art, [s.label() for s in segs]

    return [lies(f) for f in (lambda: ms.read_spectrum(p), lambda: chrom.load(p), lambda: chrom.load(p, 2),
                              lambda: chrom.channels(p), lambda: [chrom.signal_unit(p)], temp, lambda: cv.load(p),
                              lambda: [ir.sniff(p)], tab)]


@pytest.mark.parametrize("name", FAELLE)
def test_gleich_wie_zeilenweise(name, tmp_path, monkeypatch):
    p = tmp_path / f"{name}.csv"
    p.write_text(FAELLE[name], encoding="utf-8")
    neu = _alles(p)
    monkeypatch.setattr(tabelle, "block", lambda text: None)
    assert repr(neu) == repr(_alles(p))  # repr: nan in den Temperaturzeilen


def test_schneller_weg_greift_und_ergebnis_ist_eine_kopie(tmp_path):
    p = tmp_path / "a.csv"
    p.write_text(FAELLE["semikolon_dezimalkomma"], encoding="utf-8")
    b = tabelle.block(tabelle.read_text(p))
    assert b is not None and b.a.shape == (N, 3) and not b.a.flags.writeable
    x, _ = ms.read_spectrum(p)
    x[:] = 0  # Aufrufer dürfen ihr Ergebnis ändern, der Zwischenspeicher bleibt
    assert ms.read_spectrum(p)[0][-1] == 400 + 2.5 * (N - 1)
    assert tabelle.block(FAELLE["fuss"]) is None and tabelle.block(FAELLE["nan"]) is None
