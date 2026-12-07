"""Probe gesamt prüfen: Ibuprofen-NMR (1H + 13C) gegen synthetische IR-Spektren."""
import math
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402

import pytest  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from aprogram import crosscheck  # noqa: E402
from aprogram.app import MainWindow  # noqa: E402
from aprogram.nmr import core  # noqa: E402

DATA = Path(__file__).parent / "data"
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"


def _ir(co: bool) -> str:
    out = []
    for i in range(1800):
        x = 400 + 2 * i
        t = 1 - 0.6 * math.exp(-((x - 2900) / 280) ** 2) - 0.5 * math.exp(-((x - 1250) / 20) ** 2)
        if co:
            t -= 0.8 * math.exp(-((x - 1710) / 15) ** 2)
        out.append(f"{x},{t:.4f}")
    return "\n".join(out)


@pytest.fixture
def win():
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    w.open_path(DATA)
    nmr = w.views[0]
    for d in nmr.sets:
        if hasattr(d, "mults") and d.spec.nucleus in ("1H", "13C"):
            if d.spec.nucleus == "1H":
                d.mults = core.auto_analyse(d.spec)
            else:
                d.peaks = core.pick_peaks(d.spec)
    return w


def _bad(findings):
    return [f for f in findings if f.status == crosscheck.BAD]


def test_kern_saeure_ok_und_ohne_co_widerspruch():
    h = core.auto_analyse(core.load(DATA / "ibuprofen_1h"))
    s = core.load(DATA / "ibuprofen_13c")
    c = [p.ppm for p in core.drop_solvent(s, core.pick_peaks(s))]
    acid = [{"group": "Carbonsäure", "p": 0.9, "evidence": []}]
    assert not _bad(crosscheck.check(h, c, acid, IBU))
    oh = [{"group": "Alkohol (O-H)", "p": 0.9, "evidence": []}]
    bad = _bad(crosscheck.check(h, c, oh))
    assert [f.topic for f in bad] == ["C=O"]
    assert "[Widerspruch]" in crosscheck.report(crosscheck.check(h, c, oh))
    assert crosscheck.check(h, None, None, "CCO")[-1].status == crosscheck.BAD  # H-Bilanz Ethanol vs. Ibuprofen


def test_gui_gesamt(win):
    ir = win.views[1]
    ir.paste_clipboard(_ir(True))
    ir.analyse()
    assert "0 Widerspruch" in win.crosscheck_text()
    ir.paste_clipboard(_ir(False))
    ir.analyse()
    txt = win.crosscheck_text()
    assert "[Widerspruch] C=O" in txt and "1 Widerspruch" in txt


def test_unexpected_ir_group_needs_high_p():
    def status(p):
        f = [x for x in crosscheck.check(None, None, [{"group": "Amin sekundär (NH)", "p": p}], "CC(=O)O")
             if x.topic == "IR N–H"]
        return f[0].status
    assert status(0.6) == crosscheck.HINT and status(0.95) == crosscheck.BAD


def test_hrms_in_crosscheck():
    ibu = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
    f = crosscheck.check(smiles=ibu, hrms=("", "[M+Na]+", 229.1201))
    assert f[-1].topic == "HRMS" and f[-1].status == crosscheck.OK
    f = crosscheck.check(smiles=ibu, hrms=("C13H18O3", "[M+Na]+", 229.1201))
    assert [x.status for x in f if x.topic.startswith("HRMS")] == [crosscheck.BAD, crosscheck.BAD]


def test_ea_in_crosscheck():
    ibu = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
    f = crosscheck.check(smiles=ibu, ea=("", {"C": 75.52, "H": 8.91}, ""))
    assert f[-1].topic == "Elementaranalyse" and f[-1].status == crosscheck.OK
    f = crosscheck.check(smiles=ibu, ea=("", {"C": 75.52, "H": 8.91}, "0.5 H2O"))
    assert f[-1].status == crosscheck.BAD and "C +2.99" in f[-1].text
