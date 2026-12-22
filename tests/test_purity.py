from types import SimpleNamespace

import pytest

from peakwerk.nmr import purity
from peakwerk.nmr.core import Multiplet


def _m(c, kind, nh, integral, w=0.02):
    return Multiplet(c - w, c + w, c, kind, [7.1] if kind != "s" else [], integral, nh)


def test_ethylacetat_in_ibuprofen():
    spec = SimpleNamespace(nucleus="1H", solvent="CDCl3")
    prod = [_m(7.21, "d", 2, 20), _m(7.09, "d", 2, 20), _m(3.70, "q", 1, 10), _m(2.44, "d", 2, 20),
            _m(1.84, "m", 1, 10, 0.05), _m(1.49, "d", 3, 30), _m(0.90, "d", 6, 60)]
    etoac = [_m(4.12, "q", 0.2, 2.0), _m(2.05, "s", 0.3, 3.0), _m(1.26, "t", 0.3, 3.0)]  # 0,1 mol/mol
    res = purity.quantify(spec, prod + etoac, product_mw=206.28)
    assert [r.name for r in res] == ["Ethylacetat"]
    r = res[0]
    assert r.mol_ratio == pytest.approx(0.1) and r.mol_pct == pytest.approx(100 * 0.1 / 1.1)
    assert r.wt_pct == pytest.approx(100 * 8.811 / (206.28 + 8.811), abs=0.01)
    assert "Produktgehalt ≈ 95.9 Gew.-%" in purity.report(res)
    assert purity.quantify(spec, prod) == []
    assert purity.quantify(SimpleNamespace(nucleus="1H", solvent="D2O"), prod + etoac) == []  # keine Tabelle


def test_knopf_im_nmr_reiter():
    import os
    from pathlib import Path

    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6 import QtWidgets

    from peakwerk.app import MainWindow

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    w = MainWindow()
    v = w.views[0]
    assert v.residuals_text().startswith("Zuerst")
    w.views[0].open_path(Path(__file__).parent / "data")
    v.list.setCurrentRow(next(i for i, d in enumerate(v.sets) if hasattr(d, "mults") and d.spec.nucleus == "1H"))
    v.auto_all()
    v.ds.mults.append(_m(5.30, "s", None, 0.0))  # Dichlormethan: 0,05 mol je mol Produkt
    unit = sum(m.integral for m in v.ds.mults if m.nh) / sum(m.nh for m in v.ds.mults if m.nh)
    v.ds.mults[-1].integral = 0.1 * unit
    v.smiles.setText("CC(C)Cc1ccc(cc1)C(C)C(=O)O")
    txt = v.residuals_text()
    assert txt.startswith("Dichlormethan (5.30 ppm): 0.050 mol/mol") and "Gew.-%" in txt


def test_ch3_triplett_ist_kein_hexan():
    """MC047_9: Butylkette des Produkts (0.89 t 3H, 1.20–1.38 m 4H) passt auf „n-Hexan/Fett“ – nur unsicher."""
    spec = SimpleNamespace(nucleus="1H", solvent="CDCl3")
    mults = [_m(6.14, "d", 1, 10), _m(2.47, "m", 2, 20), _m(1.29, "m", 4, 40, 0.09), _m(0.89, "t", 3, 30)]
    res = purity.quantify(spec, mults, 200.0)
    assert len(res) == 1 and res[0].doubtful and res[0].wt_pct is None
    txt = purity.report(res)
    assert txt.startswith("unsicher – n-Hexan/Fett") and "Produktgehalt" not in txt


def test_dmso_d6():
    """Gleiche Probe in DMSO-d6: Ethylacetat bei 4.03/1.99/1.17 (Fulmer), Wasser 3.33 zählt nicht als Lösungsmittelrest."""
    spec = SimpleNamespace(nucleus="1H", solvent="DMSO")
    prod = [_m(7.21, "d", 2, 20), _m(7.09, "d", 2, 20), _m(2.44, "d", 2, 20), _m(0.90, "d", 6, 60)]
    etoac = [_m(4.03, "q", None, 4.0), _m(1.99, "s", None, 6.0), _m(1.17, "t", None, 6.0)]
    res = purity.quantify(spec, prod + etoac, product_mw=206.28)
    assert [r.name for r in res] == ["Ethylacetat"] and res[0].ppm == 4.03
    assert res[0].mol_ratio == pytest.approx(0.2)
    # dieselben Linien in CDCl3 sind kein Ethylacetat
    assert purity.quantify(SimpleNamespace(nucleus="1H", solvent="CDCl3"), prod + etoac) == []
