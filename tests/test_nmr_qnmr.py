"""qNMR-Unsicherheit: Vorgabe für ``peakwerk.nmr.qnmr`` (Tests zuerst)."""
import math

import numpy as np
import pytest

from peakwerk.nmr import qnmr as q
from peakwerk.nmr.core import qnmr_content

BASIS = dict(i_a=2.0, n_a=2, mw_a=180.16, w_a=20.0, i_s=1.0, n_s=2, mw_s=116.07, w_s=10.0, p_s=99.9)


def test_ohne_unsicherheit_nur_gehalt():
    r = q.qnmr_uncertainty(**BASIS)
    assert r.content == pytest.approx(qnmr_content(**BASIS))
    assert r.u == 0.0 and r.expanded == 0.0 and r.k == 2.0
    assert set(r.shares) == set(q.PARTS) and all(v == 0.0 for v in r.shares.values())


def test_eine_groesse():
    r = q.qnmr_uncertainty(**BASIS, u_i_a=0.01)
    assert r.u == pytest.approx(r.content * 0.01)
    assert r.expanded == pytest.approx(2 * r.u)
    assert r.shares["i_a"] == pytest.approx(1.0) and r.shares["w_s"] == 0.0


def test_quadratische_summe_und_anteile():
    r = q.qnmr_uncertainty(**BASIS, u_i_a=0.03, u_w_a=0.004, u_p_s=0.0005, k=3)
    rel = math.sqrt(0.03**2 + 0.004**2 + 0.0005**2)
    assert r.u == pytest.approx(r.content * rel)
    assert r.expanded == pytest.approx(3 * r.u) and r.k == 3
    assert r.shares["i_a"] == pytest.approx(0.03**2 / rel**2)
    assert sum(r.shares.values()) == pytest.approx(1.0)


def test_gegen_monte_carlo():
    rel = dict(i_a=0.02, i_s=0.01, w_a=0.003, w_s=0.003)
    rng = np.random.default_rng(1)
    v = {k: BASIS[k] * (1 + rng.normal(scale=rel[k], size=200000)) if k in rel else BASIS[k] for k in BASIS}
    sd = float(np.std(v['i_a'] / v['i_s'] * v['n_s'] / v['n_a'] * v['mw_a'] / v['mw_s'] * v['w_s'] / v['w_a'] * v['p_s']))
    r = q.qnmr_uncertainty(**BASIS, u_i_a=0.02, u_i_s=0.01, u_w_a=0.003, u_w_s=0.003)
    assert r.u == pytest.approx(sd, rel=0.02)


def test_fehlerfaelle():
    with pytest.raises(ValueError):
        q.qnmr_uncertainty(**BASIS, u_i_a=-0.01)
    with pytest.raises(ValueError):
        q.qnmr_uncertainty(**BASIS, k=0)
    with pytest.raises(ValueError):
        q.qnmr_uncertainty(**{**BASIS, "w_a": 0})
