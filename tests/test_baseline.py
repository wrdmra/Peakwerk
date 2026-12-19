"""Vergleichsbasis 1.11.0: gespeicherter Stand für Ibuprofen; Abweichungen werden getrennt gemeldet."""
import copy
import json
import os
from pathlib import Path

import pytest

from peakwerk.nmr import baseline

DATA = Path(__file__).parent / "data"
BASIS = json.loads((DATA / "baseline" / "ibuprofen_1h.json").read_text(encoding="utf-8"))[0]


def test_ibuprofen_matches_stored_baseline():
    d = baseline.compare(BASIS, baseline.snapshot(DATA / "ibuprofen_1h"))
    assert d == {"integrals": [], "only_old": [], "only_new": [], "missing": [], "wrong": []}


def test_differences_are_reported_separately():
    new = copy.deepcopy(BASIS)
    new["signals"][-1]["nh"] = 3.0  # 0,90 ppm: 6 H → 3 H
    del new["signals"][0]
    new["signals"].append({"center": 5.0, "lo": 4.98, "hi": 5.02, "kind": "s", "integral": 1.0, "nh": 1.0})
    new["fragments"] = ["Isobutyl", "Phenyl"]
    d = baseline.compare(BASIS, new)
    assert d["integrals"] == [(0.9007, "d", 6.02, "d", 3.0)]
    assert d["only_old"] == [7.223] and d["only_new"] == [5.0]
    assert d["missing"] == ["CH3–CH", "para-disubstituierter Aromat"] and d["wrong"] == ["Phenyl"]
    assert "Fragment falsch/zusätzlich: Phenyl" in baseline.text("x", d)
    assert baseline.compare(BASIS, new, expected={"Isobutyl"})["wrong"] == ["Phenyl"]


def test_refdata_against_local_baseline():
    """Grenzfälle p-Kresol, Leucin, Phenylalanin: Basis lokal mit ``python -m peakwerk.nmr.baseline`` erzeugen
    und unter ``PEAKWERK_REFDATA/basis.json`` ablegen (Rohdaten nicht im Repository)."""
    root = Path(os.environ.get("PEAKWERK_REFDATA") or os.environ.get("APROGRAM_REFDATA")  # alter Name als Rückfall
           or next((p for p in (Path(__file__).parents[2] / "peakwerk_refdata", Path(__file__).parents[2] / "aprogram_refdata") if p.exists()),
                   Path(__file__).parents[2] / "peakwerk_refdata"))
    if not (root / "basis.json").exists():
        pytest.skip(f"Keine lokale Vergleichsbasis: {root / 'basis.json'}")
    for old in json.loads((root / "basis.json").read_text(encoding="utf-8")):
        if (root / old["name"] / "acqus").exists():
            d = baseline.compare(old, baseline.snapshot(root / old["name"]))
            assert not any(d.values()), baseline.text(old["name"], d)

# Gemeinsame Spektrenbasislinie: unabhängige Tests neben der historischen NMR-Vergleichsbasis.
def test_spektrenbasislinie():
    import numpy as np
    from peakwerk import baseline as bl
    rng = np.random.default_rng(42)
    x = np.linspace(0, 100, 1001)
    true = .08 + .001*x + .00001*x*x
    bands = np.exp(-.5*((x-28)/2)**2) + .8*np.exp(-.5*((x-72)/3)**2)
    y = true + bands + rng.normal(0,.001,len(x))
    old = y.copy()
    for method in ("poly", "arpls"):
        corr, base = bl.subtract(x,y,method=method,exclude=[(19,38),(58,86)])
        assert np.max(abs(base-true)) < .02
        assert np.trapezoid(corr,x) >= .98*np.trapezoid(bands,x)
        assert np.array_equal(y,old)
    assert np.allclose(bl.estimate(x[::-1], y[::-1], method="poly"), bl.estimate(x,y,method="poly")[::-1])


def test_spektrenbasislinie_anker_und_fehler():
    import numpy as np
    from peakwerk import baseline as bl
    x = np.linspace(0,10,101)**1.2
    y = 2*x+1 + np.exp(-((x-5)/.2)**2)
    assert np.allclose(bl.estimate(x,y,"anchors",anchors=[(x[0],1),(x[-1],2*x[-1]+1)]), 2*x+1)
    with pytest.raises(ValueError):
        bl.estimate(x[:5], y[:5])
    y[10]=np.nan
    with pytest.raises(ValueError):
        bl.estimate(x,y)

def test_arpls_exponentieller_untergrund():
    import numpy as np
    from peakwerk import baseline as bl
    x=np.linspace(0,100,1001)
    true=.4*np.exp(-x/35)+.05
    signal=np.exp(-.5*((x-28)/2)**2)+.8*np.exp(-.5*((x-72)/3)**2)
    y=true+signal+np.random.default_rng(42).normal(0,.001,len(x))
    corrected, estimated=bl.subtract(x,y)
    assert np.max(abs(estimated-true))<.02
    assert np.trapezoid(corrected,x)>=.98*np.trapezoid(signal,x)
