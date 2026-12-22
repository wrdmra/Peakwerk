"""Gruppenmodell und Auswertung aus peakwerk/ir/vendor und die Zusätze von Peakwerk."""
import json
from pathlib import Path

import pytest

import peakwerk.ir as ir
from peakwerk.ir import core

DATA = Path(__file__).parent / "data" / "ir"
BEKANNT = {"aceton": "Keton", "essigsaeure": "Carbonsäure", "ethanol": "Alkohol (O-H)", "benzonitril": "Nitril",
           "toluol": "Benzolring"}


def _p(res):
    return {g["group"]: g["p"] for g in res["groups"]}


def _schraeg(path):
    """Spektrum mit schräger Grundlinie und CO2-Bande (synthetisch auf echtem Aceton)."""
    xs, ys, _ = ir.irlib.load(str(DATA / "aceton.jdx"))
    ys = [y + 0.4 * (x - xs[0]) / (xs[-1] - xs[0]) + 0.3 * max(0, 1 - abs(x - 2349) / 25) for x, y in zip(xs, ys)]
    path.write_text("ABSORBANCE\n" + "\n".join(f"{x} {y}" for x, y in zip(xs, ys)), encoding="utf-8")
    return str(path)


@pytest.mark.parametrize("name,gruppe", BEKANNT.items())
def test_bekannte_stoffe(name, gruppe):
    assert _p(ir.analyze(str(DATA / f"{name}.jdx")))[gruppe] >= 0.5


def test_atr_gruppen_aus_rohspektrum():
    d = str(DATA / "aceton.jdx")
    res = ir.analyze(d, atr=True)
    assert res["groups"] == ir.analyze(d, atr=False)["groups"]
    assert not any("--" in n for n in res["notes"])


def test_grundlinie_und_co2_gemeldet_und_nicht_doppelt(tmp_path):
    p = _schraeg(tmp_path / "s.csv")
    res = ir.analyze(p)
    assert any(n.startswith("Schräge Grundlinie") for n in res["notes"]) and ir.CO2_HINWEIS in res["notes"]
    assert not any("--" in n for n in res["notes"])
    # Grundlinie schon im Programm abgezogen: analyze_arrays korrigiert nicht noch einmal
    res = ir.analyze_arrays(*ir.irlib.load(p), formula="C3H6O")
    assert not any(n.startswith("Schräge Grundlinie") for n in res["notes"])
    assert res["formula"] == "C3H6O" and res["DBE"] == 1


def test_analyze_arrays_wie_analyze():
    d = str(DATA / "aceton.jdx")
    a, b = ir.analyze(d, formula="C3H6O"), ir.analyze_arrays(*ir.irlib.load(d), formula="C3H6O")
    assert _p(a) == _p(b) and a["notes"] == b["notes"]


def test_fragment_entries():
    res = ir.analyze(str(DATA / "aceton.jdx"))
    e = {x["group"]: x for x in core.fragment_entries(res)}["Keton"]
    metrik = json.loads(Path(ir.irlib.FG_MODEL).read_text(encoding="utf-8"))["metrics"]["Keton"]
    assert (e["precision"], e["recall"]) == (metrik["precision"], metrik["recall"])
    assert e["p"] == _p(res)["Keton"] and e["bands"] and all(isinstance(v, int) for v in e["bands"])
