import json
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import pytest  # noqa: E402

from peakwerk import series  # noqa: E402
from peakwerk.chrom import core, quant  # noqa: E402

# Miller & Miller, Statistics and Chemometrics for Analytical Chemistry, 6. Aufl., Beispiele 5.1–5.6 (Fluorescein):
# c / pg mL⁻¹ 0…12, Intensität wie unten. Lehrbuch: b = 1,93, a = 1,52, s_y/x = 0,4329; für y0 = 2,9 / 13,5 / 23,0:
# x0 = 0,72 / 6,21 / 11,13, s_x0 = 0,26 / 0,24 / 0,26, 95 % (t = 2,57, 5 Freiheitsgrade) ±0,68 / 0,62 / 0,68.
# Von Hand: Σ(x − 6)² = 112, ȳ = 13,1; für y0 = 13,5: s_x0 = 0,4329/1,9304 · √(1 + 1/7 + 0,4²/(1,9304²·112)) = 0,2397.
CONC = [0, 2, 4, 6, 8, 10, 12]
SIGNAL = [2.1, 5.0, 9.0, 12.6, 17.3, 21.0, 24.7]
MM = {"name": "Fluorescein", "rt": 5.0, "window": 0.2, "points": [list(p) for p in zip(CONC, SIGNAL)]}


def _peak(rt, area):
    return core.Peak(rt, rt - 0.1, rt + 0.1, 1.0, area)


@pytest.mark.parametrize("y0, x0, s_x0, half", [(2.9, 0.72, 0.26, 0.68), (13.5, 6.21, 0.24, 0.62),
                                                (23.0, 11.13, 0.26, 0.68)])
def test_miller_and_miller(y0, x0, s_x0, half):
    cal, x, y = quant.fit(MM, False)
    assert (cal.slope, cal.intercept, cal.s_y) == pytest.approx((1.93, 1.52, 0.4329), abs=0.005)
    assert quant.read_off(cal, x, y, y0) == pytest.approx((x0, s_x0, half), abs=0.006)
    assert cal.lod == pytest.approx(3.3 * 0.4329 / 1.9304, abs=0.001)  # 0,740
    assert cal.loq == pytest.approx(10 * 0.4329 / 1.9304, abs=0.003)  # 2,243


def test_content_flags_and_dilution():
    method = {"unit": "µg/mL", "istd": "", "substances": [MM]}
    r, = quant.quantify(method, [_peak(5.05, 13.5)], dilution=10)
    assert (r.value, r.half) == pytest.approx((62.1, 6.2), abs=0.1) and r.notes == []
    assert quant.exp_part([r], method) == f"; content: Fluorescein {quant.text(r, 'µg/mL')} (95% CI, external standard calibration)"
    flags = lambda area: quant.quantify(method, [_peak(5.0, area)])[0].notes  # noqa: E731
    assert flags(2.9) == ["unter Nachweisgrenze"]  # x0 = 0,72 < LOD 0,74
    assert flags(4.0) == ["unter Bestimmungsgrenze"]  # x0 = 1,28
    assert flags(30.0) == ["außerhalb des Kalibrierbereichs"]
    r = quant.quantify(method, [_peak(5.0, 4.0)])[0]
    assert quant.exp_part([r], method) == ""  # unter LOQ: nicht in den Experimentalteil
    assert quant.quantify(method, [_peak(9.0, 13.5)])[0].notes == ["kein Peak im Zeitfenster"]
    assert "Verdünnungsfaktor" in quant.quantify(method, [_peak(5.0, 13.5)], dilution=0)[0].notes[0]
    for bad in ([[1, 2], [2, 4]], [[1, float("nan")], [2, 4], [3, 6]], [[1, 6], [2, 4], [3, 2]], [[-1, 2], [2, 4], [3, 6]]):
        r, = quant.quantify({**method, "substances": [{**MM, "points": bad}]}, [_peak(5.0, 3.0)])
        assert r.value is None and r.notes


def test_internal_standard_by_hand():
    # c_IS = 0,5, A_IS = 100; Verhältnisse x = 1, 2, 3 und y = 1,1, 1,9, 3,0:
    # b = Sxy/Sxx = 1,9/2 = 0,95, a = 2 − 0,95·2 = 0,1; Residuen 0,05, −0,1, 0,05 → s_y/x = √0,015 = 0,12247.
    # Probe A/A_IS = 2,0 → x0 = 2; s_x0 = 0,12247/0,95 · √(1 + 1/3) = 0,14886; t(0,975; 1) = 12,706 → ±1,8915.
    # Gehalt = x0 · c_IS(0,5) · Verdünnung(10) = 10,0 ± 9,457.
    points = [[c, a, 0.5, 100] for c, a in ((0.5, 110), (1.0, 190), (1.5, 300))]
    method = {"unit": "mg/mL", "istd": "IS", "substances": [
        {"name": "A", "rt": 3.0, "window": 0.1, "points": points},
        {"name": "IS", "rt": 6.0, "window": 0.1, "points": []}]}
    peaks = [_peak(3.0, 160.0), _peak(6.0, 80.0)]
    r, = quant.quantify(method, peaks, dilution=10, istd_conc=0.5)
    assert (r.value, r.half) == pytest.approx((10.0, 9.457), abs=0.002)
    assert "ISTD-Konzentration" in quant.quantify(method, peaks)[0].notes[0]
    assert "internen Standards" in quant.quantify(method, peaks[:1], istd_conc=0.5)[0].notes[0]
    two = {**method, "substances": [{**method["substances"][0], "points": [[1, 2], [2, 4], [3, 6]]},
                                    method["substances"][1]]}
    assert "ohne ISTD" in quant.quantify(two, peaks, istd_conc=0.5)[0].notes[0]


def test_each_peak_once():
    subs = [{"name": "a", "rt": 5.0, "window": 0.5}, {"name": "b", "rt": 5.2, "window": 0.5}]
    peaks = [_peak(5.15, 1), _peak(4.9, 2)]
    found = quant.assign(peaks, subs)
    assert found["b"] is peaks[0] and found["a"] is peaks[1]


T = np.arange(0, 10, 0.005)


def _csv(path, area, second=None):
    """Gauß-Peak bei 5 min mit Fläche ``area`` (Signal·s); optional zweite Signalspalte."""
    g = lambda a: a / 60 / (0.05 * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((T - 5) / 0.05) ** 2)  # noqa: E731
    cols = [T, g(area)] + ([g(second)] if second else [])
    head = "Zeit (min);254 nm" + (";280 nm" if second else "")
    path.write_text(head + "\n" + "\n".join(";".join(f"{v:.6f}" for v in row) for row in zip(*cols)), encoding="utf-8")
    return path


def test_channels(tmp_path):
    two = _csv(tmp_path / "one.csv", 13.5)
    assert core.channels(two) == []
    multi = _csv(tmp_path / "two.csv", 13.5, second=40.0)
    assert core.channels(multi) == [(1, "254 nm"), (2, "280 nm")]
    assert core.load(multi)[1].max() * 3 < core.load(multi, 2)[1].max() * 1.1
    with pytest.raises(ValueError, match="Spalte 6"):
        core.load(multi, 5)
    f = tmp_path / "comma.csv"
    f.write_text("t,a,b\n0,1,2\n1,3,4\n2,5,6\n", encoding="utf-8")
    assert core.load(f, 2)[1].tolist() == [2, 4, 6] and core.load(f)[1].tolist() == [1, 3, 5]


def test_series_content_and_recalculation(tmp_path):
    _csv(tmp_path / "A_hplc.csv", 13.5)
    ser = series.new()
    ser["samples"] = [{"name": "A", "files": {"chrom": str(tmp_path / "A_hplc.csv")}, "excluded": False, "note": ""}]
    ser["template"]["chrom"]["quant"] = {"unit": "µg/mL", "istd": "", "substances": [json.loads(json.dumps(MM))]}
    assert series.run(ser) == 1 and series.run(ser) == 0
    a = ser["samples"][0]
    name, value, half, unit, note = a["results"]["chrom"]["content"][0]
    assert (name, unit, note) == ("Fluorescein", "µg/mL", "") and value == pytest.approx(6.21, abs=0.03)
    assert "Fluorescein 6.2" in series.table(ser)[0][series.TABLE_HEAD.index("Gehalt (HPLC/GC)")] and len(series.table(ser)[0]) == len(series.TABLE_HEAD)
    ser["template"]["chrom"]["quant"]["substances"][0]["points"][-1][1] = 30.0  # neue Kalibrierung
    assert series.run(ser) == 1 and a["results"]["chrom"]["content"][0][1] < value
    a["template"] = {"chrom": {"dilution": 100.0}}
    assert series.run(ser) == 1 and a["results"]["chrom"]["content"][0][1] > 100
    a["template"] = {"chrom": {"dilution": 1e-4}}
    ser["template"]["chrom"]["channel"] = 4
    series.run(ser)
    assert a["status"]["chrom"].startswith("Fehler")


def test_view_session_project(tmp_path):
    from PySide6 import QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import session
    from peakwerk.chrom.view import ChromView

    sample = _csv(tmp_path / "probe.csv", 13.5, second=40.0)
    other = _csv(tmp_path / "standard.csv", 21.0)
    v = ChromView()
    v.open_path(sample)
    assert v.table.columnCount() == 7 and v.channel.count() == 2 and "254 nm" in v.name.text()
    v.quantify_dialog()
    d = v._quant_dialog
    v.table.setCurrentCell(0, 0)
    d.add_from_peak()
    assert v.table.columnCount() == 9 and v.table.item(0, 7).text() == "Substanz 1"
    d.pts.blockSignals(False)
    app.clipboard().setText("\n".join(f"{c}\t{s}".replace(".", ",") for c, s in zip(CONC, SIGNAL)))
    d.paste()
    assert "R²" in d.result.text() and v.results[0].value == pytest.approx(6.21, abs=0.03)
    assert "content: Substanz 1" in v.exp_line() and any(t[0] == "Substanz 1" for t in v.metrics.items)
    d.conc.setValue(6.0)
    d.take_peak()
    assert len(v.quant["substances"][0]["points"]) == 8
    d.subs.item(0, 0).setText("Fluorescein")
    assert v.table.item(0, 7).text() == "Fluorescein"

    v.add_overlay(other)
    v.normalize.setChecked(True)
    v.offset.setChecked(True)
    assert v.overlays[0]["curve"].getData()[1].max() > v.y.max()  # normiert und versetzt
    assert v.path == sample and len(v.peaks) == 1
    v.channel.setCurrentIndex(1)
    assert v.peaks[0].area == pytest.approx(40.0, rel=0.02)

    state = json.loads(json.dumps(v.state()))
    w = ChromView()
    w.restore(state, sample)
    assert w.quant == v.quant and w.column() == 2 and len(w.overlays) == 1 and w.normalize.isChecked()
    assert w.exp_line() == v.exp_line()
    assert {str(other)} == {s[k] for s, k in session._sources({"nmr": [], "chrom": state}) if s is not state}
    state["overlays"][0]["path"] = str(tmp_path / "weg.csv")
    w.restore(state, sample)
    assert len(w.overlays) == 1 and w.state()["overlays"][0]["path"].endswith("weg.csv")  # Verweis bleibt
    w.restore({}, sample)  # alte Sitzung
    assert w.overlays == [] and w.quant == quant.empty() and w.table.columnCount() == 7
    w.overlay_list.clear()


def test_project_copy_and_series_amounts(tmp_path, monkeypatch):
    from PySide6 import QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import app as main, session
    from peakwerk.series_view import SeriesDialog

    (tmp_path / "quelle").mkdir()
    sample, other = _csv(tmp_path / "quelle" / "probe_hplc.csv", 13.5), _csv(tmp_path / "quelle" / "std.csv", 21.0)
    monkeypatch.setenv("PEAKWERK_SMOKE", "1")  # sonst fragt close() modal nach Speichern
    w = main.MainWindow()
    chrom = w.views[4]
    chrom.open_path(sample)
    chrom.add_overlay(other)
    chrom.quant = {"unit": "mg/mL", "istd": "", "substances": [json.loads(json.dumps(MM))]}
    chrom.quant_changed()
    project = session.export_project(w, tmp_path / "projekt")
    sample.unlink(), other.unlink()
    assert session.load(w, project) == []
    chrom = w.views[4]
    assert chrom.overlays[0]["curve"] is not None and chrom.overlays[0]["path"].is_relative_to(tmp_path / "projekt")
    assert chrom.results[0].value == pytest.approx(6.21, abs=0.03)

    w.series["samples"] = [{"name": "A", "files": {"chrom": str(chrom.path)}, "excluded": False, "note": ""}]
    d = SeriesDialog(w)
    d.take_template()
    assert w.series["template"]["chrom"]["quant"] == chrom.quant and "Fluorescein (mg/mL)" in d.template.toolTip()
    d.table.selectRow(0)
    d.set_sample_amounts(values=(5.0, 0.0))
    d.run()
    assert w.series["samples"][0]["results"]["chrom"]["content"][0][1] == pytest.approx(31.05, abs=0.2)
    d.apply_to_selection()
    w.close()
    app.processEvents()


@pytest.mark.parametrize("p", [1, 2])
def test_gewichtete_gerade_gegen_unabhaengige_rechnung(p):
    """Gegen Normalgleichungen und Fehlerfortpflanzung mit Matrizen (ohne die Formeln des Kerns)."""
    x = np.array([0.1, 0.5, 1, 5, 10, 50.0])
    y = np.array([0.23, 1.02, 2.11, 9.7, 20.9, 97.0])
    w = x ** -float(p)
    w /= w.mean()
    a = np.column_stack((np.ones_like(x), x))
    normal = np.linalg.inv(a.T @ (w[:, None] * a))
    coef = normal @ a.T @ (w * y)
    s2 = np.sum(w * (y - a @ coef) ** 2) / (len(x) - 2)
    cal = quant.regress(x, y, p)
    assert (cal.intercept, cal.slope) == pytest.approx(tuple(coef))
    y0 = 4.0
    x0 = (y0 - coef[0]) / coef[1]
    grad = np.array([-1, -x0]) / coef[1]  # d x0 / d(a, b)
    w0 = x0 ** -float(p) / np.mean(x ** -float(p))
    var = s2 / w0 / coef[1] ** 2 + s2 * grad @ normal @ grad
    got = quant.read_off(cal, x, y, y0, p=p)
    assert got[:2] == pytest.approx((x0, np.sqrt(var)))
    # relative Abweichungen: am unteren Ende kleiner als ungewichtet
    plain = quant.regress(x, y)
    assert np.abs(quant.relative(cal, x, y)).sum() < np.abs(quant.relative(plain, x, y)).sum()


def test_gewichtung_nullpunkt_und_vorgabe():
    s = {"name": "a", "points": [[0, 0.1], [1, 2.0], [2, 4.1], [4, 7.9]]}
    with pytest.raises(ValueError, match="größer als null"):
        quant.fit(s, False, 1)
    assert list(quant.compare(s, False)) == [0]
    assert quant.fit(s, False)[0] == quant.fit(s, False, 0)[0]
