"""Wiederholmessungen (W2): Vorschlag aus Namen, Statistik gegen Handrechnung, Mittelkurve, Vergleich = Messreihe."""

import json

import numpy as np
import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk import series, session, vergleich, wiederholung as w
from peakwerk.app import MainWindow

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


@pytest.fixture
def window():
    win = MainWindow()
    win._ask_temp = lambda: "keep"
    return win


def _uv(path, mu, step=1.0, lo=250.0, hi=700.0, scale=1.0):
    x = np.arange(lo, hi + step / 2, step)
    y = scale * np.exp(-0.5 * ((x - mu) / 25) ** 2)
    path.write_text("Wavelength (nm);Abs\n" + "\n".join(f"{a:.3f};{b:.6f}" for a, b in zip(x, y)) + "\n",
                    encoding="utf-8")
    return path


def test_vorschlag_nur_bei_eindeutigen_namen():
    assert w.suggest(["probe_1", "probe_2", "probe_3", "andere"]) == {"probe": [0, 1, 2]}
    assert w.suggest(["probe", "probe (2)", "probe (3)"]) == {"probe": [0, 1, 2]}
    assert w.suggest(["film rep1", "film rep3"]) == {"film": [0, 1]}
    assert w.suggest(["Au Wdh 2", "Au Wdh 1"]) == {"Au": [1, 0]}
    for names in (["kinetik 5 min", "kinetik 10 min"], ["x_10mM", "x_20mM"], ["film_25C", "film_30C"],
                  ["t_1", "t_2"], ["conc_1", "conc_2"], ["pH_1", "pH_2"], ["x_10", "x_20"], ["x_2", "x_3"],
                  ["x_0.5", "x_0.6"], ["daten 2024-05_1", "daten 2024-05_2"], ["a_1", "a_1"], ["probe", "probe_2"]):
        assert w.suggest(names) == {}, names


def test_statistik_gegen_handrechnung():
    # 10, 12, 17: Mittel 13, Quadratsumme 9 + 1 + 16 = 26, s = √13 = 3.6056
    s = w.stats([10, 12, None, 17, float("nan")])
    assert s.n == 3 and s.mean == pytest.approx(13) and s.sd == pytest.approx(13 ** 0.5)
    assert w.fmt(s) == "13 ± 4 (n = 3)"
    assert w.stats([5.0]) == (5.0, None, 1) and w.fmt(w.stats([5.0])) == "5.0 (n = 1)"
    assert w.stats([None]).n == 0 and w.fmt(w.stats([])) == "–"
    assert w.fmt(w.Stat(123.456, 0.123, 3)) == "123.46 ± 0.12 (n = 3)"
    assert w.fmt(w.Stat(1234.0, 56.0, 3)) == "1230 ± 60 (n = 3)"
    d = w.difference(w.Stat(20, 3, 3), w.Stat(13, 4, 3))
    assert (d.mean, d.sd) == (7, 5)


def test_grubbs_grenzen_wie_tabelle():
    # ISO 5725-2, Tabelle 4, zweiseitig 5 %: n = 4: 1.481, n = 5: 1.715, n = 10: 2.290
    for n, limit in ((4, 1.481), (5, 1.715), (10, 2.290)):
        base = list(np.linspace(-1, 1, n - 1))
        for target, hit in ((limit + 0.01, True), (limit - 0.01, False)):
            lo, hi = 0.0, 1e4
            for _ in range(100):
                mid = (lo + hi) / 2
                v = np.array(base + [mid])
                lo, hi = (mid, hi) if (mid - v.mean()) / v.std(ddof=1) < target else (lo, mid)
            if (n - 1) / n ** 0.5 > target:
                assert bool(w.outliers(base + [lo])) == hit, (n, target)
    assert w.outliers([1.0, 1.0, 100.0]) == set()


def test_mittelkurve_schrittweiten_und_ueberlappung():
    a = (np.arange(0, 11, 1.0), np.arange(0, 11, 1.0))
    b = (np.arange(2.5, 20, 2.5), np.arange(2.5, 20, 2.5) + 2)
    c = w.mean_curve([a, b])
    assert list(c.x) == [2.5, 5.0, 7.5, 10.0]  # gröbste Messung, nur gemeinsamer Bereich
    assert c.mean == pytest.approx(c.x + 1) and c.sd == pytest.approx(np.full(4, 2 ** 0.5)) and c.n == 2
    assert w.mean_curve([a, (np.arange(20.0, 30), np.zeros(10))]) is None
    assert w.mean_curve([a, (np.array([9.9, 30.0]), np.zeros(2))]) is None


def test_dls_mittel_bleibt_normiert():
    fine = np.geomspace(1, 1000, 61)
    coarse = np.geomspace(1, 1000, 31)
    share = lambda d: 100 * (g := np.exp(-0.5 * (np.log(d / 50) / 0.4) ** 2)) / g.sum()  # noqa: E731
    c = w.mean_distribution([(fine, share(fine)), (coarse, share(coarse))])
    assert c.n == 2 and len(c.x) <= 31 and c.mean.sum() == pytest.approx(100, abs=0.6)
    same = w.mean_distribution([(coarse, share(coarse)), (coarse, share(coarse))])
    assert same.mean == pytest.approx(share(coarse)) and same.lost == pytest.approx(0, abs=1e-9)
    assert w.mean_distribution([(fine, share(fine)), (fine * 1e5, share(fine))]) is None
    cut = w.mean_distribution([(coarse, share(coarse)), (coarse[15:], share(coarse)[15:])])
    assert cut.lost > 5  # Anteile außerhalb werden genannt, nicht hochnormiert


def _group(window, tmp_path):
    files = [_uv(tmp_path / "a_1.csv", 400), _uv(tmp_path / "a_2.csv", 402, 2.0), _uv(tmp_path / "a_3.csv", 407, 5.0),
             _uv(tmp_path / "b.csv", 420)]
    window.compare("uv", files)
    view = window._vergleich_dialog.view("uv")
    assert view.proposals() == {"a": [0, 1, 2]}
    assert not any(s.get("group") for s in view.samples)  # nichts still zusammengefasst
    view.list.clearSelection()
    for i in range(3):
        view.list.item(i).setSelected(True)
    view.group_selected(name="a")
    return view, files


def test_vergleich_gruppen_ausschluss_csv_sitzung(window, tmp_path):
    view, _ = _group(window, tmp_path)
    head, rows = view.table_data()
    lm = head.index("λmax / nm")
    # λmax 400, 402, 405 (5-nm-Raster: nächster Punkt zu 407 ist 405)
    assert rows[0][0] == "a" and rows[0][lm] == w.fmt(w.stats([400, 402, 405]))
    assert [r[lm] for r in rows[1:4]] == ["400.0", "402.0", "405.0"]
    assert rows[4][0] == "b" and rows[4][lm] == "420.0"
    assert rows[4][lm + 1] == w.fmt(w.difference(w.stats([420]), w.stats([400, 402, 405])), ".1f", True, False)
    view.list.item(2).setCheckState(QtCore.Qt.CheckState.Unchecked)
    head, rows = view.table_data()
    assert rows[0][lm] == w.fmt(w.stats([400, 402])) and rows[3][2] == vergleich.OUT and rows[3][lm] == "405.0"
    view.list.setCurrentRow(0)
    view.repeat.setCurrentIndex(view.repeat.findData("prep"))
    view._set_repeat()
    assert view.table_data()[1][0][3] == "neue Präparation"
    view.write_csv(tmp_path / "t.csv")
    text = (tmp_path / "t.csv").read_text(encoding="utf-8-sig")
    assert "neue Präparation" in text and "ausgeschlossen" in text
    session.save(window, tmp_path / "s.aprog")
    other = MainWindow()
    session.load(other, tmp_path / "s.aprog")
    assert [s["group"] for s in other.vergleich["uv"]["samples"]] == ["a", "a", "a", ""]
    assert other.vergleich["uv"]["repeat"] == {"a": "prep"}
    data = json.loads((tmp_path / "s.aprog").read_text(encoding="utf-8"))  # Sitzung vor W2
    for s in data["vergleich"]["uv"]["samples"]:
        s.pop("group", None)
    data["vergleich"]["uv"].pop("repeat")
    (tmp_path / "alt.aprog").write_text(json.dumps(data), encoding="utf-8")
    old = MainWindow()
    session.load(old, tmp_path / "alt.aprog")
    assert [s["group"] for s in old.vergleich["uv"]["samples"]] == [""] * 4


def test_keine_ueberlappung_meldet(window, tmp_path):
    window.compare("uv", [_uv(tmp_path / "c_1.csv", 300, lo=250, hi=350), _uv(tmp_path / "c_2.csv", 600, lo=500)])
    view = window._vergleich_dialog.view("uv")
    view.list.selectAll()
    view.group_selected(name="c")
    assert "kein gemeinsamer Messbereich" in view.info.text()


def test_messreihe_gleiche_zahlen(window, tmp_path):
    view, files = _group(window, tmp_path)
    ser = series.new()
    for p in files:
        ser["samples"].append({"name": p.stem, "files": {"uv": str(p)}, "group": "a" if p.stem != "b" else ""})
    ser["reference"] = "b"
    series.run(ser)
    head, rows = view.table_data()
    lm = head.index("λmax / nm")
    row = next(r for r in series.replicates(ser) if "stärksten" in r[2])
    assert row[3] == rows[0][lm] and "a_2: 402.0" in row[5]
    ser["samples"][2]["excluded"] = True
    row = next(r for r in series.replicates(ser) if "stärksten" in r[2])
    assert row[3] == w.fmt(w.stats([400, 402]), ".1f") and "ausgeschlossen" in row[5]
    out = series.write_reports(ser, tmp_path / "bericht")
    assert any(p.name == "wiederholungen.csv" for p in out)
    assert "Wiederholmessungen" in out[0].read_text(encoding="utf-8")


def test_ir_gruppentabelle():
    x = np.arange(400, 4000.5, 2.0)
    band = lambda c: np.exp(-0.5 * ((x - c) / 12) ** 2)  # noqa: E731
    entries = [{"name": f"p{c}", "x": x, "y": band(c), "group": g, "on": True}
               for c, g in ((1700, "a"), (1702, "a"), (1704, "a"), (1650, ""))]
    head, rows = vergleich.ir_group_table(entries)
    row = next(r for r in rows if r[0] == "1702")
    assert row[head.index("a: Mittel")] == "1702.0 ± 2.0 (n = 3)"  # erste Ziffer 2: zwei Stellen
    assert row[head.index("p1650 / cm⁻¹")] == "fehlt"
