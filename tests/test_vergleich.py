"""Proben vergleichen: Werte wie in der Einzelauswertung, Ablage gemischter Dateien, Sitzung, Temp-Ordner."""

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk import session, vergleich
from peakwerk.app import DlsView, MainWindow, PlView, UvView, settings

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def _write(path, x, y, head, sep=";"):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(head + "\n" + "\n".join(f"{a:.3f}{sep}{b:.5f}" for a, b in zip(x, y)) + "\n", encoding="utf-8")
    return path


def _gauss(x, mu, s):
    return np.exp(-0.5 * ((x - mu) / s) ** 2)


def _dls(path, mu):
    d = np.geomspace(1, 1000, 60)
    return _write(path, d, 10 * _gauss(np.log(d), np.log(mu), 0.3), "Size (d.nm);Intensity (Percent)")


def _uv(path, mu):
    x = np.arange(250, 700.5, 1.0)
    return _write(path, x, _gauss(x, mu, 25), "Wavelength (nm);Abs")


def _pl(path, mu):
    x = np.arange(400, 700.5, 1.0)
    return _write(path, x, 500 * _gauss(x, mu, 20), "Wavelength (nm);Emission")


def _ir(path, bands):
    x = np.arange(400, 4000.5, 2.0)
    y = sum(h * _gauss(x, c, 12) for c, h in bands)
    return _write(path, x, y, "Wavenumber (cm-1);Absorbance")


@pytest.fixture
def window():
    w = MainWindow()
    w._ask_temp = lambda: "keep"
    return w


def test_werte_wie_im_reiter(tmp_path, window):
    files = {"dls": [_dls(tmp_path / "alt.csv", 50), _dls(tmp_path / "neu.csv", 80)],
             "uv": [_uv(tmp_path / "u1.csv", 400), _uv(tmp_path / "u2.csv", 420)],
             "pl": [_pl(tmp_path / "p1.csv", 500), _pl(tmp_path / "p2.csv", 530)]}
    for method, paths in files.items():
        window.compare(method, paths)
    dlg = window._vergleich_dialog
    head, rows = dlg.view("dls").table_data()

    for i, p in enumerate(files["dls"]):
        v = DlsView()
        v.open_path(p)
        assert rows[i][1] == f"{v.st.mode:.1f}" and rows[i][7] == f"{v.st.d50:.1f}"
    assert rows[0][2] == "" and float(rows[1][2]) == pytest.approx(float(rows[1][1]) - float(rows[0][1]), abs=0.1)
    _, rows = dlg.view("uv").table_data()
    for i, p in enumerate(files["uv"]):
        v = UvView()
        v.open_path(p)
        assert rows[i][1] == f"{max(v.bands, key=lambda b: b.a).nm:.1f}"
        assert f"{rows[i][3]} nm" in v.metrics.text()  # Kante wie in der Kachel
    _, rows = dlg.view("pl").table_data()
    for i, p in enumerate(files["pl"]):
        v = PlView()
        v.open_path(p)
        assert rows[i][1] == f"{v.em[0].nm:.1f}" and rows[i][3] == v.table.item(0, 2).text()
    assert rows[1][2] == "+30.0"
    assert window.vergleich["pl"]["norm"] == "max"
    assert max(dlg.view("pl").plot.listDataItems()[0].yData) == pytest.approx(1)


def test_ir_banden_zugeordnet_neu_und_verschwunden(tmp_path, window):
    a = _ir(tmp_path / "a.csv", [(1700, 1.0), (1400, 0.8), (1000, 0.5)])
    b = _ir(tmp_path / "b.csv", [(1706, 1.0), (1000, 0.5), (2500, 0.7)])
    window.compare("ir", [a, b])
    head, rows = window._vergleich_dialog.view("ir").table_data()
    assert head[0] == "a / cm⁻¹"
    assert rows == [["–", "2500", "neu"], ["1700", "1706", "+6"], ["1400", "fehlt", "–"], ["1000", "1000", "+0"]]
    from peakwerk.ir import analyze

    assert [r[0] for r in rows if r[0] != "–"] == [str(p["cm-1"]) for p in analyze(str(a), 0.05)["peaks"]][::-1]


def test_nicht_bestimmbar_bleibt_strich():
    x = np.linspace(400, 700, 100)
    head, rows = vergleich.table("pl", [("flach", x, np.zeros_like(x))])
    assert rows == [["flach", "–", "", "–", ""]]


def test_cary_auswahl_ohne_basislinie(tmp_path, window, monkeypatch):
    from peakwerk import vergleich_view

    x = np.arange(300, 600.0, 2.0)
    p = tmp_path / "cary.csv"
    p.write_text("Baseline 100%T,,Probe A,,\nWavelength (nm),%T,Wavelength (nm),Abs,\n"
                 + "\n".join(f"{a},100.0,{a},{b:.4f}," for a, b in zip(x, _gauss(x, 450, 20))), encoding="cp1252")
    seen = []

    def choose(_parent, _path, names):
        seen.append(vergleich.preselected(names))
        return seen[-1]

    monkeypatch.setattr(vergleich_view, "choose_spectra", choose)
    window.compare("uv", [p])
    assert seen == [["Probe A"]]
    assert [s["spectrum"] for s in window.vergleich["uv"]["samples"]] == ["Probe A"]


def test_ablage_gemischt_gruppiert(tmp_path, window):
    d = [_dls(tmp_path / "d1.csv", 40), _dls(tmp_path / "d2.csv", 90)]
    i = [_ir(tmp_path / "i1.csv", [(1700, 1)]), _ir(tmp_path / "i2.csv", [(1650, 1)])]
    single = _pl(tmp_path / "p.csv", 520)
    asked = []
    window._ask_compare = lambda groups: asked.append({m: len(ps) for m, ps in groups.items()}) or "compare"
    opened = []
    window.open_path = lambda p: opened.append(p) or True
    window.open_paths(d + i + [single])
    assert asked == [{"dls": 2, "ir": 2}] and opened == [single]
    assert {m: len(e["samples"]) for m, e in window.vergleich.items()} == {"dls": 2, "ir": 2}

    window.open_paths([d[0]])  # eine Datei: keine Frage
    assert len(asked) == 1 and opened[-1] == d[0]
    window._ask_compare = lambda groups: None
    opened.clear()
    window.open_paths(d)
    assert opened == []
    window._ask_compare = lambda groups: "single"
    window.open_paths(d)
    assert opened == d


def test_sitzung_und_projektkopie(tmp_path, window):
    paths = [_dls(tmp_path / "roh" / "d1.csv", 40), _dls(tmp_path / "roh" / "d2.csv", 90)]
    window.compare("dls", paths)
    view = window._vergleich_dialog.view("dls")
    view.list.item(1).setText("frisch")
    view.list.setCurrentRow(1)
    view.move_sample(-1)
    view.offset.setValue(50)
    session.save(window, tmp_path / "s.aprog")
    assert window.vergleich["dls"]["samples"][0]["path"] == str(paths[1])  # Speichern ändert den Zustand nicht
    copy = session.export_project(window, tmp_path / "kopie")
    for p in paths:
        p.unlink()

    w = MainWindow()
    assert w.load(copy)
    v = w._vergleich_dialog.view("dls")
    assert [s["name"] for s in v.samples] == ["frisch", "d1"] and v.offset.value() == 50
    assert len(v.table_data()[1]) == 2
    w2 = MainWindow()
    old = (tmp_path / "s.aprog").read_text(encoding="utf-8")
    import json

    data = json.loads(old)
    del data["vergleich"]  # Sitzung von vor 2.13
    (tmp_path / "alt.aprog").write_text(json.dumps(data), encoding="utf-8")
    assert w2.load(tmp_path / "alt.aprog") and w2.vergleich == {}


def test_temp_ordner(tmp_path, window):
    folder = tmp_path / "Rar$DIa1234.567"  # wie WinRAR beim Ziehen aus dem Archiv
    p = _dls(folder / "probe.csv", 60)
    assert session.temporary(p) and not session.temporary(_dls(tmp_path / "normal.csv", 60))
    assert session.temporary(tmp_path / "Temp1_daten.zip" / "a.csv") and session.temporary(tmp_path / "7zO8A" / "a.csv")

    window._leave_start()
    window._show(DlsView)  # sonst fragt der Tabellendialog nach der Methode
    window.open_path(p)
    assert "Archiv" in window.statusBar().currentMessage()
    assert str(p) not in settings().value("recent", [], list)
    assert window.views[14].path == p

    original = p.read_bytes()
    window._ask_temp = lambda: None
    assert not window._save_to(tmp_path / "s.aprog") and not (tmp_path / "s.aprog").exists()
    window._ask_temp = lambda: "copy"
    assert window._save_to(tmp_path / "s.aprog")
    saved = tmp_path / "s" / "s.aprog"
    assert window.session_path == saved and window.views[14].path.is_relative_to(tmp_path / "s" / "Messdaten")
    assert p.read_bytes() == original
    p.unlink()
    w = MainWindow()
    assert w.load(saved) and w.views[14].st is not None


def test_pl_absorbanz_der_vorigen_probe(tmp_path, window):
    v = window.views[7]
    a, b = _pl(tmp_path / "a.csv", 500), _pl(tmp_path / "b.csv", 520)
    v.open_path(a)
    v.a.setValue(0.05)
    v.lam_abs.setValue(450)
    v.open_path(a)
    assert v.a.value() == 0.05
    state = v.state()
    v.open_path(b)
    assert v.a.value() == 0 and v.lam_abs.value() == 0
    v.restore(state, a)
    assert v.a.value() == 0.05 and v.lam_abs.value() == 450


def test_uv_gesaettigt_liefert_keine_falschen_werte():
    import numpy as np

    from peakwerk import vergleich

    x = np.arange(250.0, 800.0)
    band = np.exp(-((x - 420) / 30) ** 2)
    ok, zu_hoch = vergleich.values("uv", x, band), vergleich.values("uv", x, 6 * band)
    assert abs(ok[0] - 420) < 1 and ok[1] is not None
    assert zu_hoch == [None, None]
