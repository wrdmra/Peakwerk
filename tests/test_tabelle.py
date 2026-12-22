"""Tabelle öffnen: verdrehte Dateien mit der Vorbelegung lesen, Dialog nur wenn nötig, Sitzung und Vorlagen."""

import zipfile

import numpy as np
import pytest
from PySide6 import QtWidgets

from peakwerk import tabelle

NM = np.arange(300.0, 701.0, 2.0)
A = np.exp(-((NM - 420) / 30) ** 2)
B = 0.5 * np.exp(-((NM - 500) / 40) ** 2)


def de(v: float) -> str:
    return f"{v:.6f}".replace(".", ",")


def rows(fmt, x=NM):
    return [fmt(i, v) for i, v in enumerate(x)]


# (Name, Inhalt, Kodierung, erwartete y-Spalte)
TWISTED = {
    "semikolon_komma": ("\n".join(["Wavelength (nm);Abs"] + rows(lambda i, v: f"{de(v)};{de(A[i])}")), "utf-8"),
    "tabulator": ("\n".join(["Wavelength (nm)\tAbs"] + rows(lambda i, v: f"{v}\t{A[i]:.6f}")), "utf-8"),
    "textkopf": ("\n".join(["Messbericht", "Probe: X; Datum 1.2.2026", "Scan 1 2", "", "Wavelength (nm),Abs"]
                           + rows(lambda i, v: f"{v},{A[i]:.6f}")), "utf-8"),
    "einheitenzeile": ("\n".join(["Wavelength\tAbsorbance", "(nm)\t(a.u.)"]
                                 + rows(lambda i, v: f"{v}\t{A[i]:.6f}")), "utf-8"),
    "x_nicht_vorn": ("\n".join(["Nr;Abs;Wavelength (nm)"] + rows(lambda i, v: f"{i + 1};{de(A[i])};{de(v)}")), "utf-8"),
    "leere_spalten": ("\n".join([";;Wavelength (nm);;Abs;"] + rows(lambda i, v: f";;{v};;{A[i]:.6f};")), "utf-8"),
    "absteigend": ("\n".join(["nm Abs"] + rows(lambda i, v: f"{v}   {A[::-1][i]:.6f}", NM[::-1])), "utf-8"),
    "fusstext": ("\n".join(["Wavelength (nm),Abs"] + rows(lambda i, v: f"{v},{A[i]:.6f}")
                           + ["", "Method log", "Scan rate,600", "1,2,3"]), "utf-8"),
    "utf16": ("\r\n".join(["Wellenlänge (nm)\tExtinktion"] + rows(lambda i, v: f"{de(v)}\t{de(A[i])}")), "utf-16"),
    "cp1252": ("\n".join(["Wellenlänge (nm);Extinktion in µ-Küvette"]
                         + rows(lambda i, v: f"{de(v)};{de(A[i])}")), "cp1252"),
}


@pytest.mark.parametrize("name", list(TWISTED))
def test_verdrehte_tabelle_mit_vorbelegung(tmp_path, name):
    content, enc = TWISTED[name]
    p = tmp_path / f"{name}.txt"
    p.write_bytes(content.encode(enc))
    text = tabelle.lines(p)
    rez = tabelle.guess(text)
    assert rez["method"] == "uv"
    _, x, ys = tabelle.columns(text, rez)
    o = np.argsort(x)
    np.testing.assert_allclose(x[o], NM, atol=1e-5)
    np.testing.assert_allclose(ys[0][o], A, atol=1e-5)


def test_methodenvorschlag_ir_gegen_raman():
    x = np.linspace(400, 4000, 1800)
    band = np.exp(-((x - 1700) / 20) ** 2)
    assert tabelle.guess_method(["", ""], x, 0.8 * band)[1] == "ir"  # Extinktion
    assert tabelle.guess_method(["", ""], x, 95 - 80 * band)[1] == "ir"  # %T
    shift = np.linspace(100, 3200, 1500)
    assert tabelle.guess_method(["", ""], shift, 200 + 5000 * np.exp(-((shift - 1350) / 20) ** 2))[1] == "raman"


def _multi(path, header="Wavelength (nm);A1;A2"):
    path.write_text("\n".join(([header] if header else []) + [f"{de(v)};{de(A[i])};{de(B[i])}" for i, v in enumerate(NM)]),
                    encoding="utf-8")
    return path


def test_xlsx_ohne_zusatzbibliothek(tmp_path):
    ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    cells = ['<row><c r="A1" t="s"><v>0</v></c><c r="C1" t="inlineStr"><is><t>Abs</t></is></c></row>']
    cells += [f'<row><c r="A{i + 2}"><v>{v}</v></c><c r="C{i + 2}"><v>{A[i]}</v></c></row>' for i, v in enumerate(NM)]
    p = tmp_path / "a.xlsx"
    with zipfile.ZipFile(p, "w") as z:
        z.writestr("xl/sharedStrings.xml", f"<sst {ns}><si><t>Wavelength (nm)</t></si></sst>")
        z.writestr("xl/workbook.xml", f'<workbook {ns} xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/'
                                      f'relationships"><sheets><sheet name="T" sheetId="1" r:id="rId1"/></sheets></workbook>')
        z.writestr("xl/_rels/workbook.xml.rels", '<Relationships><Relationship Id="rId1" Target="worksheets/s.xml"/>'
                                                 "</Relationships>")
        z.writestr("xl/worksheets/s.xml", f"<worksheet {ns}><sheetData>{''.join(cells)}</sheetData></worksheet>")
    text = tabelle.lines(p)
    _, x, ys = tabelle.columns(text, tabelle.guess(text))
    np.testing.assert_allclose(x, NM)
    np.testing.assert_allclose(ys[0], A)


@pytest.fixture
def window(monkeypatch):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk import app, tabelle_view, ui

    ui.settings().remove("tabellen")
    tabelle.REGELN.clear()
    asked = []

    def run(dlg):
        asked.append(dlg)
        return QtWidgets.QDialog.DialogCode.Accepted

    monkeypatch.setattr(tabelle_view.TableDialog, "exec", run)
    warnings = []
    monkeypatch.setattr(QtWidgets.QMessageBox, "warning", lambda *a: warnings.append(a[2]))
    monkeypatch.setattr(app.MainWindow, "_confirm_changes", lambda self, *a: True)  # sonst fragt close nach dem Speichern
    w = app.MainWindow()
    w.asked, w.warned = asked, warnings
    yield w
    w.close()
    tabelle.REGELN.clear()
    ui.settings().remove("tabellen")


def test_mehrere_spalten_dialog_sitzung_und_neuladen(window, tmp_path):
    from peakwerk import app, session

    w = window
    w._show(app.MsView)
    p = _multi(tmp_path / "ms.csv", "m/z;Probe;Blindwert")
    before = p.read_bytes()
    w.open_paths([p])
    assert len(w.asked) == 1 and w.tabs.currentWidget() is w.views[2]
    np.testing.assert_allclose(w.views[2].y, A, atol=1e-5)
    assert not w.warned and "Zahlenspalten" not in w.views[2].name.text()
    assert p.read_bytes() == before  # Original unverändert
    w.open_path(p)  # „zuletzt geöffnet“: gemerkte Regel, keine Rückfrage
    assert len(w.asked) == 1
    session.save(w, tmp_path / "s.aprog")
    tabelle.REGELN.clear()  # anderer Rechner: die Regel kommt aus der Sitzung
    assert not session.load(w, tmp_path / "s.aprog")
    np.testing.assert_allclose(w.views[2].y, A, atol=1e-5)
    assert tabelle.lookup(p)


def test_vorlage_und_mehrfachablage(window, tmp_path):
    from peakwerk import app, tabelle_view

    w = window
    w._show(app.MsView)
    files = [_multi(tmp_path / f"{i}.csv", "") for i in range(3)]  # ohne Kopf: keine Vorlage, aber nur eine Frage
    w.open_paths(files)
    assert len(w.asked) == 1 and not tabelle_view.templates()
    w.open_paths([_multi(tmp_path / "k1.csv", "m/z;a;b")])
    assert len(w.asked) == 2 and len(tabelle_view.templates()) == 1
    w.open_paths([_multi(tmp_path / "k2.csv", "m/z;a;b")])  # gleiche Kopfzeile: Vorlage, keine Frage
    assert len(w.asked) == 2 and tabelle.lookup(tmp_path / "k2.csv")
    tabelle_view.delete_template(tabelle_view.templates()[0]["sig"])
    w.open_paths([tmp_path / "k2.csv"])
    assert len(w.asked) == 3


def test_nur_unklare_dateien_fragen(window, tmp_path):
    from peakwerk import app

    w = window
    p = tmp_path / "zwei.csv"
    p.write_text("\n".join(f"{v},{A[i]:.6f}" for i, v in enumerate(NM)), encoding="utf-8")
    w._show(app.UvView)
    w.open_path(p)  # passender Reiter offen, lesbar: wie bisher
    assert not w.asked and w.tabs.currentWidget() is w.views[3]
    tabelle.REGELN.clear()
    w.show_start()
    w.open_path(p)  # von der Startseite, ohne Kopf: nachfragen, UV vorschlagen
    assert len(w.asked) == 1 and w.asked[0].rez["method"] == "uv"


def test_abbrechen_oeffnet_nichts(window, tmp_path, monkeypatch):
    from peakwerk import tabelle_view

    monkeypatch.setattr(tabelle_view.TableDialog, "exec", lambda d: QtWidgets.QDialog.DialogCode.Rejected)
    window.show_start()
    assert window.open_path(_multi(tmp_path / "x.csv")) is False
    assert window.pages.currentIndex() == 0 and not tabelle.REGELN


def test_ir_und_thermo_lesen_mit_regel(tmp_path):
    from peakwerk.ir import irlib
    from peakwerk.thermal import core as thermal

    x = np.linspace(4000, 500, 900)
    t = 95 - 60 * np.exp(-((x - 1700) / 15) ** 2)
    p = tmp_path / "ir.txt"
    p.write_text("\n".join(f"{i};{de(1e4 / v)};{de(t[i])}" for i, v in enumerate(x)), encoding="utf-8")
    rez = tabelle.guess(tabelle.lines(p))
    tabelle.remember(p, dict(rez, method="ir", x=1, y=[2], xunit="µm", yunit="%T"))
    try:
        xs, ys, _ = irlib.load(str(p))
        assert abs(min(xs) - 500) < 0.1 and abs(max(xs) - 4000) < 0.1 and max(ys) > 0.3
        q = tmp_path / "tg.txt"
        q.write_text("\n".join(["a;b;c"] + [f"{i};{25 + i};{100 - i / 20}" for i in range(400)]), encoding="utf-8")
        tabelle.remember(q, dict(tabelle.guess(tabelle.lines(q)), method="thermal", x=1, y=[2], yunit="TGA"))
        temp, mass, kind = thermal.load(q)
        assert kind == "TGA" and temp[0] == 25 and mass[0] == 100
    finally:
        tabelle.REGELN.clear()


def test_methode_aus_kurzen_ueberschriften():
    from peakwerk import tabelle

    for head, method in (("Zeit (min);254 nm;280 nm", "chrom"), ("E (V);I (A);t (s)", "cv"), ("Time/ns;A;B", "decay"),
                         ("E / V vs. Ag/AgCl;I / mA;Scan", "cv"), ("Zeit (min);Temp (°C);Mass (%)", "thermal")):
        rows = [head] + [f"{i / 10:.1f};{i * i};{3 * i % 7}".replace(".", ",") for i in range(1, 60)]
        assert tabelle.guess(rows)["method"] == method, head
