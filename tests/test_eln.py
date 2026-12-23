"""Import aus dem elektronischen Laborjournal (Roadmap Y3) mit erfundenen Word-Dateien gleichen Aufbaus."""
import zipfile
from xml.sax.saxutils import escape

import pytest
from PySide6 import QtCore, QtWidgets

from peakwerk import eln, series, spalten

app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"


def p(text):
    return f'<w:p><w:r><w:t xml:space="preserve">{escape(text)}</w:t></w:r></w:p>'


def table(*rows):
    return "<w:tbl>" + "".join("<w:tr>" + "".join(f"<w:tc>{p(c)}</w:tc>" for c in r) + "</w:tr>" for r in rows) \
        + "</w:tbl>"


def write(path, body, prolog=""):
    xml = f'<?xml version="1.0" encoding="UTF-8"?>{prolog}<w:document xmlns:w="{W}"><w:body>{body}</w:body></w:document>'
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("word/document.xml", xml)
    return path


def reaction(path, code="zz-R7", product=True, amount="10.0 mmol", solvent="Wasser (25.0ml)",
             text="Bei 0 °C vorgelegt, dann 3 h bei 80 °C gerührt und über Nacht bei RT stehen gelassen."):
    body = p(f"{code}  Reaction: Probeansatz 2h   ") + p("Collections: Erfundenes")
    body += table(["", "Formula", "Mol mass", "Mass", "Volume", "Density [g/mL]", "Amount of Substance",
                   "Equiv/yield", "", ""], ["", ""])
    body += p("  Alphan  (zz-11)") + table(["S", "C6H6", "78.1", "781 mg", "0.891 ml", "0.877", amount, "1.00", ""])
    body += p("  Betan  (reactant)") + table(["R", "H2O", "18.0", "360 mg", "0.00 ml", "0.00", "20.0 mmol", "2.00", ""])
    if product:
        body += p("  Gamman  (zz-R7-A)") + table(["P", "C6H6O", "94.1", "470 mg", "0.00 ml", "0.00", "5.00 mmol", "50%"])
    body += p(f"Solvent(s): {solvent}") + p("Description:  ") + p(text)
    return write(path, body)


def test_felder_und_nicht_angegeben(tmp_path):
    r = eln.read(reaction(tmp_path / "a.docx"))
    assert (r.code, r.title, r.collection) == ("zz-R7", "Probeansatz 2h", "Erfundenes")
    a, b, c = r.items
    assert (a.role, a.name, a.code, a.mass_mg, a.volume_ml, a.n_mmol, a.eq) == \
        ("S", "Alphan", "zz-11", 781.0, 0.891, 10.0, 1.0)
    assert b.code == "" and b.volume_ml is None and b.density is None  # „0.00“ heißt nicht angegeben
    assert c.yield_pct == 50 and r.solvents == [("Wasser", 25.0)] and r.warnings == []
    cols = eln.columns_of(r)
    assert cols["n Betan"] == ("number", "mmol", 20.0) and cols["Ausbeute"] == ("number", "%", 50.0)
    assert cols["V Lösungsmittel"][2] == 25.0 and "V Betan" not in cols and "Temperatur" not in cols


def test_unstimmigkeiten_werden_gemeldet_nicht_korrigiert(tmp_path):
    r = eln.read(reaction(tmp_path / "a.docx", amount="12.0 mmol", product=False))
    assert r.items[0].n_mmol == 12.0
    text = " ".join(r.warnings)
    assert "Masse/Molmasse" in text and "Äquivalente" in text and "Kein Produkt" in text
    assert eln.columns_of(r)["ELN-Hinweise"][2] == text


def test_vorschlaege_aus_dem_freitext(tmp_path):
    temps, times = eln.suggestions(eln.read(reaction(tmp_path / "a.docx")))
    assert [(h.value, h.shown) for h in temps] == [(0, "0 °C"), (80, "80 °C"), (None, "RT")]
    assert [(h.value, h.shown) for h in times] == [(2, "2h"), (3, "3 h"), (None, "über Nacht")]
    assert "gerührt" in temps[1].context
    temps, times = eln.suggestions(eln.read(reaction(
        tmp_path / "b.docx", text="Bei -30 °C, dann 0–5 °C; 90 min und 2 Tage.")))
    assert [h.value for h in temps] == [-30, None] and [h.value for h in times] == [2, 1.5, 48]


def test_zuordnung_nur_eindeutig(tmp_path):
    r = eln.read(reaction(tmp_path / "a.docx"))
    assert eln.match(r, ["x", "zz-R7-A"]) == "zz-R7-A"
    assert eln.match(r, ["R7 Charge", "x"]) == "R7 Charge"
    assert eln.match(r, ["R70", "x"]) is None
    assert eln.match(r, ["R7 x", "R7 y"]) is None


def test_kaputte_und_uebergrosse_dateien(tmp_path):
    broken = tmp_path / "k.docx"
    broken.write_bytes(b"PK\x03\x04 Unsinn")
    empty = write(tmp_path / "l.docx", p("nichts"))
    entity = write(tmp_path / "e.docx", p("x"), '<!DOCTYPE d [<!ENTITY a "aaaa">]>')
    big = write(tmp_path / "g.docx", p("x" * (eln.MAX_XML + 10)))
    other = tmp_path / "o.docx"
    with zipfile.ZipFile(other, "w") as z:
        z.writestr("anderes.xml", "<a/>")
    good = reaction(tmp_path / "t.docx").read_bytes()
    cut = tmp_path / "c.docx"
    cut.write_bytes(good[: len(good) // 2])
    for path in (broken, empty, entity, big, other, cut, tmp_path / "fehlt.docx"):
        with pytest.raises(ValueError):
            eln.read(path)


def test_import_mit_bestaetigung(tmp_path):
    from peakwerk.app import MainWindow

    QtCore.QSettings.setDefaultFormat(QtCore.QSettings.Format.IniFormat)
    QtCore.QSettings.setPath(QtCore.QSettings.Format.IniFormat, QtCore.QSettings.Scope.UserScope, str(tmp_path))
    window = MainWindow()
    window.series.clear()
    window.series.update(series.new())
    window.series["samples"] = [spalten.new_sample("zz-R7")]
    window.history.reset()
    page = window.series_dialog().overview
    files = [reaction(tmp_path / "a.docx"), reaction(tmp_path / "b.docx", code="zz-R8", product=False)]
    (tmp_path / "x.docx").write_bytes(b"x")
    files.append(tmp_path / "x.docx")
    assert page.import_eln(files, confirm=lambda box: False) == 0 and "fields" not in window.series

    def confirm(box):
        assert [c.currentData() for c in box.probe] == ["zz-R7", "zz-R8"]
        assert [c.currentData() for c in box.temp] == [None, None]  # nichts vorausgewählt
        box.temp[0].setCurrentIndex(2)  # 80 °C
        box.time[0].setCurrentIndex(2)  # 3 h
        return True

    assert page.import_eln(files, confirm=confirm) == 2
    first, second = window.series["samples"]
    assert first["extra"]["Temperatur"] == 80 and first["extra"]["Zeit"] == 3 and second["name"] == "zz-R8"
    assert "Temperatur" not in second["extra"] and second["extra"]["n Edukt"] == 10
    assert "x.docx" in page.dialog.output.toPlainText()
    window._confirm_changes = lambda *a: True
    window.close()
    window.deleteLater()
