"""Datenpaket (Roadmap Z7): nichts Persönliches bleibt im Paket, Originale bitgleich, Prüfsummen und JCAMP stimmen."""
import hashlib
import os
import shutil
import zipfile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path

import numpy as np
import pytest

from peakwerk import datenpaket, series

DATA = Path(__file__).parent / "data"
# erfundene Angaben; jede muss aus den Kopien verschwinden
SECRETS = ["KL-77-geheim", "Testmann", "mtestmann", "geheimrechner", "AK Beispielhausen", "streng vertraulich",
           "XJ-4711", "kuerzel7"]


def _tree(folder: Path) -> dict[str, str]:
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in folder.rglob("*") if p.is_file()}


@pytest.fixture
def project(tmp_path):
    source = tmp_path / "AK Beispielhausen" / "Testmann"
    exp = source / "KL-77-geheim" / "1"
    shutil.copytree(DATA / "ibuprofen_1h", exp)
    acqus = exp / "acqus"
    text = acqus.read_text(encoding="latin-1").replace("##OWNER= root", "##OWNER= mtestmann").replace(
        "bandmann@drx500", "mtestmann@geheimrechner").replace("/disk2/data/schaller/nmr/ibuprof",
                                                              "C:/Users/mtestmann/nmr/KL-77-geheim")
    acqus.write_text(text, encoding="latin-1")
    (exp / "pdata" / "1" / "title").write_text("KL-77-geheim streng vertraulich\nXJ-4711\n")
    (exp / "audita.txt").write_text("##TITLE= Audit trail, TopSpin\n##AUDIT TRAIL=  $$ (NUMBER, WHEN, WHO, WHERE)\n"
                                    "(   1,<2003-02-17 11:27:11>,<mtestmann>,<geheimrechner>,<go4>,<TopSpin>)\n"
                                    "(   2,<2003-02-17 12:00:00>,<nmrsu>,<rechner>,<go4>,<TopSpin>,\n"
                                    "      <ICON-NMR User ID: kuerzel7\n       data hash MD5: 64K>)\n##END=\n")
    (exp / "notiz.txt").write_bytes("Operator: Testmann\r\nProbe XJ-4711, KL-77-geheim\r\n".encode("utf-16"))
    (exp / "bild.png").write_bytes(b"\x89PNG\x00" + "Testmann".encode("utf-16-le"))
    ir = source / "KL-77-geheim" / "KL-77-geheim ir.jdx"
    ir.write_text((DATA / "ir" / "aceton.jdx").read_text(encoding="latin-1").replace(
        "##TITLE=", "##OWNER=Testmann\n##TITLE=KL-77-geheim ", 1), encoding="latin-1")
    ser = series.new()
    ser["samples"] = [{"name": "KL-77-geheim", "files": {"nmr": str(exp), "ir": str(ir)}, "excluded": False,
                       "note": "streng vertraulich", "status": {}, "results": {}, "stamp": {}, "group": ""}]
    series.run(ser)
    return ser, source


def test_nichts_persoenliches_bleibt(project, tmp_path):
    ser, source = project
    before = _tree(source)
    plan = datenpaket.plan(ser, ["KL-77-geheim"], {"KL-77-geheim": "CC(C)Cc1ccc(cc1)C(C)C(=O)O"},
                           extra=["XJ-4711"])
    by_path = {e.path: e for e in plan.entries}
    assert by_path["Verbindung 1/1/acqus"].changed and by_path["Verbindung 1/1/pdata/1/title"].changed
    picture = by_path["Verbindung 1/1/bild.png"]
    assert picture.warning and not picture.selected
    assert not by_path["Verbindung 1/1/fid"].warning and by_path["Verbindung 1/1/fid"].selected
    target = tmp_path / "paket.zip"
    assert datenpaket.write(plan, target, True) == []
    with zipfile.ZipFile(target) as z:
        names = z.namelist()
        everything = b"".join(z.read(n) for n in names) + "\n".join(names).encode()
        sums = dict(line.split("  ", 1)[::-1] for line in z.read(datenpaket.CHECKSUMS).decode().splitlines())
        assert set(sums) == set(names) - {datenpaket.CHECKSUMS}
        assert all(hashlib.sha256(z.read(n)).hexdigest() == h for n, h in sums.items())
        z.extractall(tmp_path / "raus")
    for secret in SECRETS:
        for codec in ("utf-8", "utf-16-le", "utf-16-be"):
            assert secret.lower().encode(codec) not in everything.lower(), secret
    assert _tree(source) == before  # Originale bitgleich
    base = tmp_path / "raus" / "Verbindung 1"
    assert {"struktur.mol", "struktur.smi", "kennwerte.csv", "einstellungen.json"} <= {p.name for p in base.iterdir()}
    assert "InChIKey" in (base / "kennwerte.csv").read_text(encoding="utf-8-sig")

    # fremder Leser: JCAMP-Zahlen wie CSV, anonymisierter Bruker-Ordner wie das Original
    import nmrglue as ng

    from peakwerk.nmr import core

    for method in ("nmr", "ir"):
        table = np.loadtxt(base / "kurven" / f"{method}.csv", delimiter=";", skiprows=1, encoding="utf-8-sig")
        jdx = str(base / "kurven" / f"{method}.jdx")
        if method == "nmr":
            _, y = ng.jcampdx.read(jdx)
        else:  # read() nimmt nur NMR-Blöcke; derselbe Zahlenleser für den IR-Block
            dic = ng.jcampdx._readrawdic(jdx)
            y = ng.jcampdx.getdataarray(dic["_datatype_INFRAREDSPECTRUM"][0])
        np.testing.assert_allclose(y, table[:, 1], rtol=1e-6, atol=np.abs(table[:, 1]).max() * 1e-6)
    original = source / "KL-77-geheim" / "1"
    dic_a, a = ng.bruker.read(str(original))
    dic_b, b = ng.bruker.read(str(base / "1"))
    np.testing.assert_array_equal(a, b)
    assert dic_a["acqus"]["SFO1"] == dic_b["acqus"]["SFO1"] and dic_a["acqus"]["SOLVENT"] == dic_b["acqus"]["SOLVENT"]
    one, two = core.load(original), core.load(base / "1")
    np.testing.assert_array_equal(one.real, two.real)
    np.testing.assert_array_equal(one.ppm, two.ppm)


def test_ordner_abbruch_und_vorhandenes(project, tmp_path):
    ser, source = project
    plan = datenpaket.plan(ser, ["KL-77-geheim"], anonymous=False)
    assert not any(e.changed or e.warning for e in plan.entries)
    out = tmp_path / "ablage"
    out.mkdir()
    (out / "fremd.txt").write_text("bleibt")
    for as_zip in (False, True):
        with pytest.raises(datenpaket.Cancelled):
            datenpaket.write(plan, out / "p", as_zip, lambda done, total: done < 3)
        assert [p.name for p in out.iterdir()] == ["fremd.txt"]
    with pytest.raises(ValueError):
        datenpaket.write(plan, out, False)
    with pytest.raises(ValueError):
        datenpaket.write(plan, out / "fremd.txt", True)
    datenpaket.write(plan, out / "p", False)
    assert (out / "p" / "KL-77-geheim" / "1" / "fid").read_bytes() == (source / "KL-77-geheim" / "1" / "fid").read_bytes()
    assert datenpaket.inside_sources(source / "KL-77-geheim" / "x.zip", ser)
    assert datenpaket.inside_sources(source / "KL-77-geheim" / "1" / "neu", ser)
    assert not datenpaket.inside_sources(out / "x.zip", ser)


def test_kontrollsuche_findet_utf16(tmp_path):
    (tmp_path / "a.bin").write_bytes(b"\x01" + "Testmann".encode("utf-16-le"))
    assert datenpaket.control(tmp_path, ["Testmann"]) == [("a.bin", "Testmann")]


def test_fenster(project, tmp_path, monkeypatch):
    from PySide6 import QtCore, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    from peakwerk.app import MainWindow

    ser, _source = project
    window = MainWindow()
    window._confirm_changes = lambda *a: True
    window.substance_path = tmp_path / "keine.sqlite3"
    window.series = ser
    dialog = window.data_package()

    def wait():
        for _ in range(2000):
            app.processEvents()
            if not dialog.busy:
                return
            QtCore.QThread.msleep(10)
        raise AssertionError("Hintergrundarbeit hängt")

    wait()
    assert dialog.tree.topLevelItemCount() == len(dialog.plan.entries) > 10
    first = dialog.tree.topLevelItem(0)
    first.setCheckState(0, QtCore.Qt.CheckState.Unchecked)
    assert not dialog.plan.entries[0].selected
    assert dialog.check_target(tmp_path)  # vorhanden
    dialog.run(tmp_path / "fenster.zip", True)
    wait()
    assert dialog.written and "keine" in dialog.info.text()
    with zipfile.ZipFile(tmp_path / "fenster.zip") as z:
        assert dialog.plan.entries[0].path not in z.namelist()
    dialog.close()
    window.close()
