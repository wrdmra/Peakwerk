"""Bekannte Referenzspektren (M6): NMRShiftDB2 lokal, NIST-JCAMP und -Phasendaten, MassBank, Offline-Verhalten, Panel.
Netzantworten sind echte, gekürzte Abrufe (``tests/data/mol``: Aceton, Ethanol, Coffein)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import json  # noqa: E402
import time  # noqa: E402
from datetime import date, timedelta  # noqa: E402
from pathlib import Path  # noqa: E402

import pytest  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from peakwerk.mol import references as R  # noqa: E402
from peakwerk.mol.core import Molecule  # noqa: E402

D = Path(__file__).parent / "data" / "mol"
ACETON = "CSCPPACGZOOCGX-UHFFFAOYSA-N"
COFFEIN = "RYYVLZVUVIJVGH-UHFFFAOYSA-N"
ETHANOL = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"


def fixture_fetch(calls: list | None = None):
    """Antwortet mit den gespeicherten Abrufen; alles andere wie 404 (gesperrt/fehlend)."""
    def fetch(url: str) -> str:
        if calls is not None:
            calls.append(url)
        if "Type=IR" in url and "C67641" in url:
            return (D / "nist_aceton_ir.jdx").read_text(encoding="utf-8")
        if "Type=Mass" in url and "C67641" in url:
            return (D / "nist_aceton_ms.jdx").read_text(encoding="utf-8")
        if "Mask=4" in url:
            name = {"C67641": "aceton", "C58082": "coffein", "C64175": "ethanol"}.get(url.split("ID=")[1].split("&")[0])
            if name:
                return (D / f"nist_{name}_phase.html").read_text(encoding="utf-8")
        if "records/search?inchi_key=" in url:
            f = D / f"massbank_search_{url.split('=')[1]}.json"
            if f.is_file():
                return f.read_text(encoding="utf-8")
        elif "MassBank-api/records/" in url:
            f = D / f"massbank_{url.rsplit('/', 1)[1]}.json"
            if f.is_file():
                return f.read_text(encoding="utf-8")
        raise LookupError("nicht gefunden")
    return fetch


def offline(url: str) -> str:
    raise ConnectionError("Netz weg")


@pytest.fixture(autouse=True)
def _no_gap(monkeypatch):
    monkeypatch.setitem(R.GAP, "nist", 0.0)
    monkeypatch.setitem(R.GAP, "massbank", 0.0)


# ---------------------------------------------------------------- NMRShiftDB2

def test_nmr_lokal_aceton():
    refs = R.nmr_local(ACETON)
    h, c = [r for r in refs if r.kind == "nmr1h"], [r for r in refs if r.kind == "nmr13c"]
    assert h and c
    assert c[0].x == [206.7, 30.7] and c[0].y == [1.0, 2.0] and c[0].labels == ["S", "Q"]  # zwei CH3 = ein Signal, 2 Atome
    assert h[0].x == [2.2] and h[0].y == [6.0]
    assert c[0].source.startswith("NMRShiftDB2") and "open content" in c[0].license
    assert "CDCl3" in h[0].info


def test_nmr_lokal_coffein_und_ethanol():
    assert any(r.kind == "nmr13c" for r in R.nmr_local(COFFEIN))
    eth = [r for r in R.nmr_local(ETHANOL) if r.kind == "nmr13c"][0]
    assert eth.x == [58.4, 16.4]


def test_nmr_lokal_ohne_treffer_und_ohne_stereo():
    assert R.nmr_local("AAAAAAAAAAAAAA-BBBBBBBBBB-C") == []
    assert R.nmr_local("") == []
    r = R.nmr_local("CSCPPACGZOOCGX-ZZZZZZZZZZ-N")  # erster Block gleich: Treffer mit Hinweis
    assert r and "ohne Stereochemie" in r[0].info


# ---------------------------------------------------------------- NIST

def test_nist_ir():
    ir = R.nist_ir("67-64-1", fixture_fetch())
    assert ir.kind == "ir" and len(ir.x) == 200 and ir.x[0] == 450.0 and ir.x[1] == 454.0
    assert "gas" in ir.info and "Absorption" in ir.info
    assert "Standard Reference Data" in ir.license and ir.fetched == date.today().isoformat()


def test_nist_ms():
    ms = R.nist_ms("67-64-1", fixture_fetch())
    assert ms.kind == "ms" and len(ms.x) == 22
    assert max(ms.y) == 100.0 and ms.x[ms.y.index(100.0)] == 43.0  # Basispeak Aceton m/z 43
    assert 58.0 in ms.x


def test_nist_phase():
    p = R.nist_phase("67-64-1", fixture_fetch())
    assert (p.tboil, p.tboil_unc, p.tfus, p.tfus_unc) == (329.3, 0.3, 178.7, 0.9)
    e = R.nist_phase("64-17-5", fixture_fetch())
    assert e.tboil == 351.5 and e.tfus == 159.0
    c = R.nist_phase("58-08-2", fixture_fetch())  # Coffein sublimiert: kein Tboil
    assert c.tboil is None and c.tfus == 508.65 and c.tfus_unc is None


def test_nist_phase_einzelwerte_median():
    html = ('<tr class="exp"><td>T<sub>boil</sub></td><td class="x">300.0</td><td>K</td></tr>'
            '<tr class="exp"><td>T<sub>boil</sub></td><td class="x">310.0</td><td>K</td></tr>'
            '<tr class="exp"><td>T<sub>boil</sub></td><td class="x">900.0</td><td>C</td></tr>')
    assert R.parse_phase(html) == {"boil": (305.0, None)}  # Einheit C übergangen, ohne AVG-Zeile Median


def test_nist_fehlendes_spektrum_klare_meldung():
    n = R.nist_all("58-08-2", fixture_fetch())  # Coffein: IR/MS nicht im Fixture = gesperrt/fehlend
    assert n.ir is None and n.ms is None and n.phase.tfus == 508.65
    assert "kein IR-Spektrum" in n.notes["ir"] and "gesperrt" in n.notes["ir"]
    assert "Massenspektrum" in n.notes["ms"] and "phase" not in n.notes
    with pytest.raises(LookupError):
        R.nist_ir("58-08-2", fixture_fetch())


def test_nist_html_statt_jcamp_ist_fehlend():
    with pytest.raises(LookupError):
        R.nist_ms("67-64-1", lambda u: "<html><body>Not available</body></html>")


def test_nist_nur_scan_ohne_daten():
    kopf = "##TITLE=x\n##JCAMP-DX=4.24\n##DATA PROCESSING=(NO SPECTRUM, ONLY SCANNED IMAGE IS AVAILABLE)\n##NPOINTS=0\n##END=\n"
    with pytest.raises(LookupError, match="gescanntes Bild"):  # echter Fall: Acetylsalicylsäure
        R.nist_ir("50-78-2", lambda u: kopf)


def test_nist_cas_ungueltig():
    with pytest.raises(ValueError):
        R.nist_ir("Aceton", fixture_fetch())


def test_nist_drossel(monkeypatch):
    pausen = []
    monkeypatch.setitem(R.GAP, "nist", 1.0)
    monkeypatch.setattr(time, "sleep", pausen.append)
    R._last.clear()
    R.nist_all("67-64-1", fixture_fetch())
    assert len(pausen) == 2 and all(0.0 < p <= 1.0 for p in pausen)  # zwischen den drei Abrufen


# ---------------------------------------------------------------- Zwischenspeicher und Offline

def test_offline_ohne_speicher(tmp_path):
    with pytest.raises(ConnectionError, match="Kein Netz"):
        R.nist_ir("67-64-1", offline, tmp_path)
    with pytest.raises(ConnectionError):
        R.massbank_search(ACETON, offline, tmp_path)


def test_cache_und_offline_mit_speicher(tmp_path):
    calls: list[str] = []
    R.nist_phase("67-64-1", fixture_fetch(calls), tmp_path)
    p = R.nist_phase("67-64-1", offline, tmp_path)  # frisch: gar kein Abruf nötig
    assert p.from_cache and p.tboil == 329.3 and len(calls) == 1
    # veralteter Stand: Abruf wird versucht, ohne Netz gilt der alte Stand
    for f in tmp_path.glob("*.json"):
        d = json.loads(f.read_text(encoding="utf-8"))
        d["fetched"] = (date.today() - timedelta(days=R.MAX_AGE["nist"] + 5)).isoformat()
        f.write_text(json.dumps(d), encoding="utf-8")
    p = R.nist_phase("67-64-1", offline, tmp_path)
    assert p.from_cache and p.tboil == 329.3 and p.fetched != date.today().isoformat()
    calls.clear()
    p = R.nist_phase("67-64-1", fixture_fetch(calls), tmp_path)  # Netz da: neu abgerufen
    assert not p.from_cache and len(calls) == 1


# ---------------------------------------------------------------- MassBank

def test_massbank_aceton():
    h = R.massbank_search(ACETON, fixture_fetch())
    assert h.total == 4 and len(h.refs) == 3  # vierter Datensatz fehlt im Fixture (404) und wird übergangen
    r = h.refs[0]
    assert r.kind == "ms" and r.license == "CC BY-NC-SA" and r.meta["accession"] == "MSBNK-Fac_Eng_Univ_Tokyo-JP002344"
    assert "JEOL" in r.info and max(r.y) == 100.0 and 43.0 in r.x
    assert r.url.endswith("MSBNK-Fac_Eng_Univ_Tokyo-JP002344") and r.source == "MassBank MSBNK-Fac_Eng_Univ_Tokyo-JP002344"


def test_massbank_coffein_msms():
    h = R.massbank_search(COFFEIN, fixture_fetch(), limit=3)
    assert h.total == 122 and len(h.refs) == 3
    r = h.refs[1]
    assert r.kind == "msms" and r.license == "CC BY"
    assert r.meta["collision_energy"] == "10 eV" and r.meta["precursor_type"] == "[M+H]+" and r.meta["precursor_mz"] == "195.0877"
    assert r.meta["ionization"] == "ESI" and "CE 10 eV" in r.info


def test_massbank_ohne_treffer_und_ungueltig():
    h = R.massbank_search(ACETON, lambda u: "{}")
    assert h.total == 0 and h.refs == []
    assert R.massbank_search(ACETON, lambda u: (_ for _ in ()).throw(LookupError())).total == 0
    with pytest.raises(ValueError):
        R.massbank_search("kein Schlüssel", fixture_fetch())
    with pytest.raises(ValueError):
        R.massbank_search(ACETON, lambda u: "<html>")


# ---------------------------------------------------------------- Panel

def _app():
    return QApplication.instance() or QApplication([])


def _wait(panel, timeout=10.0):
    app, t0 = _app(), time.monotonic()
    while panel._busy and time.monotonic() - t0 < timeout:
        app.processEvents()
        time.sleep(0.01)
    app.processEvents()
    assert not panel._busy


def _mol(key=ACETON, cas="67-64-1"):
    return Molecule(smiles="CC(C)=O", formula="C3H6O", mass=58.08, exact=58.04, inchi="", inchikey=key, cas=cas)


def test_panel(tmp_path):
    from peakwerk.mol.references_view import ReferencesPanel

    _app()
    p = ReferencesPanel(fetch=fixture_fetch(), cache=tmp_path)
    got = []
    p.open_reference.connect(got.append)
    assert not p.nist_button.isEnabled() and not p.mb_button.isEnabled() and not p.open_button.isEnabled()
    p.set_molecule(_mol())
    assert p.table.rowCount() == len(R.nmr_local(ACETON)) >= 2  # lokal sofort, ohne Netz
    assert p.nist_button.isEnabled() and p.mb_button.isEnabled() and p.open_button.isEnabled()  # erste Referenz vorgewählt
    p.nist_button.click()
    _wait(p)
    kinds = [r.kind for r in p.refs]
    assert "ir" in kinds and "ms" in kinds and "329,3" in p.phase_label.text() and "56," in p.phase_label.text()
    p.mb_button.click()
    _wait(p)
    assert sum(r.kind == "ms" and r.source.startswith("MassBank") for r in p.refs) == 3
    assert "4" in p.status.text() and "Lizenz" in p.status.text()
    assert p.table.item(p.table.rowCount() - 1, 3).text() == "CC BY-NC-SA"
    p.table.selectRow(kinds.index("ir"))
    assert p.open_button.isEnabled() and p.plot.listDataItems()
    p.open_button.click()
    assert got and got[0].kind == "ir"
    p.table.cellDoubleClicked.emit(0, 0)  # Doppelklick öffnet ebenfalls
    assert len(got) == 2
    p.set_molecule(None)
    assert p.table.rowCount() == 0 and p.phase_label.text() == ""


def test_panel_ohne_cas_offline_und_wechsel(tmp_path):
    from peakwerk.mol.references_view import ReferencesPanel

    _app()
    p = ReferencesPanel(fetch=offline, cache=tmp_path)
    p.set_molecule(_mol(cas=""))
    assert not p.nist_button.isEnabled() and "CAS" in p.nist_button.toolTip()
    p.mb_button.click()
    _wait(p)
    assert "Kein Netz" in p.status.text()
    p.set_molecule(_mol())
    p.nist_button.click()
    _wait(p)
    assert "Kein Netz" in p.status.text() and not any(r.kind == "ir" for r in p.refs)
    # Molekülwechsel während des Abrufs: Antwort verfällt
    p2 = ReferencesPanel(fetch=fixture_fetch(), cache=None)
    p2.set_molecule(_mol())
    p2.nist_button.click()
    p2.set_molecule(_mol(ETHANOL, "64-17-5"))
    _wait(p2)
    assert not any(r.kind == "ir" for r in p2.refs) and p2.phase is None
