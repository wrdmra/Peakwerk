import json
import urllib.parse
from pathlib import Path

import pytest

from peakwerk.mol import pubchem as pc

DATA = Path(__file__).parent / "data" / "mol"


@pytest.fixture(autouse=True)
def _kein_warten(monkeypatch):
    monkeypatch.setattr(pc, "MIN_GAP", 0)


def fake(calls=None):
    """PUG-View-Antworten aus den gekürzten Echtdaten (``pugview_<CID>.json``); fehlendes Heading → 404."""
    def fetch(url):
        if calls is not None:
            calls.append(url)
        cid = int(url.split("/compound/")[1].split("/")[0])
        heading = urllib.parse.parse_qs(urllib.parse.urlparse(url).query)["heading"][0]
        d = json.loads((DATA / f"pugview_{cid}.json").read_text(encoding="utf-8"))
        if heading not in d:
            raise LookupError("nicht gefunden")
        return json.dumps({"Record": d[heading]})
    return fetch


def test_fahrenheit_und_celsius():
    e = pc.parse_temperature("352 °F at 760 mmHg (NTP, 1992)")
    assert e.value == pytest.approx(177.78, abs=0.01) and not e.reduced
    assert pc.parse_temperature("-114.1 °C").value == -114.1
    assert pc.parse_temperature("273.15 K").value == pytest.approx(0.0)
    assert pc.parse_temperature("212 deg F").value == pytest.approx(100.0)


def test_bereich_mitte_und_spanne():
    e = pc.parse_temperature("135-137 °C")
    assert (e.value, e.low, e.high, e.span) == (136.0, 135.0, 137.0, 2.0)
    e = pc.parse_temperature("275 to 277 °F")
    assert e.value == pytest.approx(135.56, abs=0.01) and e.span == pytest.approx(1.11, abs=0.01)
    assert pc.parse_temperature("−5 to −3 °C").value == -4.0
    assert pc.parse_temperature("121,5 - 123,5 °C").value == 122.5  # Dezimalkomma


def test_zersetzung_und_sublimation():
    e = pc.parse_temperature("238 °C (decomposes)")
    assert e.value == 238.0 and e.decomposes and not e.normal
    assert pc.parse_temperature("mp 240 dec.").decomposes
    e = pc.parse_temperature("178 °C (sublimes)")
    assert e.sublimes and not e.normal


@pytest.mark.parametrize("text,mmhg", [("133 °C @ 15 mmHg", 15), ("125-126 °C/12 mm Hg", 12),
                                       ("108 °C at 1.33 kPa", 9.98), ("90 °C at 20 Torr", 20)])
def test_verminderter_druck(text, mmhg):
    e = pc.parse_temperature(text)
    assert e.reduced and not e.normal and e.pressure_mmhg == pytest.approx(mmhg, abs=0.01)
    assert e.value is not None and e.value > 80  # die Druckzahl wird nicht als Temperatur gelesen


def test_normaldruck_nicht_reduziert():
    for t in ("78 °C at 760 mmHg", "181.75 °C @ 101.3 kPa", "249 °C @760 [mm Hg]"):
        e = pc.parse_temperature(t)
        assert e.pressure_mmhg is not None and not e.reduced and e.normal, t


def test_unlesbar_bleibt_text():
    e = pc.parse_temperature("Solid at room temperature")
    assert e.value is None and e.text == "Solid at room temperature"
    assert pc.parse_temperature("mp 5").value is None  # ohne Einheit keine Zahl


def test_dichte():
    e = pc.parse_density("0.7893 g/cu cm at 20 °C")
    assert (e.value, e.unit) == (0.7893, "g/cu cm")
    assert pc.parse_density("less dense than water").value is None


def test_ethanol_echtdaten():
    p = pc.fetch_props(702, fake())
    s = p.summary("melting_point")
    assert s.median == pytest.approx(-114.1, abs=0.1) and s.n == 8 and s.spread < 0.5
    assert p.summary("boiling_point").median == pytest.approx(78.3, abs=0.1)
    assert all(e.source for e in p.entries["melting_point"])  # Quelle je Wert
    assert p.entries["melting_point"][0].text.endswith("(NTP, 1992)")  # Originaltext bleibt
    assert p.entries["flash_point"][0].value == pytest.approx(12.78, abs=0.01)  # 55 °F
    assert any(e.unit == "g/cu cm" for e in p.entries["density"])
    assert p.ghs.signal == "Danger" and "H225" in p.ghs.statements
    assert any(x.startswith("GHS02") for x in p.ghs.pictograms)


def test_glycerin_zersetzung_und_vakuum_nicht_im_median():
    p = pc.fetch_props(753, fake())
    es = p.entries["boiling_point"]
    assert any(e.decomposes for e in es) and any(e.reduced for e in es)
    s = p.summary("boiling_point")
    assert s.median == 290.0 and s.excluded >= 1 and s.n == 2


def test_benzoesaeure_kommabereich_stoert_median_nicht():
    p = pc.fetch_props(243, fake())
    s = p.summary("melting_point")
    assert s.low > 121 and s.median == pytest.approx(122.4, abs=0.1)


def test_phenol_fahrenheit_echtdaten():
    p = pc.fetch_props(996, fake())
    f = [e for e in p.entries["melting_point"] if "°F" in e.text]
    assert f and all(e.value == pytest.approx(42.78, abs=0.01) for e in f)
    assert p.summary("melting_point").spread < 2


def test_coffein_sublimiert_ohne_normalsiedepunkt():
    p = pc.fetch_props(2519, fake())
    assert p.summary("melting_point").median == pytest.approx(236, abs=1)
    assert all(e.sublimes for e in p.entries["boiling_point"] if e.value == 178.0 and "sublimes" in e.text)
    assert p.entries["flash_point"] == []  # 404 = keine Angabe, kein Fehler


def test_cache_frisch_und_offline(tmp_path):
    calls = []
    p1 = pc.fetch_props(702, fake(calls), tmp_path)
    n = len(calls)
    assert n >= 8 and not p1.from_cache
    p2 = pc.fetch_props(702, fake(calls), tmp_path)  # frisch: kein Abruf
    assert len(calls) == n and p2.from_cache and p2.summary("boiling_point").n == p1.summary("boiling_point").n

    def offline(url):
        raise ConnectionError("kein Netz")
    p3 = pc.fetch_props(702, offline, tmp_path, max_age_days=-1)  # abgelaufen + offline → Speicherstand
    assert p3.from_cache and p3.fetched == p1.fetched
    with pytest.raises(ConnectionError):
        pc.fetch_props(243, offline, tmp_path)


def test_drossel(monkeypatch):
    monkeypatch.setattr(pc, "MIN_GAP", 0.05)
    pc._last[0] = 0.0
    import time
    t = time.monotonic()
    pc.fetch_props(2519, fake())
    # 8 Abfragen mit Mindestabstand; 0,02 s Spielraum, da die Windows-Uhr bis Python 3.12 in 15,6-ms-Schritten läuft
    assert time.monotonic() - t >= 0.05 * 7 - 0.02


def test_roundtrip_dict():
    p = pc.fetch_props(702, fake())
    q = pc.Props.from_dict(json.loads(json.dumps(p.to_dict())))
    assert q == p


def test_druck_in_exponentenschreibweise():
    """Echter PubChem-Text (Salicylsäure): „2.00E+01 mm Hg“ = 20 mmHg, also verminderter Druck."""
    e = pc.parse_temperature("211 °C at 2.00E+01 mm Hg")
    assert e.value == 211 and e.reduced and e.pressure_mmhg == 20
