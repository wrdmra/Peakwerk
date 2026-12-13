"""Ausschließen von Vergleichsläufen beim Projektkopieren hält Notizen und Markierung passend."""
from aprogram import session


def _data(preferred):
    return {"nmr": [], "cif": {"path": "s.res", "comparison": {
        "paths": ["a.res", "b.res", "c.res"], "selected": 2, "notes": ["S", "A", "B", "C"],
        "preferred": preferred, "reason": "weil"}}}


def test_excluded_run_shifts_notes_and_preferred():
    data = _data(3)
    session._apply_choices(data, {"b.res"}, {})
    cmp = data["cif"]["comparison"]
    assert cmp["paths"] == ["a.res", "c.res"] and cmp["selected"] == 1
    assert cmp["notes"] == ["S", "A", "C"] and cmp["preferred"] == 2 and cmp["reason"] == "weil"


def test_excluded_preferred_run_drops_mark():
    data = _data(2)
    session._apply_choices(data, {"b.res"}, {})
    cmp = data["cif"]["comparison"]
    assert cmp["preferred"] is None and cmp["reason"] == ""
    data = _data(0)  # die Struktur selbst bleibt bevorzugt
    session._apply_choices(data, {"a.res"}, {})
    assert data["cif"]["comparison"]["preferred"] == 0


def test_excluded_run_keeps_status_in_line():
    data = _data(None)
    data["cif"]["comparison"]["status"] = ["", "Fehler", ""]
    session._apply_choices(data, {"a.res"}, {})
    assert data["cif"]["comparison"]["status"] == ["Fehler", ""]
