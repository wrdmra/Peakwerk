"""Zeichen zu Befunden, damit Grün/Orange/Rot/Grau nie allein die Bedeutung tragen.

Alle vier Zeichen liegen in Segoe UI selbst (✓ und ✗ nicht).
"""

MARKS = {"ok": "√", "warn": "!", "bad": "×", "open": "?"}
BY_COLOR = {"#346538": "ok", "#956400": "warn", "#1e8449": "ok", "#c0392b": "bad"}  # Farbpunkte der Kacheln


def marked(text: str, kind: str | None) -> str:
    """``text`` mit vorangestelltem Zeichen; ohne Befund (``kind`` None) unverändert."""
    return f"{MARKS[kind]} {text}" if kind else text
