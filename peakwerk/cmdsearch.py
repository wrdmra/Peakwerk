"""Befehlssuche: Treffer ohne GUI. Die Einträge liefert das Fenster aus dem echten Menü und der Seitenleiste.

Jeder Eintrag kennt seine Namen deutsch und englisch; die Suche ist unabhängig von Groß-/Kleinschreibung, Umlauten
(„ä“ = „ae“ = „a“) und Wortreihenfolge. Jedes Suchwort muss als Teilwort vorkommen.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

_AE = str.maketrans({"ä": "ae", "ö": "oe", "ü": "ue", "ß": "ss", "&": "", "…": ""})
_A = str.maketrans({"ä": "a", "ö": "o", "ü": "u", "ß": "ss", "&": "", "…": ""})


@dataclass
class Entry:
    label: str  # Anzeige in der Oberflächensprache
    path: str  # Untermenüpfad oder Gruppe
    names: tuple[str, ...]  # Bezeichnungen deutsch und englisch
    extra: tuple[str, ...] = ()  # Pfad und Untertitel in beiden Sprachen
    keys: str = ""  # Tastenkürzel
    enabled: bool = True
    run: Callable[[], object] = lambda: None


def _fold(texts) -> str:
    s = " | ".join(texts).lower()
    return f"{s.translate(_AE)} | {s.translate(_A)}"


def _score(words: list[str], query: str, e: Entry) -> int | None:
    """Höher ist besser; ``None``, wenn ein Suchwort fehlt."""
    name, extra = _fold(e.names), _fold(e.extra)
    total = 0
    for w in words:
        i = name.find(w)
        if i >= 0:  # am Wortanfang besser als mitten im Wort
            total += 30 if any(t.startswith(w) for t in name.replace("-", " ").replace("/", " ").split()) else 20
        elif w in extra:
            total += 10
        else:
            return None
    if any(part.startswith(query) for part in name.split(" | ")):
        total += 50
    return total


def search(entries: list[Entry], query: str) -> list[Entry]:
    """Treffer nach Rang; bei gleichem Rang ausführbare und kurze Namen zuerst, sonst Menüreihenfolge."""
    query = " ".join(query.lower().translate(_AE).split())
    if not query:
        return list(entries)
    words = query.split()
    hits = [(s, e) for e in entries if (s := _score(words, query, e)) is not None]
    hits.sort(key=lambda h: (-h[0], not h[1].enabled, len(h[1].label)))
    return [e for _, e in hits]
