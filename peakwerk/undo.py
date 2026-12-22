"""Kleiner Befehlsstapel für Rückgängig/Wiederholen (ohne Qt)."""
from __future__ import annotations

from typing import Callable

LIMIT = 100
MAX_BYTES = 30_000_000  # Schnappschüsse je Stapel; der jüngste Schritt bleibt immer


class UndoStack:
    """`push(do, undo, text)` merkt eine bereits ausgeführte Änderung; `undo()` ruft `undo`, `redo()` ruft `do`.

    Mit `recorder` (Hauptfenster, `history.Recorder`) stellt jeder Schritt zusätzlich die Eingaben des Reiters wieder
    her. Während eines Schritts (`frozen`) ändern dabei ausgelöste `push`/`clear` den Stapel nicht."""

    def __init__(self, limit: int = LIMIT) -> None:
        self.limit = limit
        self.recorder = None
        self.frozen = False
        self._done: list[tuple[Callable[[], None], Callable[[], None], str, int]] = []
        self._undone: list[tuple[Callable[[], None], Callable[[], None], str, int]] = []

    def push(self, do: Callable[[], None], undo: Callable[[], None], text: str = "") -> None:
        if self.frozen:
            return
        size = 0
        if self.recorder:
            do, undo, size = self.recorder.wrap(do, undo)
        self.append(do, undo, text, size)

    def append(self, do, undo, text: str, size: int = 0) -> None:
        self._done.append((do, undo, text, size))
        del self._done[:-self.limit]
        while len(self._done) > 1 and sum(c[3] for c in self._done) > MAX_BYTES:
            del self._done[0]
        self._undone.clear()  # nach einer neuen Änderung gibt es nichts mehr zu wiederholen

    @property
    def can_undo(self) -> bool:
        return bool(self._done)

    @property
    def can_redo(self) -> bool:
        return bool(self._undone)

    @property
    def undo_text(self) -> str:
        return self._done[-1][2] if self._done else ""

    @property
    def redo_text(self) -> str:
        return self._undone[-1][2] if self._undone else ""

    def undo(self) -> str | None:
        return self._step(self._done, self._undone, 1)

    def redo(self) -> str | None:
        return self._step(self._undone, self._done, 0)

    def _step(self, source: list, target: list, which: int) -> str | None:
        if not source:
            return None
        cmd = source.pop()
        self.frozen = True
        try:
            cmd[which]()
        finally:
            self.frozen = False
        target.append(cmd)
        if self.recorder:
            self.recorder.after_step()
        return cmd[2]

    def clear(self) -> None:
        if self.frozen:
            return
        self._done.clear()
        self._undone.clear()

    def invalidate(self) -> None:
        """Ältere Schnappschüsse passen nicht mehr zu den Daten. Mit Aufzeichner ist die Änderung selbst ein Schritt,
        der zuerst zurückgenommen wird: dann bleibt der Stapel."""
        if not self.recorder:
            self.clear()
