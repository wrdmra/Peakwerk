"""Kleiner Befehlsstapel für Rückgängig/Wiederholen (ohne Qt)."""
from __future__ import annotations

from typing import Callable

LIMIT = 100


class UndoStack:
    """`push(do, undo, text)` merkt eine bereits ausgeführte Änderung; `undo()` ruft `undo`, `redo()` ruft `do`."""

    def __init__(self, limit: int = LIMIT) -> None:
        self.limit = limit
        self._done: list[tuple[Callable[[], None], Callable[[], None], str]] = []
        self._undone: list[tuple[Callable[[], None], Callable[[], None], str]] = []

    def push(self, do: Callable[[], None], undo: Callable[[], None], text: str = "") -> None:
        self._done.append((do, undo, text))
        del self._done[:-self.limit]
        self._undone.clear()  # nach einer neuen Änderung gibt es nichts mehr zu wiederholen

    @property
    def can_undo(self) -> bool:
        return bool(self._done)

    @property
    def can_redo(self) -> bool:
        return bool(self._undone)

    def undo(self) -> str | None:
        if not self._done:
            return None
        cmd = self._done.pop()
        cmd[1]()
        self._undone.append(cmd)
        return cmd[2]

    def redo(self) -> str | None:
        if not self._undone:
            return None
        cmd = self._undone.pop()
        cmd[0]()
        self._done.append(cmd)
        return cmd[2]

    def clear(self) -> None:
        self._done.clear()
        self._undone.clear()
