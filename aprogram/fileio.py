"""Dateien sicher schreiben: erst in eine Zwischendatei, dann in einem Schritt ersetzen. Bricht das Schreiben ab
(Platte voll, Absturz, Stromausfall), bleibt die alte Datei heil statt leer oder halb geschrieben."""

from __future__ import annotations

import os
from pathlib import Path


def write_text(path: Path, text: str, encoding: str = "utf-8") -> None:
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    try:
        tmp.write_text(text, encoding=encoding)
        os.replace(tmp, path)  # unter Windows und Linux ein einziger Schritt
    finally:
        tmp.unlink(missing_ok=True)
