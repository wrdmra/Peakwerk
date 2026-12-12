"""Dateien sicher schreiben: erst in eine Zwischendatei, dann in einem Schritt ersetzen. Bricht das Schreiben ab
(Platte voll, Absturz, Stromausfall), bleibt die alte Datei heil statt leer oder halb geschrieben."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path


def write_text(path: Path, text: str, encoding: str = "utf-8") -> None:
    path = Path(path)
    f = tempfile.NamedTemporaryFile(mode="w", dir=path.parent, encoding=encoding, delete=False)
    tmp = Path(f.name)
    try:
        with f:
            f.write(text)
        os.replace(tmp, path)  # unter Windows und Linux ein einziger Schritt
    finally:
        tmp.unlink(missing_ok=True)
