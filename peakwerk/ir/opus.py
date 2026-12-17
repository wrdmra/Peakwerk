"""Bruker OPUS (binär, .0 .1 … .0000) lesen: Absorbanzspektrum (AB-Block) mit Parameterblock (FXV, LXV, NPT, CSF).

Aufbau nach den öffentlichen Beschreibungen des Formats (u. a. brukeropus, MIT) und an Beispieldateien geprüft:
Kopf `0A 0A FE FE`, int32 bei Byte 12 = Offset des Verzeichnisses, bei Byte 20 = Zahl der Blöcke. Ein Eintrag hat
12 Byte: vier Typ-Bytes (Byte 0 = Datenart, 11 = Absorbanz, der zugehörige Parameterblock hat Datenart + 16), Länge in
4-Byte-Wörtern, Offset in Byte. Parameter: Name (4 Byte), Typ (uint16), Größe in 2-Byte-Wörtern (uint16), Wert; Ende
bei `END`. Nur Absorbanz (keine Transmission, Einkanal, Interferogramm), nur das erste passende Spektrum."""

from __future__ import annotations

import struct
from pathlib import Path

import numpy as np

MAGIC = b"\x0a\x0a\xfe\xfe"
AB, PARAM = 11, 16  # Datenart Absorbanz; Offset der Datenart des Parameterblocks


def _params(b: bytes, off: int, words: int) -> dict:
    out, p, end = {}, off, off + 4 * words
    while p + 8 <= min(end, len(b)):
        name = b[p:p + 4].split(b"\0")[0].decode("latin-1")
        typ, size = struct.unpack("<HH", b[p + 4:p + 8])
        data = b[p + 8:p + 8 + 2 * size]
        p += 8 + 2 * size
        if name == "END":
            break
        if typ == 0 and len(data) >= 4:
            out[name] = struct.unpack("<i", data[:4])[0]
        elif typ == 1 and len(data) >= 8:
            out[name] = struct.unpack("<d", data[:8])[0]
        else:
            out[name] = data.split(b"\0")[0].decode("latin-1")
    return out


def read(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """(Wellenzahl in cm⁻¹ aufsteigend, Absorbanz). ValueError mit deutscher Meldung, wenn nichts Passendes drinsteht."""
    b = Path(path).read_bytes()
    if b[:4] != MAGIC or len(b) < 24:
        raise ValueError("Keine Bruker-OPUS-Datei.")
    try:
        ptr, _, n = struct.unpack("<3i", b[12:24])
        entries = [struct.unpack("<4BII", b[ptr + 12 * i:ptr + 12 * i + 12]) for i in range(n)]
    except struct.error as e:
        raise ValueError("OPUS-Verzeichnis beschädigt.") from e
    blocks = {e[:3]: (e[4], e[5]) for e in entries}  # (Datenart, Kanal, Text) -> (Länge in Wörtern, Offset)
    # shortcut: erstes Absorbanzspektrum mit Wellenzahlachse; weitere (z. B. Trace-Blöcke) und Serien bleiben außen vor
    for (d, ch, tx), (words, off) in blocks.items():
        pb = blocks.get((d + PARAM, ch, tx))
        if d != AB or pb is None:
            continue
        p = _params(b, pb[1], pb[0])
        unit = str(p.get("DXU", ""))
        if unit not in ("WN", "MIC", "NM") or not all(k in p for k in ("FXV", "LXV", "NPT")):
            continue  # z. B. Interferogramm (DXU = PNT)
        npt = int(p["NPT"])
        if npt < 2 or off + 4 * npt > len(b):
            raise ValueError("OPUS-Datei abgeschnitten oder beschädigt (Spektrum kürzer als im Parameterblock).")
        y = np.frombuffer(b, "<f4", npt, off).astype(float) * float(p.get("CSF", 1.0) or 1.0)
        x = np.linspace(float(p["FXV"]), float(p["LXV"]), npt)
        if unit != "WN":
            if np.any(x <= 0):
                raise ValueError("OPUS-Achse lässt sich nicht in Wellenzahlen umrechnen.")
            x = (1e4 if unit == "MIC" else 1e7) / x
        o = np.argsort(x)
        return x[o], y[o]
    raise ValueError("Die OPUS-Datei enthält kein Absorbanzspektrum (AB). Bitte in OPUS als Absorbanz berechnen und "
                     "speichern.")
