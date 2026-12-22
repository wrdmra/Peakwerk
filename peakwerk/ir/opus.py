"""Bruker OPUS (binär, .0 .1 … .0000) lesen: Absorbanzspektrum (AB-Block) mit Parameterblock (FXV, LXV, NPT, CSF).

Aufbau nach den öffentlichen Beschreibungen des Formats (u. a. brukeropus, MIT) und an Beispieldateien geprüft:
Kopf `0A 0A FE FE`, int32 bei Byte 12 = Offset des Verzeichnisses, bei Byte 20 = Zahl der Blöcke. Ein Eintrag hat
12 Byte: vier Typ-Bytes (Byte 0 = Datenart, 11 = Absorbanz, der zugehörige Parameterblock hat Datenart + 16), Länge in
4-Byte-Wörtern, Offset in Byte. Parameter: Name (4 Byte), Typ (uint16), Größe in 2-Byte-Wörtern (uint16), Wert; Ende
bei `END`. Nur Absorbanz (keine Transmission, Einkanal, Interferogramm). Enthält die Datei mehrere Absorbanzblöcke,
wird der gewählte gelesen (``choose``), sonst der erste."""

from __future__ import annotations

import struct
from contextlib import contextmanager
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


_CHOSEN: dict[str, str] = {}  # je Datei gewählter Block; so lesen alle Wege über irlib.load denselben


def _key(path) -> str:
    return str(Path(path).resolve())


def choose(path, name: str | None) -> None:
    """Block aus ``measurements`` für ``path`` merken (leer: der erste)."""
    if name:
        _CHOSEN[_key(path)] = name
    else:
        _CHOSEN.pop(_key(path), None)


@contextmanager
def selected(path, name: str | None):
    """Vorübergehend ``name`` für ``path`` lesen, danach gilt wieder die Wahl davor."""
    before = _CHOSEN.get(_key(path))
    choose(path, name)
    try:
        yield
    finally:
        choose(path, before)


def _spectra(b: bytes) -> list[tuple[str, dict, int]]:
    """(Name, Parameter, Offset) je Absorbanzblock mit Wellenzahlachse."""
    if b[:4] != MAGIC or len(b) < 24:
        raise ValueError("Keine Bruker-OPUS-Datei.")
    try:
        ptr, _, n = struct.unpack("<3i", b[12:24])
        entries = [struct.unpack("<4BII", b[ptr + 12 * i:ptr + 12 * i + 12]) for i in range(n)]
    except struct.error as e:
        raise ValueError("OPUS-Verzeichnis beschädigt.") from e
    blocks: dict = {}  # (Datenart, Kanal, Text) -> [(Länge in Wörtern, Offset), …]
    for e in entries:
        blocks.setdefault(e[:3], []).append((e[4], e[5]))
    # shortcut: nur AB-Blöcke mit Wellenzahlachse; 3D-Serien (Zeitreihen) bleiben außen vor
    out = []
    for (d, ch, tx), data in blocks.items():
        if d != AB:
            continue
        # von hinten gepaart: bei doppelten Einträgen gilt wie bisher zuerst der letzte
        for (_, off), (words, poff) in zip(data[::-1], blocks.get((d + PARAM, ch, tx), [])[::-1]):
            p = _params(b, poff, words)
            if str(p.get("DXU", "")) in ("WN", "MIC", "NM") and all(k in p for k in ("FXV", "LXV", "NPT")):
                out.append((f"AB {len(out) + 1}", p, off))  # z. B. kein Interferogramm (DXU = PNT)
    return out


def measurements(path: Path) -> list[tuple]:
    """(Name, cm⁻¹ von, bis, Punkte, "cm⁻¹") je Absorbanzblock, wenn es mehrere sind, sonst []. Wirft nie."""
    try:
        found = _spectra(Path(path).read_bytes())
    except (OSError, ValueError):
        return []
    if len(found) < 2:
        return []
    out = []
    for name, p, _ in found:
        try:
            a, b = float(p["FXV"]), float(p["LXV"])
            if p["DXU"] != "WN":
                a, b = (1e4 if p["DXU"] == "MIC" else 1e7) / a, (1e4 if p["DXU"] == "MIC" else 1e7) / b
            out.append((name, min(a, b), max(a, b), int(p["NPT"]), "cm⁻¹"))
        except (ValueError, TypeError, ZeroDivisionError):
            out.append((name, None, None, 0, "cm⁻¹"))
    return out


def read(path: Path, name: str | None = None) -> tuple[np.ndarray, np.ndarray]:
    """(Wellenzahl in cm⁻¹ aufsteigend, Absorbanz). ValueError mit deutscher Meldung, wenn nichts Passendes drinsteht."""
    b = Path(path).read_bytes()
    found = _spectra(b)
    if not found:
        raise ValueError("Die OPUS-Datei enthält kein Absorbanzspektrum (AB). Bitte in OPUS als Absorbanz berechnen und "
                         "speichern.")
    name = name or _CHOSEN.get(_key(path))
    _, p, off = next((s for s in found if s[0] == name), found[0])
    unit, npt = str(p["DXU"]), int(p["NPT"])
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
