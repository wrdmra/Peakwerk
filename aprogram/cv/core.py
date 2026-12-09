"""Cyclovoltammetrie ohne GUI: Voltammogramm lesen (Reihenfolge bleibt), Hin-/Rücklauf trennen, anodische und
kathodische Peaks, Redoxpaare mit E1/2 und ΔEp, Bezug auf Fc/Fc⁺, HOMO/LUMO aus den Onsets, Experimentalzeile."""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.signal import find_peaks


def load(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Potential (V) und Strom in Messreihenfolge – nicht sortieren, sonst gehen Hin- und Rücklauf durcheinander.
    Spalten über die Kopfzeile (Potential/E/WE…, Current/I…), sonst die ersten beiden. mV wird in V umgerechnet."""
    e_col, i_col, mv, rows = 0, 1, False, []
    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        sep = "\t" if "\t" in line else ";" if ";" in line else "," if "," in line else None
        cells = [c.strip().strip('"') for c in line.split(sep)]
        if sep != ",":
            cells = [c.replace(",", ".") for c in cells]
        try:
            vals = [float(c) for c in cells if c]
        except ValueError:
            low = [c.lower() for c in cells]
            e = [k for k, c in enumerate(low) if re.search(r"potential|^e\b|^we|volt|\(v\)|/ ?v\b|\(mv\)|/ ?mv\b", c)]
            i = [k for k, c in enumerate(low) if re.search(r"current|^i\b|\(a\)|/ ?a\b|µa|ua|ma\b", c) and k not in e]
            if e and i:
                e_col, i_col, mv = e[0], i[0], "mv" in low[e[0]]
            continue
        if len(vals) > max(e_col, i_col):
            rows.append((vals[e_col], vals[i_col]))
    if len(rows) < 10:
        raise ValueError(f"Keine Potential- und Stromspalte in {path}")
    a = np.array(rows)
    return (a[:, 0] / 1000 if mv else a[:, 0]), a[:, 1]


def sweeps(e: np.ndarray) -> list[slice]:
    """Abschnitte gleicher Laufrichtung (Umkehrpunkte), Rauschen der Potentialrampe geglättet."""
    e = np.asarray(e, dtype=float)  # auch Listen (rust/cv-rs, ADR-011)
    d = np.sign(np.convolve(np.diff(e), np.ones(5) / 5, mode="same"))
    d[d == 0] = 1
    cut = [0] + [k + 1 for k in np.nonzero(np.diff(d))[0]] + [len(e) - 1]
    return [slice(a, b + 1) for a, b in zip(cut[:-1], cut[1:]) if b - a > 5]


@dataclass
class Peak:
    e: float  # V
    i: float  # über der Grundlinie des Abschnitts
    anodic: bool
    onset: float | None = None


def peaks(e: np.ndarray, i: np.ndarray, rel: float = 0.1, cycle: int = 1) -> list[Peak]:
    """Peaks im Zyklus ``cycle`` (1 = erster vollständiger: ein Hin- und ein Rücklauf). Anodisch: Strommaxima auf
    steigendem Potential; kathodisch: Minima auf fallendem. Grundlinie: Gerade vom Beginn des Abschnitts
    (kapazitiver Strom) – shortcut: lineare Grundlinie, bei stark geneigtem Untergrund Werte nur näherungsweise."""
    e, i = np.asarray(e, dtype=float), np.asarray(i, dtype=float)  # auch Listen (rust/cv-rs, ADR-011)
    sw = sweeps(e)
    k = 2 * (cycle - 1)
    sel = sw[k:k + 2] or sw[:2]
    span = float(np.ptp(i)) or 1.0
    out = []
    for s in sel:
        es, cur = e[s], i[s]
        up = bool(es[-1] > es[0])  # Python-bool statt np.bool_ (rust/cv-rs)
        z = cur if up else -cur
        base = z[: max(3, len(z) // 20)].mean()
        n = len(z)
        idx, _ = find_peaks(z, prominence=rel * span, distance=max(1, n // 50))
        for j in idx:
            h = z[j] - base
            # Onset: steilste Stelle vor dem Peak, Tangente ∩ Grundlinie
            d = np.gradient(z[: j + 1], es[: j + 1])
            m = int(np.argmax(np.abs(d)))
            on = float(es[m] - (z[m] - base) / d[m]) if d[m] else None
            out.append(Peak(float(es[j]), float(h if up else -h), up, on))
    return sorted(out, key=lambda p: p.e)


@dataclass
class Couple:
    epa: float | None
    epc: float | None
    ipa: float | None
    ipc: float | None

    @property
    def e_half(self) -> float | None:
        return (self.epa + self.epc) / 2 if self.epa is not None and self.epc is not None else None

    @property
    def dep_mv(self) -> float | None:
        return 1000 * (self.epa - self.epc) if self.e_half is not None else None

    @property
    def ratio(self) -> float | None:
        return abs(self.ipc / self.ipa) if self.ipa and self.ipc else None

    @property
    def kind(self) -> str:
        if self.e_half is None:
            return "irreversibel"
        return "reversibel" if self.dep_mv <= 90 and 0.8 <= (self.ratio or 0) <= 1.2 else "quasireversibel"


def couples(pk: list[Peak], max_sep: float = 0.3) -> list[Couple]:
    """Anodische und kathodische Peaks zu Redoxpaaren (Epc < Epa, Abstand ≤ ``max_sep`` V, nächste zuerst)."""
    an = [p for p in pk if p.anodic]
    ca = [p for p in pk if not p.anodic]
    pairs = sorted(((a.e - c.e, a, c) for a in an for c in ca if 0 <= a.e - c.e <= max_sep), key=lambda t: t[0])
    used: set[int] = set()
    out = []
    for _, a, c in pairs:
        if id(a) in used or id(c) in used:
            continue
        used |= {id(a), id(c)}
        out.append(Couple(a.e, c.e, a.i, c.i))
    out += [Couple(p.e, None, p.i, None) for p in an if id(p) not in used]
    out += [Couple(None, p.e, None, p.i) for p in ca if id(p) not in used]
    return sorted(out, key=lambda c: c.e_half if c.e_half is not None else (c.epa if c.epa is not None else c.epc))


def frontier(pk: list[Peak], offset: float = 4.8, ref: float = 0.0) -> tuple[float | None, float | None]:
    """HOMO/LUMO (eV) aus dem ersten Oxidations- bzw. Reduktionsonset gegen Fc/Fc⁺ (``ref`` = E1/2 Fc im selben
    Aufbau): E = −(E_onset − ref + ``offset``). Oxidation = Prozess über 0 V vs Fc, Reduktion = darunter; die
    Rückwelle eines Paares zählt nicht als eigener Prozess. shortcut: Fc-Niveau 4,8 eV (Literatur: 4,8–5,1 eV)."""
    back: set[float] = set()  # Rückwellen: kathodisch bei Oxidationspaaren, anodisch bei Reduktionspaaren
    for c in couples(pk):
        if c.e_half is not None:
            back.add(c.epc if c.e_half - ref >= -0.05 else c.epa)  # ± 50 mV um Fc: das Ferrocen selbst
    ox = [p.onset for p in pk if p.anodic and p.onset is not None and p.e not in back and p.e - ref >= -0.05]
    red = [p.onset for p in pk if not p.anodic and p.onset is not None and p.e not in back and p.e - ref < -0.05]
    homo = -(min(ox) - ref + offset) if ox else None
    lumo = -(max(red) - ref + offset) if red else None
    return homo, lumo


def exp_line(cs: list[Couple], ref: float = 0.0, ref_name: str = "Fc/Fc⁺", conditions: str = "",
             rate_mv_s: float = 100.0) -> str:
    """'CV (0.1 M nBu4NPF6, CH2Cl2, 100 mV s⁻¹; vs Fc/Fc⁺): E1/2 = 0.45 V (ΔEp = 68 mV), Epa = 1.10 V (irrev.)'."""
    if not cs:
        return ""
    parts = []
    for c in cs:
        if c.e_half is not None:
            parts.append(f"E1/2 = {round(c.e_half - ref, 2) + 0.0:.2f} V (ΔEp = {c.dep_mv:.0f} mV)")
        elif c.epa is not None:
            parts.append(f"Epa = {round(c.epa - ref, 2) + 0.0:.2f} V (irrev.)")
        else:
            parts.append(f"Epc = {round(c.epc - ref, 2) + 0.0:.2f} V (irrev.)")
    cond = ", ".join(p for p in (conditions.strip(), f"{rate_mv_s:g} mV s⁻¹") if p)
    return f"CV ({cond}; vs {ref_name}): " + ", ".join(parts)


# Rust-Port aus rust/cv-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
try:  # APROGRAM_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import cv_rs as _rs
except ImportError:
    _rs = None
if os.environ.get("APROGRAM_PYTHON_ONLY"):
    _rs = None

if _rs is not None:
    def _peak(p) -> Peak:
        return p if isinstance(p, Peak) else Peak(**p["attrs"])

    def _peak_dict(p) -> dict:
        return {"$object": "Peak", "attrs": vars(p)} if isinstance(p, Peak) else p

    def _couple_dict(c) -> dict:
        return {"$object": "Couple", "attrs": vars(c)} if isinstance(c, Couple) else c

    def peaks(e, i, rel: float = 0.1, cycle: int = 1) -> list[Peak]:  # noqa: F811
        e, i = np.asarray(e, dtype=float).tolist(), np.asarray(i, dtype=float).tolist()
        return [_peak(p) for p in _rs.peaks(e, i, rel, cycle)]

    def couples(pk: list[Peak], max_sep: float = 0.3) -> list[Couple]:  # noqa: F811
        return [Couple(**c["attrs"]) for c in _rs.couples([_peak_dict(p) for p in pk], max_sep)]

    def frontier(pk: list[Peak], offset: float = 4.8, ref: float = 0.0) -> tuple[float | None, float | None]:  # noqa: F811
        return tuple(_rs.frontier([_peak_dict(p) for p in pk], offset, ref))

    def exp_line(cs: list[Couple], ref: float = 0.0, ref_name: str = "Fc/Fc⁺", conditions: str = "",  # noqa: F811
                 rate_mv_s: float = 100.0) -> str:
        return _rs.exp_line([_couple_dict(c) for c in cs], ref, ref_name, conditions, rate_mv_s)
