"""Vorhergesagte Spektren zu einem ``core.Molecule`` (ohne Oberfläche): ¹H, ¹³C, Isotopenmuster, IR-Gruppenbanden,
dazu der Vergleich mit gemessenen Peaks. Die Strukturlogik liegt in ``nmr/simulate.py``, ``nmr/c13net.py``, ``ms/core.py``
und ``ir/structure.py``; hier wird nur zusammengefügt. Kein RDKit, kein Netz."""
from __future__ import annotations

from dataclasses import dataclass, field

import re

import numpy as np

from .. import chem
from ..ir import structure
from ..ms import core as mscore
from ..nmr import c13net, simulate

ADDUCTS = ("[M]+", "[M+H]+", "[M+Na]+")

# erwartete Bandenlagen je grobe Gruppe (cm⁻¹, von, bis); Details nach Art der Gruppe
# shortcut: Mittelwerte aus gängigen IR-Tabellen, keine Abhängigkeit von Nachbargruppen (Konjugation, Ringspannung), bei Bedarf feiner
# Bandenform: OpenStax Organic Chemistry 12.7/12.8 und Athabasca University, IR Tutorial, Tabelle 6.1.
_IR = {
    "C=O": {"Keton": (1705, 1725), "Aldehyd": (1720, 1740), "Säure": (1700, 1725), "Ester": (1735, 1750),
            "Amid": (1630, 1690), "Säurehalogenid": (1770, 1820), "Anhydrid": (1740, 1830), "Carbonat": (1740, 1780),
            "Carbamat": (1690, 1740), "Thioester": (1680, 1700), "Carboxylat": (1550, 1610), "Isocyanat": (2240, 2280),
            "Keten": (2100, 2150), "Kohlendioxid": (2320, 2370)},
    "C≡N": {"Nitril": (2210, 2260)},
    "C≡C": {"Alkin": (2100, 2260)},
    "Aromat": {"Aromat": (1450, 1610)},
    "C–O": {"Alkohol/Ether/Ester": (1000, 1300)},
    "NO2": {"Nitro": (1500, 1570)},
}

_IR_SHAPES = {
    "C=O": ("schmal", "stark", "Meist eine ausgeprägte Bande"),
    "C≡N": ("schmal", "mittel bis stark", "Meist eine spitze Bande"),
    "C≡C": ("schmal", "schwach bis mittel", "Bei symmetrischen Alkinen ggf. kaum sichtbar"),
    "Aromat": ("schmal", "mittel", "Mehrere Banden unterschiedlicher Stärke"),
    "C–O": ("variabel", "stark", "Oft mehrere Banden im Fingerprintbereich"),
    "NO2": ("schmal", "stark", "Zwei charakteristische Banden"),
}


@dataclass
class Signal:
    delta: float  # ppm
    n: int  # Zahl der H bzw. C
    label: str  # Umgebung, z. B. "CH3 an C"
    mult: str = ""  # nur ¹H, z. B. "dd, J = 7,8/1,8 Hz"
    atoms: tuple[int, ...] = ()  # Schweratome der Klasse (Index im ``chem.Mol``)
    lines: list[tuple[float, float]] = field(default_factory=list)  # (ppm, Höhe, Summe = n), nur ¹H
    sd: float | None = None  # Streuung bzw. Unsicherheit (ppm)
    source: str = ""  # "Neuronales Netz", "Schalentabelle", "Inkrementregel", "Bereichsmitte" …; austauschbare ¹H: ``simulate.BREIT``


def _mol(m) -> chem.Mol:
    return chem.parse_smiles(m.smiles)


def predict_1h(m, mhz: float = 400.0, exchange: bool = False) -> list[Signal]:
    """¹H-Signale (δ absteigend) aus ``simulate.environments`` (δ aus ``h1net``: Netz über Schalentabelle und Inkrementregeln; Multiplett 1. Ordnung bzw. Spinsystem)."""
    return [Signal(e.delta, e.n, e.label, e.text, e.atoms, [(x, e.n * w) for x, w in e.lines], e.sd, e.source)
            for e in simulate.environments(_mol(m), mhz, exchange)]


def predict_13c(m, solvent: str | None = None) -> list[Signal]:
    """¹³C-Signale (δ absteigend), je Äquivalenzklasse eines: Netz ``c13net`` (ersatzweise Schalentabelle), ohne Treffer
    Mitte des Bereichs aus ``chem``. ``solvent``: Schlüssel aus ``c13net.SOLVENTS`` oder ``None``."""
    mol = _mol(m)
    hs = {p["atom"]: p for p in c13net.predict(mol, solvent)}
    out = []
    for e in chem.environments(mol, "13C"):
        p = hs.get(e.atoms[0])
        # Schale 0 (nur das Atom) ist keine Aussage (Aceton-C=O hätte 145 ppm), dann besser die Bereichsmitte
        if p and p["shift"] is not None and p.get("sphere", 1) >= 1:
            out.append(Signal(p["shift"], e.n, e.label, "", e.atoms, [], p["sd"], p["source"]))
        else:
            out.append(Signal((e.lo + e.hi) / 2, e.n, e.label, "", e.atoms, [], None, "Bereichsmitte"))
    return sorted(out, key=lambda s: -s.delta)


def nmr_curve(signals: list[Signal], mhz: float, linewidth_hz: float) -> tuple[np.ndarray, np.ndarray]:
    """Kontinuierliches NMR-Spektrum aus den berechneten Linien; Flächen bleiben relativ erhalten.

    Die Lorentz-Halbwertsbreite wird in Hz vorgegeben (OH/NH-Signale mit 'breit' als illustrative Abschätzung).
    """
    if not np.isfinite(mhz) or not np.isfinite(linewidth_hz) or mhz <= 0 or linewidth_hz <= 0:
        raise ValueError("Frequenz und Linienbreite müssen positiv sein.")
    halfwidth = linewidth_hz / (2 * mhz)
    lines = [(ppm, area, halfwidth * (5 if "breit" in signal.mult else 1))
             for signal in signals for ppm, area in (signal.lines or [(signal.delta, float(signal.n))])]
    if not lines:
        return np.empty(0), np.empty(0)
    low, high = min(p for p, _, _ in lines), max(p for p, _, _ in lines)
    padding = max((high - low) * 0.025, 20 * max(w for _, _, w in lines))
    low, high = low - padding, high + padding
    count = min(500_000, max(4096, int((high - low) / halfwidth * 8) + 1))
    x = np.linspace(low, high, count)
    y = np.zeros_like(x)
    for ppm, area, w in lines:
        y += (area / (np.pi * w)) / (1 + ((x - ppm) / w) ** 2)
    return x, y / max(float(y.max()), 1e-12)


def _carbonyls(atoms) -> list[str]:
    """Art jeder C=O-Gruppe (``ir.structure.expected`` nennt nur eine je Molekül und kennt nur fünf Arten)."""
    out = []
    for a in atoms:
        nb = [(atoms[j], o) for j, o in a.nbrs]
        if a.el != "C" or not any(b.el == "O" and o == 2 for b, o in nb):
            continue
        single = [b for b, o in nb if b.el == "O" and o == 1]
        if sum(b.el == "O" and o == 2 for b, o in nb) == 2:
            kind = "Kohlendioxid"
        elif any(b.el in ("N", "C") and o == 2 for b, o in nb):
            kind = "Isocyanat" if any(b.el == "N" for b, _ in nb) else "Keten"
        elif any(b.charge < 0 for b in single):
            kind = "Carboxylat"
        elif any(b.el in ("F", "Cl", "Br", "I") for b, _ in nb):
            kind = "Säurehalogenid"
        elif any(b.h for b in single):
            kind = "Säure"
        elif any(b.el == "N" for b, _ in nb):
            kind = "Carbamat" if single else "Amid"
        elif len(single) == 2:
            kind = "Carbonat"
        elif any(atoms[k] is not a and atoms[k].el == "C" and any(atoms[q].el == "O" and o == 2 for q, o in atoms[k].nbrs)
                 for b in single for k, _ in b.nbrs):
            kind = "Anhydrid"
        elif single:
            kind = "Ester"
        else:
            kind = "Thioester" if any(b.el == "S" for b, _ in nb) else "Aldehyd" if a.h else "Keton"
        out.append(kind)
    return out


def ms_pattern(m, adducts: tuple[str, ...] = ADDUCTS, min_rel: float = 0.005) -> dict[str, list[tuple[float, float]]]:
    """Isotopenmuster je Ion als ``(m/z, relative Intensität)`` (größter Peak = 1, Peaks unter ``min_rel`` weggelassen)."""
    ion = re.fullmatch(r"(.+?)([+-])(\d*)", m.formula)  # RDKit hängt die Ladung an („C4H12N+“)
    if ion:  # das Molekül ist schon ein Ion: nur es selbst. shortcut: mehrfach geladene Ionen ohne Muster, bei Bedarf m/z durch z
        adducts = (f"[M]{ion[2]}",) if ion[3] in ("", "1") else ()
    f = mscore.parse_formula(ion[1] if ion else m.formula)
    out = {}
    for a in adducts:
        try:
            out[a] = [(mz, p) for mz, p in mscore.isotope_pattern(f, a, min_rel=min_rel) if p >= min_rel]
        except (ValueError, KeyError):  # Addukt nicht möglich
            continue
    return out


def ir_bands(m) -> list[dict]:
    """Erwartete Gruppenbanden mit Lage (cm⁻¹) und qualitativer Breite, Intensität und Form."""
    out = []

    def add(group, detail, limits, width, intensity, shape, peaks=None):
        lo, hi = limits
        center = (lo + hi) / 2
        # Die Lageintervalle sind keine Halbwertsbreiten. Für die schematische Darstellung
        # werden getrennte Beispiel-Halbwertsbreiten und relative Höhen verwendet.
        fwhm = {"schmal": 24, "schmal bis mittelbreit": 36, "variabel": 55,
                "breit": max(120, (hi - lo) * 0.65), "sehr breit": (hi - lo) * 0.75}[width]
        height = {"schwach bis mittel": 0.33, "mittel": 0.55, "mittel bis stark": 0.78, "stark": 1.0}[intensity]
        band = dict(group=group, detail=detail, lo=lo, hi=hi, center=(lo + hi) / 2,
                    width=width, intensity=intensity, shape=shape,
                    profile=[(position, fwhm, height * factor) for position, factor in (peaks or [(center, 1.0)])])
        if band not in out:
            out.append(band)

    for g, detail in structure.expected(m.smiles).items():
        if g in ("O–H", "N–H", "C=O", "C–O"):
            continue  # je nach chemischer Umgebung unterscheiden (unten)
        t = _IR[g]
        limits = t.get(detail) or t.get("") or next(iter(t.values()))
        peaks = {"Aromat": [(1600, 1.0), (1500, 0.85), (1460, 0.55)],
                 "NO2": [(1540, 1.0)]}.get(g)
        add(g, detail, limits, *_IR_SHAPES[g], peaks)
        if g == "NO2":
            add(g, detail, (1320, 1390), *_IR_SHAPES[g])

    atoms = _mol(m).atoms
    for kind in _carbonyls(atoms):
        peaks = {"Anhydrid": [(1820, 1.0), (1760, 0.7)]}.get(kind)
        add("C=O", kind, _IR["C=O"][kind], *(("schmal", "stark", "Zwei charakteristische Banden")
                                             if kind in ("Anhydrid", "Carboxylat") else _IR_SHAPES["C=O"]), peaks)
        if kind == "Carboxylat":  # symmetrische Streckschwingung
            add("C=O", kind, (1390, 1420), "schmal", "mittel", "Zwei charakteristische Banden")
    if any(a.el == "C" and any(atoms[j].el == "O" and o == 1 and atoms[j].charge == 0 for j, o in a.nbrs) for a in atoms):
        add("C–O", "Alkohol/Ether/Ester", _IR["C–O"]["Alkohol/Ether/Ester"], *_IR_SHAPES["C–O"])
    for atom in atoms:
        if not atom.h or atom.el not in ("O", "N"):
            continue
        neighbors = [atoms[j] for j, _ in atom.nbrs]
        attached_to_carbonyl = any(
            n.el == "C" and any(atoms[k].el == "O" and order == 2 for k, order in n.nbrs)
            for n in neighbors
        )
        if atom.el == "O":
            if attached_to_carbonyl:
                add("O–H", "Carbonsäure", (2500, 3300), "sehr breit", "stark",
                    "Durch Wasserstoffbrücken häufig bis in den C–H-Bereich verbreitert")
            elif any(n.el == "C" for n in neighbors):
                detail = "Phenol" if any(n.arom for n in neighbors) else "Alkohol"
                add("O–H", detail, (3200, 3600), "breit", "stark",
                    "Freie O–H-Gruppen können eine schmale Bande bilden")
            else:
                add("O–H", "Hydroxygruppe", (3200, 3700), "variabel", "mittel bis stark",
                    "Abhängig von Wasserstoffbrücken")
        elif atom.charge > 0:
            add("N–H", "Ammonium", (2500, 3200), "sehr breit", "stark",
                "Häufig mehrere überlagerte Banden")
        elif attached_to_carbonyl:
            add("N–H", "Amid", (3100, 3500), "variabel", "mittel",
                "Meist zwei Banden bei NH₂, eine bei NH" if atom.h >= 2 else "Meist eine Bande",
                [(3350, 1.0), (3190, 0.75)] if atom.h >= 2 else [(3300, 1.0)])
        elif atom.arom:
            add("N–H", "Heteroaromat", (3200, 3500), "variabel", "mittel",
                "Abhängig von Wasserstoffbrücken")
        else:
            add("N–H", "Primäres Amin" if atom.h >= 2 else "Sekundäres Amin", (3250, 3500),
                "schmal bis mittelbreit", "mittel", "Meist zwei Banden" if atom.h >= 2 else "Meist eine Bande",
                [(3450, 0.8), (3350, 1.0)] if atom.h >= 2 else [(3320, 1.0)])

    # Häufige C–H-Streckschwingungen ergänzen die funktionellen Gruppen, damit auch
    # Kohlenwasserstoffe eine schematische Kurve ergeben.
    for atom in atoms:
        if atom.el != "C" or not atom.h:
            continue
        if atom.arom:
            add("C–H", "Aromatisch", (3000, 3100), "schmal", "schwach bis mittel",
                "Mehrere Banden unterschiedlicher Stärke", [(3030, 1.0), (3060, 0.55)])
        elif any(atoms[j].el == "O" and order == 2 for j, order in atom.nbrs) and all(
                atoms[j].el in ("C", "O") and (order == 2 or atoms[j].el == "C") for j, order in atom.nbrs):
            add("C–H", "Aldehyd", (2695, 2830), "schmal", "schwach bis mittel",
                "Meist zwei Banden", [(2720, 0.8), (2820, 1.0)])
        elif any(atoms[j].el == "C" and order == 3 for j, order in atom.nbrs):
            add("C–H", "Terminales Alkin", (3260, 3340), "schmal", "stark", "Meist eine spitze Bande", [(3300, 1.0)])
        elif any(atoms[j].el == "C" and order == 2 for j, order in atom.nbrs):
            add("C–H", "Alken", (3020, 3100), "schmal", "mittel", "Mehrere Banden unterschiedlicher Stärke",
                [(3050, 1.0), (3080, 0.5)])
        else:
            add("C–H", "Aliphatisch", (2850, 2960), "schmal", "mittel bis stark",
                "Mehrere Banden unterschiedlicher Stärke", [(2855, 0.65), (2925, 1.0), (2960, 0.75)])

    if any(atom.el == "C" and not atom.arom and any(atoms[j].el == "C" and order == 2 for j, order in atom.nbrs)
           for atom in atoms):
        add("C=C", "Alken", (1640, 1680), "schmal", "schwach bis mittel", "Meist eine Bande")
    return sorted(out, key=lambda b: -b["center"])


def ir_curve(bands: list[dict]) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    """Schematische relative Absorption aus Modell-Gaußbanden. Keine berechneten absoluten Absorbanzwerte."""
    x = np.linspace(400, 4000, 7201)
    components = []
    for band in bands:
        y = np.zeros_like(x)
        for center, fwhm, height in band["profile"]:
            y += height * np.exp(-4 * np.log(2) * ((x - center) / fwhm) ** 2)
        components.append(y)
    total = np.sum(components, axis=0) if components else np.zeros_like(x)
    scale = max(float(total.max()), 1e-12)
    return x, total / scale, [y / scale for y in components]


def pick_peaks(x: np.ndarray, y: np.ndarray, rel: float = 0.05, merge: float = 0.0) -> list[float]:
    """Lage der lokalen Maxima über ``rel`` · Höchstwert; ``merge`` > 0 fasst Maxima näher als ``merge`` zu ihrer Mitte zusammen
    (Multipletts bei ¹H). Nur numpy."""
    y = np.asarray(y, float)
    x = np.asarray(x, float)
    if y.size < 3 or not np.isfinite(y).any():
        return []
    top = float(np.nanmax(y))
    i = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > rel * top)) + 1
    xs = sorted(float(v) for v in x[i])
    if not merge or not xs:
        return xs
    groups = [[xs[0]]]
    for v in xs[1:]:
        if v - groups[-1][-1] <= merge:
            groups[-1].append(v)
        else:
            groups.append([v])
    return [(g[0] + g[-1]) / 2 for g in groups]


def compare(pred_signals: list[Signal], measured_peaks_ppm: list[float], tol: float) -> list[dict]:
    """Je Signal der zugeordnete Messpeak: ``{"index", "delta", "peak", "diff"}`` (``peak``/``diff`` = ``None`` ohne Partner
    innerhalb ``tol``; ``diff`` = gemessen − vorhergesagt). Gesamtoptimum (``linear_sum_assignment``): möglichst viele
    Paare, darunter die kleinste Summe |Δδ|; jeder Peak höchstens einmal.
    # shortcut: keine Intensitäts-/H-Zahl-Prüfung in der Zuordnung, bei dichten ¹H-Spektren nachrüsten"""
    got: dict[int, int] = {}
    if pred_signals and measured_peaks_ppm:
        from scipy.optimize import linear_sum_assignment

        d = np.abs(np.subtract.outer([s.delta for s in pred_signals], np.asarray(measured_peaks_ppm, float)))
        allowed = d <= tol
        big = 1.0 + tol * len(pred_signals)  # ein verbotenes Paar kostet mehr als alle erlaubten zusammen
        got = {int(i): int(j) for i, j in zip(*linear_sum_assignment(np.where(allowed, d, big))) if allowed[i, j]}
    return [{"index": i, "delta": s.delta, "peak": measured_peaks_ppm[got[i]] if i in got else None,
             "diff": measured_peaks_ppm[got[i]] - s.delta if i in got else None}
            for i, s in enumerate(pred_signals)]
