"""Nanopartikel-Blatt, Zusatzzeilen ohne GUI: TEM-Durchmesserliste, Scherrer (PXRD), Ligandenanteil und
Belegungsdichte (TGA) und Teilchenkonzentration aus der Absorption (Yu 2003)."""

from __future__ import annotations

import math
import re

import numpy as np

from . import blatt, tabelle
from .i18n import tr
from .wiederholung import Stat, fmt, stats

N_A = 6.02214076e23  # mol⁻¹
NONE = blatt.NONE

# Volumenkristall, g/cm³ (Infobox des jeweiligen Artikels der englischen Wikipedia, abgerufen 12/2026)
DENSITY = {"CdSe": 5.81, "CdS": 4.826, "CdTe": 5.85, "PbS": 7.60, "Ag2S": 7.234}

# Yu, Qu, Guo, Peng, Chem. Mater. 2003, 15, 2854, Gl. 5–7: ε = a·D^b (L mol⁻¹ cm⁻¹, D in nm);
# Gl. 8: A = Am·HWHM/K, K = mittlere langwellige Halbwertsbreite (nm) ihrer Proben.
YU = {"CdSe": (5857.0, 2.65, 14.0), "CdS": (21536.0, 2.3, 11.0), "CdTe": (10043.0, 2.12, 18.0)}


# ------------------------------------------------------------------ TEM
_UNITS = ((r"nm", 1.0, "nm"), (r"µm|μm|um|micron", 1000.0, "µm"), (r"å|angstrom", 0.1, "Å"))
_SUMMARY = {"mean", "sd", "min", "max", "mittelwert", "stabw"}


def parse_tem(text: str, unit: str = "nm") -> tuple[np.ndarray, dict]:
    """Durchmesser in nm aus eingefügtem Text oder CSV-Inhalt. ``unit`` gilt nur, wenn der Kopf keine nennt
    (dann ``info['assumed']``). Fläche → d = 2·√(A/π) nur bei einer eindeutig Area/Fläche genannten Spalte."""
    lines = [ln.strip("﻿\r\n ") for ln in text.splitlines()]
    lines = [ln for ln in lines if ln.strip()]
    if not lines:
        raise ValueError("Keine Zahlen gefunden")
    one = r"[+-]?\d+([.,]\d+)?([eE][+-]?\d+)?"
    plain = [t.rstrip(",;") for ln in lines for t in ln.split()]
    head_like = [ln for ln in lines if not re.fullmatch(one, ln)]
    if not any("\t" in ln or ";" in ln for ln in lines) and all(re.fullmatch(one, t) for t in plain):
        pairs = [p.split(",") for p in plain if "," in p]
        if len(plain) > 2 and len(pairs) == len(plain) and [p[0] for p in pairs] == [str(i + 1) for i in range(len(plain))]:
            raise ValueError("Mehrdeutig: Nummer,Wert oder Dezimalkomma? Bitte mit Kopfzeile oder Semikolon trennen")
        rows, head, dec = [[t] for t in plain], [], "," if pairs else "."
    else:
        if any("\t" in ln for ln in lines):
            sep = "\t"
        elif any(";" in ln for ln in lines):
            sep = ";"
        elif any("," in ln for ln in head_like):
            sep = ","
        else:
            sep = None
        rows = [tabelle.split(ln, sep) for ln in lines]
        dec = "." if sep == "," else ("," if any(re.fullmatch(r"[+-]?\d*,\d+", c) for r in rows for c in r) else ".")
        first = next((i for i, r in enumerate(rows) if any(np.isfinite(tabelle.number(c, dec)) for c in r)), None)
        if first is None:
            raise ValueError("Keine Zahlen gefunden")
        head, rows = rows[:first], rows[first:]
    width = max(map(len, rows))
    if width == 1:
        head = [[" ".join(h)] for h in head]  # „d (nm)“ ist eine Zelle, nicht zwei
    head = head[-2:]
    head = [" ".join(h[i] for h in head if i < len(h) and h[i]) for i in range(max(map(len, head), default=0))]
    j, kind, label = None, "d", ""
    names = [h.strip().lower() for h in head]
    for pattern, k in ((r"durchmesser|diameter|^d\b|größe|size", "d"), (r"^(length|länge)\b", "length"),
                       (r"^(area|fläche|flaeche)\b", "area")):
        hit = [i for i, h in enumerate(names) if re.search(pattern, h)]
        if hit:
            if k == "area" and any(h.startswith(("angle", "winkel")) for h in names):
                break  # Linienmessung: die Fläche ist die der Linie, nicht die des Partikels
            if len(hit) > 1:
                raise ValueError("Mehrere passende Spalten – bitte nur eine einfügen")
            j, kind, label = hit[0], k, head[hit[0]].strip()
            break
    if j is None:
        cols = [i for i in range(width)
                if sum(i < len(r) and np.isfinite(tabelle.number(r[i], dec)) for r in rows) > len(rows) / 2]
        named = names[cols[0]] if len(cols) == 1 and cols[0] < len(names) else ""
        if len(cols) != 1 or re.search(r"feret|perim|umfang|circ|angle|mean|int", named):
            raise ValueError("Keine Spalte mit Durchmesser oder Fläche erkennbar")
        j, label = cols[0], head[cols[0]].strip() if named else ""
    values = []
    for r in rows:
        if r and r[0].strip().lower() in _SUMMARY:  # ImageJ „Summarize“ hängt Mean/SD/Min/Max an
            continue
        v = tabelle.number(r[j], dec) if j < len(r) else np.nan
        if np.isfinite(v):
            values.append(v)
    if not values:
        raise ValueError("Keine Zahlen gefunden")
    low = label.lower()
    if re.search(r"pixel|\bpx\b", low):
        raise ValueError("Werte in Pixeln: bitte erst den Maßstab setzen")
    found = next(((f, n) for p, f, n in _UNITS
                  if re.search(rf"(?<![a-zäöü])({p})(?![a-zäöü])", low)), None)
    factor, name = found or next((f, n) for _, f, n in _UNITS if n == unit)
    a = np.asarray(values, float)
    if (a <= 0).any():
        raise ValueError("Durchmesser und Flächen müssen größer als 0 sein")
    d = factor * (2 * np.sqrt(a / math.pi) if kind == "area" else a)
    return d, {"col": label, "unit": name, "assumed": not found, "area": kind == "area"}


def bin_width(d: np.ndarray) -> float:
    """Freedman-Diaconis h = 2·IQR·n^(-1/3); ohne Quartilsabstand Spannweite/√n."""
    q1, q3 = np.percentile(d, [25, 75])
    h = 2 * (q3 - q1) * len(d) ** (-1 / 3)
    return float(h or np.ptp(d) / math.sqrt(len(d)) or 0.1 * d[0])


def histogram(d: np.ndarray, width: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """(Klassengrenzen, Anzahlen); Grenzen auf Vielfachen der Klassenbreite. ``width`` 0 = automatisch."""
    h = max(width or bin_width(d), float(np.ptp(d)) / 200)  # höchstens 200 Klassen
    lo = math.floor(d.min() / h) * h
    edges = lo + h * np.arange(int(math.floor((d.max() - lo) / h)) + 2)
    return edges, np.histogram(d, edges)[0]


def tem_curve(d: np.ndarray, width: float, kind: str) -> tuple[np.ndarray, np.ndarray] | None:
    """Gauß-/Lognormalkurve aus Mittelwert und SD (bzw. von ln d), auf Anzahl je Klasse skaliert – kein Fit an das
    Histogramm, damit die Kurve nicht von der Klassenbreite abhängt."""
    if len(d) < 3 or np.ptp(d) == 0 or kind not in ("gauss", "lognormal"):
        return None
    z = np.log(d) if kind == "lognormal" else d
    mu, s = float(z.mean()), float(z.std(ddof=1))
    sd = float(d.std(ddof=1))
    x = np.linspace(max(d.min() - 3 * sd, 1e-3), d.max() + 3 * sd, 400)
    u = np.log(x) if kind == "lognormal" else x
    pdf = np.exp(-0.5 * ((u - mu) / s) ** 2) / (s * math.sqrt(2 * math.pi)) / (x if kind == "lognormal" else 1)
    return x, len(d) * width * pdf


def sauter(d: np.ndarray) -> float:
    """d₃₂ = Σd³/Σd²: der Durchmesser, der Oberfläche zu Volumen einer Verteilung richtig wiedergibt."""
    return float((d**3).sum() / (d**2).sum())


# ------------------------------------------------------------------ TGA
def ligand_share(t: np.ndarray, m: np.ndarray, lo: float, hi: float = 0.0) -> tuple[float, float, float, float, float]:
    """(Ligandenanteil w, Lösungsmittelverlust, Rest, lo, hi). w und Rest bezogen auf die Masse bei ``lo``,
    Lösungsmittelverlust auf die Anfangsmasse; ``hi`` 0 = Messende."""
    t, m = np.asarray(t, float), np.asarray(m, float)
    o = np.argsort(t)
    t, m = t[o], m[o]
    lo = max(lo, float(t[0]))
    hi = min(hi or float(t[-1]), float(t[-1]))
    if not lo < hi:
        raise ValueError("Temperaturbereich liegt außerhalb der Messung")
    a, b = np.interp([lo, hi], t, m)
    w = (a - b) / a
    if not 0 < w < 1:
        raise ValueError("Kein Massenverlust im gewählten Bereich")
    return float(w), float((m[0] - a) / m[0]), float(b / a), lo, hi


def density_sigma(w: float, rho: float, d: float, molar: float, uw: float = 0.0, urho: float = 0.0,
                  ud: float = 0.0) -> tuple[float, float]:
    """σ = w/(1−w) · ρ·d·N_A/(6·M) in nm⁻² (ρ g/cm³ = 10⁻²¹ g/nm³, d nm, M g/mol) und Unsicherheit aus
    w, ρ, d (Gauß-Fortpflanzung: ∂σ/σ = ∂w/(w·(1−w)), ∂ρ/ρ, ∂d/d)."""
    s = w / (1 - w) * rho * 1e-21 * d * N_A / (6 * molar)
    return s, s * math.sqrt((uw / (w * (1 - w))) ** 2 + (urho / rho) ** 2 + (ud / d) ** 2)


def ligand_mass(text: str) -> tuple[float, str]:
    """(M, Summenformel) aus Formel (mit H, z. B. C18H34O2) oder SMILES."""
    from . import ansatz, chem

    text = text.strip()
    if not (re.search(r"H(?![a-z])", text) and "[" not in text and "=" not in text):
        text = chem.formula(chem.parse_smiles(text))
    return ansatz.formula_mass(text), text


# ------------------------------------------------------------------ Konzentration
def hwhm_long(x: np.ndarray, y: np.ndarray, peak: float) -> float | None:
    """Halbwertsbreite auf der langwelligen Seite (nm); None, wenn das Spektrum vorher endet."""
    o = np.argsort(x)
    x, y = np.asarray(x, float)[o], np.asarray(y, float)[o]
    half = np.interp(peak, x, y) / 2
    right = x > peak
    below = np.nonzero(y[right] <= half)[0]
    if half <= 0 or not below.size:
        return None
    i = np.nonzero(right)[0][below[0]]
    return float(np.interp(half, [y[i], y[i - 1]], [x[i], x[i - 1]]) - peak)


def concentration(material: str, d: float, a: float, hwhm: float | None, path_cm: float = 1.0) -> tuple[float, float]:
    """(c in mol/L, ε in L mol⁻¹ cm⁻¹) nach Yu et al. 2003; ohne ``hwhm`` ohne Breitenkorrektur."""
    k, n, ref = YU[material]
    eps = k * d**n
    return a * (hwhm / ref if hwhm else 1.0) / (eps * path_cm), eps


# ------------------------------------------------------------------ Zeilen
def _n(v: float, f: str = ".1f") -> str:
    return format(v, f)


def rows(views: dict, why: dict, state: dict) -> list[tuple[str, str, str]]:
    """Zeilen zu TEM, PXRD, TGA und Konzentration – je nur, wenn die Quelle (bzw. ein passendes Material) da ist."""
    out: list[tuple[str, str, str]] = []
    material = state.get("material", "")
    slots = state.get("slots") or {}
    d_tem = np.asarray((state.get("tem") or {}).get("d") or [], float)
    if d_tem.size:
        out += _tem_rows(d_tem, state["tem"], views.get("dls"))
    if "xrd" in slots:
        out.append(_xrd_row(views.get("xrd"), why.get("xrd", "")))

    u = views.get("uv")
    override = state.get("exciton", 0.0)
    peak, pnote = blatt.exciton(u) if u else (None, why.get("uv", ""))
    if u and override:
        peak, pnote = override, ""
    size = blatt.diameter(material, peak)[0]
    if material and u:
        out.append(_conc_row(material, u, peak, pnote, size, state.get("path_cm", 1.0)))
    tga = None
    if "tga" in slots:
        rows_, tga = _tga_rows(views.get("tga"), why.get("tga", ""), state, d_tem, size)
        out += rows_
    if state.get("nmr"):
        out += _nmr_rows(state, views.get("uv"), peak, d_tem, size, tga)
    return out


def _tem_rows(d: np.ndarray, tem: dict, dls_view) -> list[tuple[str, str, str]]:
    s = stats(d)
    note = tr("Anzahlverteilung, Mittelwert ± Standardabweichung, Kerndurchmesser")
    if s.sd is not None:
        note += " · " + tr("relative Streuung {p} %").format(p=_n(100 * s.sd / s.mean))
    if s.n < 50:
        note += " · " + tr("nur {n} Partikel (< 50): Verteilung unsicher").format(n=s.n)
    if tem.get("area"):
        note += " · " + tr("d = 2·√(A/π) aus der Spalte {c}").format(c=tem.get("col", ""))
    elif tem.get("col"):
        note += " · " + tr("Spalte {c}").format(c=tem["col"])
    if tem.get("assumed"):
        note += " · " + tr("Einheit nicht in den Daten, {u} angenommen").format(u=tem.get("unit", "nm"))
    out = [(tr("TEM-Durchmesser (Kern) / nm"), fmt(s), note)]
    if dls_view is None:
        return out
    from .dls import core as dls

    label = tr("DLS − TEM (Anzahl) / nm")
    number = dls_view.data.dist.get("number")
    st = dls.stats(dls_view.data.d, number) if number is not None else None
    if st:
        out.append((label, format(st.mean - s.mean, "+.1f"),
                    tr("Anzahlmittel DLS {a} nm gegen TEM {b} nm; DLS misst hydrodynamisch (Hülle und Solvathülle), "
                       "TEM den Kern").format(a=_n(st.mean), b=_n(s.mean))))
    else:
        out.append((label, NONE, tr("DLS enthält keine Anzahlverteilung: Intensität oder Volumen sind nicht direkt "
                                    "mit der TEM-Anzahlverteilung vergleichbar")))
    return out


def _xrd_row(view, why: str) -> tuple[str, str, str]:
    label = tr("PXRD Kristallitgröße (Scherrer) / nm")
    if view is None:
        return label, NONE, why
    if not view.refl:
        return label, NONE, tr("Kein Reflex gefunden")
    r = max(view.refl, key=lambda r: r.height)
    instr, k = view.instr.value(), view.k.value()
    note = tr("stärkster Reflex 2θ = {t}°, FWHM {f}°, K = {k}, {a}; volumengewichtet, Kristallit (nicht Partikel)"
              ).format(t=_n(r.two_theta), f=_n(r.fwhm, ".3f"), k=f"{k:g}", a=view.anode.currentText())
    if r.size_nm is None:
        return label, NONE, tr("Reflex nicht breiter als das Gerät") + " · " + note
    note += " · " + (tr("Gerätebreite {g}° abgezogen").format(g=f"{instr:g}") if instr else
                     tr("Gerätebreite nicht abgezogen: Untergrenze (auch Verspannung verbreitert)"))
    sizes = stats([q.size_nm for q in view.refl])
    if sizes.n > 1:
        note += " · " + tr("alle {n} Reflexe: {s} nm").format(n=sizes.n, s=fmt(sizes, count=False))
    return label, ("" if instr else "≥ ") + _n(r.size_nm), note


def _conc_row(material: str, u, peak, pnote: str, size, path_cm: float) -> tuple[str, str, str]:
    label = tr("Teilchenkonzentration / µmol/L")
    if material not in YU:
        return label, NONE, tr("Für {m} ist keine geprüfte ε-Formel hinterlegt").format(m=material)
    if peak is None:
        return label, NONE, pnote
    if size is None:
        return label, NONE, tr("Außerhalb des Gültigkeitsbereichs der Größenkurve (Yu 2003)")
    a = float(np.interp(peak, np.sort(u.x), u.y[np.argsort(u.x)]))
    if a > blatt.uv.SATURATION:
        return label, NONE, tr("Detektor gesättigt")
    width = hwhm_long(u.x, u.y, peak)
    c, eps = concentration(material, size, a, width, path_cm)
    corr = (tr("A = {a}·{h}/{k} (langwellige Halbwertsbreite)").format(a=_n(a, ".3f"), h=_n(width),
                                                                       k=f"{YU[material][2]:g}")
            if width else tr("Halbwertsbreite nicht bestimmbar, ohne Breitenkorrektur"))
    note = tr("Yu et al. 2003: ε = {e} L/(mol·cm) bei D = {d} nm, Küvette {l} cm, {c}; Untergrund und Verdünnung "
              "nicht berücksichtigt. 5 % Fehler in D ändern c um etwa {p} %; für CdSe weicht die Kalibrierung von "
              "Jasieniak et al. 2009 ab").format(e=_n(eps, ".3g"), d=_n(size, ".2f"), l=f"{path_cm:g}", c=corr,
                                                  p=_n(5 * YU[material][1], ".0f"))
    return label, format(c * 1e6, ".3g"), note


def core_diameter(cfg: dict, d_tem: np.ndarray, d_curve) -> tuple[float, float, str, bool]:
    """(d, u(d), Herkunft, aus Eichkurve) in nm – dieselbe Geometrie für TGA und NMR; d = 0: keiner bekannt."""
    ud = cfg.get("u_d", 0.0)
    if cfg.get("d"):
        return cfg["d"], ud, tr("von Hand"), False
    if d_tem.size:
        ud = ud or (float(d_tem.std(ddof=1)) / math.sqrt(d_tem.size) if d_tem.size > 1 else 0.0)
        return sauter(d_tem), ud, tr("TEM, d₃₂ = Σd³/Σd², u(d) = SD/√n ohne Kalibrierfehler"), False
    if d_curve:
        return d_curve, ud, tr("Eichkurve"), True
    return 0.0, ud, "", False


def _nmr_rows(state: dict, u, peak, d_tem: np.ndarray, d_curve, tga) -> list[tuple[str, str, str]]:
    """Gebundener Anteil, Liganden je Partikel und je nm² aus den in ``liganden_view`` übernommenen NMR-Werten."""
    from . import liganden

    n = state["nmr"]
    labels = (tr("NMR gebundener Anteil / %"), tr("Liganden je Partikel (NMR)"), tr("Belegungsdichte NMR / nm⁻²"))

    def none(reason: str, start: int = 0):
        return [(label, NONE, reason) for label in labels[start:]]

    if state.get("nmr_stale"):
        return none(tr("Veraltet: das NMR-Spektrum oder seine Integrale haben sich geändert – neu übernehmen"))
    out = []
    if n.get("from_fit"):
        if n.get("f") is None:
            return none(n.get("reason") or tr("Signale nicht trennbar"))
        f, u_f = n["f"], n["u_f"]
        out.append((labels[0], fmt(Stat(100 * f, 100 * u_f, 1), count=False), n.get("note", "")))
    else:
        f, u_f = 1.0, 0.0
        out.append((labels[0], NONE, tr("Nicht zerlegt: angenommen, dass der gesamte integrierte Ligand gebunden ist")))
    cfg = state.get("tga") or {}
    d, ud, d_from, from_curve = core_diameter(cfg, d_tem, d_curve)
    if not d:
        return out + none(tr("Kein Kerndurchmesser: TEM-Liste laden oder d eintragen"), 1)
    material = state.get("material", "")
    rho = cfg.get("rho") or DENSITY.get(material) or 0.0
    u_rho = cfg.get("u_rho", 0.0)
    args: dict = {"c_particle": n.get("c_value", 0.0), "u_c": n.get("u_c", 0.0) / 100}
    source = n.get("c_source", "hand")
    if source == "mass":
        args = {"mass_conc": n.get("c_value", 0.0), "u_c": args["u_c"]}
        c_from = tr("aus {m} g Kernmaterial je L, c ∝ 1/(ρ·d³)").format(m=f"{n.get('c_value', 0.0):g}")
    elif source == "uv":  # dieselbe Rechnung wie die Zeile „Teilchenkonzentration“, mal Verhältnis NMR- zu UV-Lösung
        if material not in YU or u is None or peak is None or d_curve is None:
            return out + none(tr("Keine Teilchenkonzentration aus UV/Vis (Material, Spektrum, Exziton)"), 1)
        a = float(np.interp(peak, np.sort(u.x), u.y[np.argsort(u.x)]))
        c, _ = concentration(material, d_curve, a, hwhm_long(u.x, u.y, peak), state.get("path_cm", 1.0))
        args["c_particle"] = c * 1e6 * n.get("c_value", 0.0)
        args["p"] = -YU[material][1] if from_curve else 0.0
        c_from = tr("aus UV/Vis (Yu 2003) × {f} (NMR- zu UV-Lösung)").format(f=f"{n.get('c_value', 0.0):g}")
        if not from_curve:
            c_from += "; " + tr("Yu rechnet mit dem Durchmesser der Eichkurve, dessen Unsicherheit nur in u(c) steckt")
    else:
        c_from = tr("von Hand")
    try:
        c = liganden.coverage(n["i_l"], n["h_l"], n["i_s"], n["h_s"], n["c_s"], f, d, rho=rho, ud=ud, urho=u_rho,
                              u_i=n.get("u_i", 0.0) / 100, u_cs=n.get("u_cs", 0.0) / 100, u_f=u_f, **args)
    except (ValueError, KeyError) as e:
        return out + none(str(e), 1)
    note = tr("c(Ligand) = {cl} mmol/L aus internem Standard ({cs} mmol/L); c(Teilchen) = {cp} µmol/L {src}"
              ).format(cl=_n(c.c_ligand, ".3g"), cs=f"{n['c_s']:g}", cp=_n(c.c_particle, ".3g"), src=c_from)
    out.append((labels[1], fmt(Stat(c.n, c.u_n or None, 1), count=False), note))
    note = tr("σ = N/(π·d²), d = {d} ± {ud} nm ({q}); σ ∝ d^{m}: d ist in Konzentration und Oberfläche gemeinsam "
              "fortgepflanzt. Gilt nur für kugelförmige, einheitliche Kerne").format(
        d=_n(d, ".2f"), ud=_n(ud, ".2f"), q=d_from, m=f"{c.m:+.3g}")
    if not ud:
        note += " · " + tr("u(d) nicht angegeben, Unsicherheit daher zu klein")
    if tga:
        sigma_t, rel_t = tga
        z, uz = liganden.compare_tga(c, sigma_t, rel_t, d, ud, rho, u_rho)
        if abs(z) > 2 * uz:
            note += " · " + tr("Widerspruch zur TGA: NMR/TGA = {r} (mehr als 2 u)").format(r=_n(math.exp(z), ".2f"))
            if z < 0:
                note += " – " + tr("TGA zählt auch freien Liganden, Lösungsmittelreste und Zersetzung; breite "
                                   "Signale werden im NMR unterschätzt")
            else:
                note += " – " + tr("Teilchenkonzentration, Standard und freien Ligandenanteil prüfen")
        else:
            note += " · " + tr("verträglich mit der TGA (NMR/TGA = {r})").format(r=_n(math.exp(z), ".2f"))
    out.append((labels[2], fmt(Stat(c.sigma, c.u_sigma or None, 1), ".2f", count=False), note))
    return out


def _tga_rows(view, why: str, state: dict, d_tem: np.ndarray, d_curve) -> tuple[list, tuple | None]:
    """(Zeilen, (σ, relative Unsicherheit ohne d und ρ) oder None)."""
    label_w, label_s = tr("TGA Ligandenanteil / %"), tr("Belegungsdichte / nm⁻²")
    if view is None:
        return [(label_w, NONE, why), (label_s, NONE, why)], None
    if view.kind.currentText() != "TGA":
        why = tr("Keine TGA-Messung")
        return [(label_w, NONE, why), (label_s, NONE, why)], None
    cfg = state.get("tga") or {}
    try:
        w, solvent, rest, lo, hi = ligand_share(view.t, view.y, cfg.get("lo", 150.0), cfg.get("hi", 0.0))
    except ValueError as e:
        return [(label_w, NONE, tr(str(e))), (label_s, NONE, tr(str(e)))], None
    uw = cfg.get("u_w", 1.0) / 100
    note = tr("Verlust {a}–{b} °C, bezogen auf die Masse bei {a} °C; davor (Lösungsmittel) {s} %, Rest {r} %; "
              "Unsicherheit {u} %-Punkte angenommen").format(a=_n(lo, ".0f"), b=_n(hi, ".0f"), s=_n(100 * solvent),
                                                             r=_n(100 * rest), u=f"{100 * uw:g}")
    out = [(label_w, fmt(Stat(100 * w, 100 * uw or None, 1), count=False), note)]

    def fail(reason: str):
        return out + [(label_s, NONE, reason)], None

    if not (cfg.get("ligand") or "").strip():
        return fail(tr("Ligand (SMILES oder Summenformel) eintragen"))
    try:
        molar, formula = ligand_mass(cfg["ligand"])
    except ValueError as e:
        return fail(tr(str(e)))
    material = state.get("material", "")
    rho = cfg.get("rho") or DENSITY.get(material)
    if not rho:
        return fail(tr("Kerndichte eintragen oder Material wählen"))
    rho_from = tr("von Hand") if cfg.get("rho") else tr("Volumenkristall {m}, Wikipedia").format(m=material)
    d, ud, d_from, _ = core_diameter(cfg, d_tem, d_curve)
    if not d:
        return fail(tr("Kein Kerndurchmesser: TEM-Liste laden oder d eintragen"))
    sigma, u = density_sigma(w, rho, d, molar, uw, cfg.get("u_rho", 0.0), ud)
    note = tr("d = {d} ± {ud} nm ({q}); ρ = {r} g/cm³ ({rq}); M = {m} g/mol ({f}). Annahmen: Kugel, einheitlicher "
              "Kern, gesamter Verlust ist Ligand, Rückstand = unveränderter Kern (Sulfide und Selenide können "
              "oxidieren oder schrumpfen)").format(d=_n(d, ".2f"), ud=_n(ud, ".2f"), q=d_from, r=f"{rho:g}",
                                                    rq=rho_from, m=_n(molar, ".2f"), f=formula)
    if not ud:
        note += " · " + tr("u(d) nicht angegeben, Unsicherheit daher zu klein")
    rel = uw / (w * (1 - w))  # ρ und d trägt der Vergleich mit dem NMR getrennt
    return out + [(label_s, fmt(Stat(sigma, u or None, 1), ".2f", count=False), note)], (sigma, rel)
