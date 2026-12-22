"""Freier Ligand gegen beladene Partikel: Aussagen aus zwei IR-Spektren, ohne GUI.

Jede Aussage nennt Bande, Beleg, Sicherheit und Einschränkung. Was unter dem Rauschen oder unter der Auflösung liegt,
ist kein Befund. Spektren wie von ``irlib.load``: cm⁻¹ aufsteigend, Absorbanz auf die stärkste Bande normiert.

Die Δν-Regel stammt aus Metallcarboxylaten: G. B. Deacon, R. J. Phillips, Coord. Chem. Rev. 1980, 33, 227."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..i18n import tr
from . import irlib

UNKNOWN = "nicht beurteilbar"
WEAK = "schwacher Hinweis"
HINT = "Hinweis"

# shortcut: Auflösung fest 4 cm⁻¹ (üblich für FTIR-Routine), aus dem Dateikopf nachrüsten, wenn ein Gerät sie nennt
RESOLUTION = 4.0
TOL = 2 * RESOLUTION  # Unterschiede bis hier sind kein Befund
STRONG = 0.1  # C=O und COO⁻ sind starke Banden: kleinere Höcker (Anteil der stärksten) zählen nicht dafür
NOISY = 0.03  # Rauschen (Anteil der stärksten Bande), ab dem nichts mehr beurteilt wird

SH = (2500, 2620)
ACID = (1690, 1760)
ASYM = (1540, 1650)
SYM = (1360, 1450)
AMMONIUM = (1950, 2200)  # Kombinationsbande NH₃⁺ (Aminosäure-Zwitterion, Ammoniumsalz)
NH = (3150, 3500)
CH_LOW = (2840, 2865)
CH_HIGH = (2905, 2935)


@dataclass(frozen=True)
class Finding:
    feature: str
    statement: str
    band: str  # Bandenlage(n) als Beleg, cm⁻¹
    evidence: str
    certainty: str
    limit: str


HEAD = ("Merkmal", "Aussage", "Bande / cm⁻¹", "Beleg", "Sicherheit", "Einschränkung")


def row(f: Finding) -> list[str]:
    return [f.feature, f.statement, f.band, f.evidence, f.certainty, f.limit]


def noise(x: np.ndarray, y: np.ndarray, width: float = 40.0) -> float:
    """Rauschen: Streuung um eine Parabel in Fenstern von ``width`` cm⁻¹, davon das untere Viertel (ohne Banden)."""
    res = []
    for a in np.arange(x[0], x[-1] - width, width):
        m = (x >= a) & (x < a + width)
        if m.sum() >= 8:
            t = x[m] - a
            res.append(np.std(y[m] - np.polyval(np.polyfit(t, y[m], 2), t), ddof=3))
    return float(np.percentile(res, 25)) if res else float("inf")


class _Spectrum:
    def __init__(self, x, y):
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        self.sigma = noise(self.x, self.y)
        # Prominenz ab 5 σ: reines Rauschen erreicht geglättet rund 3,5 σ
        self.peaks = irlib.peaks(self.x.tolist(), self.y.tolist(), 5 * max(self.sigma, 0.001))

    def bands(self, window, height: float = 0.0) -> list[dict]:
        """Banden im Fenster (Prominenz ≥ 5 σ und ≥ ``height``), stärkste zuerst."""
        found = [p for p in self.peaks if window[0] <= p["cm-1"] <= window[1] and p["prominence"] >= height]
        return sorted(found, key=lambda p: -p["prominence"])

    def covers(self, window) -> bool:
        return self.x[0] <= window[0] - 40 and self.x[-1] >= window[1] + 40


def _span(window) -> str:
    return f"{window[0]}–{window[1]}"


def _pos(bands: list[dict]) -> str:
    return ", ".join(str(p["cm-1"]) for p in bands)


def _missing(feature: str, window) -> Finding:
    return Finding(tr(feature), tr("Bereich nicht in beiden Spektren gemessen"), _span(window), "–", tr(UNKNOWN), "–")


def _sh(free: _Spectrum, part: _Spectrum) -> Finding | None:
    feature = "S–H-Streckschwingung"
    if not (free.covers(SH) and part.covers(SH)):
        return _missing(feature, SH)
    found = free.bands(SH)
    limit = tr("Die S–H-Bande ist schwach. Auch Oxidation zum Disulfid lässt sie verschwinden; viel anderes Material "
               "auf den Partikeln verdünnt sie.")
    if not found:
        return Finding(tr(feature), tr("Im freien Liganden keine Bande über dem Rauschen"), _span(SH),
                       tr("Rauschen σ = {a} der stärksten Bande").format(a=f"{free.sigma:.4f}"), tr(UNKNOWN), "–")
    top = found[0]
    evidence = tr("frei: {a} cm⁻¹, Höhe {b}, das {c}-fache des Rauschens").format(
        a=top["cm-1"], b=f"{top['prominence']:.2f}", c=f"{top['prominence'] / max(free.sigma, 0.001):.0f}")
    if 5 * part.sigma > top["prominence"]:
        return Finding(tr(feature), tr("Beladene Partikel zu verrauscht für eine Bande dieser Höhe"), str(top["cm-1"]),
                       evidence, tr(UNKNOWN), limit)
    # Alter Ligand noch da: S–H kann auch fehlen, weil kaum neuer Ligand auf den Partikeln sitzt
    diluted = bool(part.bands(CH_LOW)) and not free.bands(CH_LOW)
    if left := part.bands(SH):
        return Finding(tr(feature), tr("Im beladenen Spektrum noch ein Signal: freier oder ungebundener Ligand möglich"),
                       _pos(left[:1]), evidence, tr(WEAK), limit)
    return Finding(tr(feature), tr("Nicht mehr nachweisbar: spricht für eine Bindung über den Schwefel, "
                                   "beweist sie nicht"), str(top["cm-1"]), evidence,
                   tr(WEAK if diluted else HINT), limit)


def _carboxyl(free: _Spectrum, part: _Spectrum, salt: float) -> list[Finding]:
    feature = "Carboxylgruppe"
    if not all(s.covers(w) for s in (free, part) for w in (SYM, ASYM, ACID)):
        return [_missing(feature, (SYM[0], ACID[1]))]
    acid_f, acid_p = free.bands(ACID, height=STRONG), part.bands(ACID, height=STRONG)
    pairs = [(s.bands(ASYM, height=STRONG), s.bands(SYM, height=STRONG)) for s in (free, part)]
    (as_f, sy_f), (as_p, sy_p) = pairs
    carb_f, carb_p = bool(as_f and sy_f), bool(as_p and sy_p)
    if not (acid_f or carb_f):  # im freien Liganden keine Carboxylgruppe erkennbar
        return []
    out = []
    limit = tr("N–H-Deformation, Amid, Wasser und Banden eines alten Liganden liegen in denselben Bereichen.")
    if acid_f and acid_p:
        out.append(Finding(tr(feature), tr("C=O der Säure noch vorhanden: freie oder nicht koordinierte COOH-Gruppen"),
                           _pos(acid_p[:1]), tr("frei: {a} cm⁻¹").format(a=_pos(acid_f[:1])), tr(HINT), limit))
    elif acid_f:
        text = ("C=O der Säure verschwunden, Carboxylat-Banden vorhanden: COOH liegt als Carboxylat vor" if carb_p
                else "C=O der Säure verschwunden, ein Carboxylat-Paar ist nicht zu erkennen")
        out.append(Finding(tr(feature), tr(text), _pos(as_p[:1] + sy_p[:1]) or _pos(acid_f[:1]),
                           tr("frei: {a} cm⁻¹").format(a=_pos(acid_f[:1])), tr(HINT if carb_p else WEAK), limit))
    elif acid_p:
        out.append(Finding(tr(feature), tr("C=O-Bande nur im beladenen Spektrum: Säure, Ester oder Verunreinigung"),
                           _pos(acid_p[:1]), "–", tr(WEAK), limit))
    else:
        out.append(Finding(tr(feature), tr("Freier Ligand liegt bereits als Carboxylat vor: ein Wechsel der "
                                           "Protonierung ist nicht ablesbar"),
                           _pos(as_f[:1] + sy_f[:1]), tr("kein C=O bei {a} cm⁻¹").format(a=_span(ACID)),
                           tr(HINT), limit))
    if carb_p:
        out.append(_delta_nu(pairs, salt, free_is_salt=carb_f and not acid_f))
    return out


def _delta_nu(pairs, salt: float, free_is_salt: bool) -> Finding:
    """Δν = ν_as − ν_s der beladenen Probe gegen das ionische Salz (ersatzweise den freien Carboxylat-Liganden)."""
    (as_f, sy_f), (as_p, sy_p) = pairs
    dv = as_p[0]["cm-1"] - sy_p[0]["cm-1"]
    feature = tr("Carboxylat Δν = ν(as) − ν(s)")
    band = f"{as_p[0]['cm-1']} / {sy_p[0]['cm-1']}"
    limit = tr("Regel aus Metallcarboxylaten (Deacon und Phillips 1980), auf Partikeloberflächen nur eingeschränkt "
               "gültig; Zuordnung nach der stärksten Bande im Bereich, dort liegen auch CH₂/CH₃-Biegungen "
               "(1465, 1375 cm⁻¹).")
    # Zweite Bande von mindestens halber Höhe: Zuordnung offen
    rivals = [p for b in (as_p, sy_p) for p in b[1:] if p["prominence"] >= 0.5 * b[0]["prominence"]]
    if rivals:
        return Finding(feature, tr("Δν = {a} cm⁻¹; mehrere Banden kommen in Frage, keine Aussage zur "
                                   "Bindungsart").format(a=dv), band,
                       tr("weitere Kandidaten: {a} cm⁻¹").format(a=_pos(rivals)), tr(UNKNOWN), limit)
    ref, name = (salt, tr("ionisches Salz (eingetragen)")) if salt > 0 else (None, "")
    if ref is None and free_is_salt:
        ref = as_f[0]["cm-1"] - sy_f[0]["cm-1"]
        name = tr("freier Ligand als Ersatz für das ionische Salz")
    if ref is None:
        return Finding(feature, tr("Δν = {a} cm⁻¹; ohne Δν des ionischen Salzes keine Einordnung").format(a=dv),
                       band, "–", tr(UNKNOWN), limit)
    d = dv - ref
    evidence = tr("Δν beladen {a} cm⁻¹, Vergleich {b} cm⁻¹ ({c})").format(a=dv, b=f"{ref:.0f}", c=name)
    # shortcut: Schwellen 200 und 110 cm⁻¹ sind Richtwerte für Acetate, für andere Carboxylate mit dem Salz prüfen
    if abs(d) <= TOL:
        text = "Wie beim Vergleich (Unterschied unter der Auflösung): passt zu ionisch oder verbrückend gebunden"
    elif d > 0 and dv >= 200:
        text = "Deutlich größer als beim Vergleich: spräche für einzähnige Koordination"
    elif d < 0 and dv <= 110:
        text = "Deutlich kleiner als beim Vergleich: spräche für chelatisierende Koordination"
    else:
        text = "Anders als beim Vergleich, aber keiner Bindungsart eindeutig zuzuordnen"
    return Finding(feature, tr(text), band, evidence, tr(WEAK), limit)


def _nitrogen(free: _Spectrum, part: _Spectrum) -> list[Finding]:
    if not (free.covers(AMMONIUM) and part.covers(AMMONIUM) and (nh3 := free.bands(AMMONIUM))):
        return []
    feature = tr("NH₃⁺ / N–H")
    limit = tr("Der freie Ligand zeigt eine Ammonium-Kombinationsbande (Aminosäure: Zwitterion). N–H-Banden "
               "überlappen mit O–H und Wasser.")
    evidence = tr("frei: {a} cm⁻¹").format(a=_pos(nh3[:1]))
    stretch = part.bands(NH) if part.covers(NH) else []
    if near := [p for p in part.bands(AMMONIUM) if abs(p["cm-1"] - nh3[0]["cm-1"]) <= 50]:  # sonst Untergrund
        if near[0]["prominence"] < 0.5 * nh3[0]["prominence"]:
            return [Finding(feature, tr("Nur ein viel schwächeres Signal nahe der Ammonium-Bande: nicht zu entscheiden"),
                            _pos(near[:1]), evidence, tr(UNKNOWN), limit)]
        return [Finding(feature, tr("Ammonium-Merkmal noch vorhanden: protonierte Aminogruppen"), _pos(near[:1]),
                        evidence, tr(WEAK), limit)]
    text = tr("Ammonium-Kombinationsbande nicht mehr sichtbar: Aminogruppe deprotoniert oder gebunden möglich")
    if stretch:
        text += "; " + tr("Signal bei {a} cm⁻¹ (N–H oder O–H)").format(a=_pos(stretch[:1]))
    return [Finding(feature, text, _pos(nh3[:1]), evidence, tr(WEAK), limit)]


def _residue(free: _Spectrum, part: _Spectrum) -> Finding:
    feature = "Reste eines alten Liganden (C–H)"
    if not all(s.covers(w) for s in (free, part) for w in (CH_LOW, CH_HIGH)):
        return _missing(feature, (CH_LOW[0], CH_HIGH[1]))
    low, high = part.bands(CH_LOW), part.bands(CH_HIGH)
    limit = tr("Zeigt CH₂-Ketten, nicht welcher Ligand: auch Lösungsmittel, Fett oder Fällungsmittel.")
    if free.bands(CH_LOW):
        return Finding(tr(feature), tr("Der freie Ligand hat selbst CH₂-Banden: Reste nicht unterscheidbar"),
                       _pos(free.bands(CH_LOW)[:1] + free.bands(CH_HIGH)[:1]), "–", tr(UNKNOWN), limit)
    if low and high:
        return Finding(tr(feature), tr("CH₂-Banden nur im beladenen Spektrum: Reste eines langkettigen Liganden "
                                       "(z. B. Oleat, Oleylamin) wahrscheinlich"), _pos(low[:1] + high[:1]),
                       tr("im freien Liganden keine Bande bei {a} cm⁻¹").format(a=_span(CH_LOW)), tr(HINT), limit)
    return Finding(tr(feature), tr("Keine CH₂-Banden eines langkettigen Liganden über dem Rauschen"), _span(CH_LOW),
                   tr("Rauschen σ = {a} der stärksten Bande").format(a=f"{part.sigma:.4f}"), tr(WEAK), limit)


def compare(free, particles, salt_dv: float = 0.0) -> list[Finding]:
    """``free``, ``particles``: (x, y). ``salt_dv``: Δν des ionischen Salzes in cm⁻¹ (0 = unbekannt)."""
    f, p = (np.asarray(free[0], float), np.asarray(free[1], float)), (np.asarray(particles[0], float),
                                                                      np.asarray(particles[1], float))
    if f[0].shape == p[0].shape and np.allclose(f[0], p[0]) and np.allclose(f[1], p[1]):
        return []  # dasselbe Spektrum: nichts zu vergleichen
    a, b = _Spectrum(*f), _Spectrum(*p)
    if max(a.sigma, b.sigma) > NOISY:
        return [Finding(tr("Rauschen"), tr("Spektrum zu verrauscht für einen Vergleich"), "–",
                        tr("σ frei = {a}, σ beladen = {b} (Anteil der stärksten Bande)").format(
                            a=f"{a.sigma:.3f}", b=f"{b.sigma:.3f}"), tr(UNKNOWN), "–")]
    sh = _sh(a, b)
    return ([sh] if sh else []) + _carboxyl(a, b, salt_dv) + _nitrogen(a, b) + [_residue(a, b)]
