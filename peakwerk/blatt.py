"""Nanopartikel-Blatt ohne GUI: Eichkurven (Größe aus dem ersten Exzitonenmaximum) und die Wertezeilen einer Probe.
Die Messwerte selbst kommen aus den Methodenreitern (blatt_view lädt deren Widgets), hier wird nichts nachgerechnet."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

from .i18n import tr
from .pl import core as pl
from .uv import core as uv

NONE = "–"
HC = 1239.84  # eV·nm

_YU = "Yu, Qu, Guo, Peng, Chem. Mater. 2003, 15, 2854"
_MOREELS = "Moreels et al., ACS Nano 2009, 3, 3023"


def _pbs(nm: float) -> float:
    """E = 0,41 + 1/(0,0252·d² + 0,283·d) nach d aufgelöst; inf unterhalb der Volumen-Bandlücke."""
    e = HC / nm - 0.41
    return (-0.283 + np.sqrt(0.283**2 + 4 * 0.0252 / e)) / (2 * 0.0252) if e > 0 else np.inf


@dataclass(frozen=True)
class Curve:
    d: Callable[[float], float]  # λ des ersten Exzitonenmaximums (nm) → Durchmesser (nm)
    lo: float  # Gültigkeit als Durchmesser (nm), Bereich der Messpunkte laut Übersichtsarbeit DOI 10.1021/acs.jpcc.2c04734
    hi: float
    source: str
    nm_min: float = 0.0  # außerhalb nm_min..nm_max verlässt das Polynom den monotonen Ast bzw. jeden sinnvollen Wert
    nm_max: float = np.inf


CURVES = {
    "CdSe": Curve(lambda x: 1.6122e-9 * x**4 - 2.6575e-6 * x**3 + 1.6242e-3 * x**2 - 0.4277 * x + 41.57,
                  0.74, 8.6, _YU, 300.0, 900.0),
    "CdS": Curve(lambda x: -6.6521e-8 * x**3 + 1.9557e-4 * x**2 - 9.2352e-2 * x + 13.29, 1.31, 5.60, _YU, 300.0, 900.0),
    "CdTe": Curve(lambda x: 9.8127e-7 * x**3 - 1.7147e-3 * x**2 + 1.0064 * x - 194.84, 3.43, 9.13, _YU, 0.0, 900.0),
    "PbS": Curve(_pbs, 3.9, 13.3, _MOREELS),
}
MATERIALS = ("", *CURVES, "Ag2S")  # "" = keins


def diameter(material: str, nm: float | None) -> tuple[float | None, str]:
    """Kerndurchmesser (nm) und Anmerkung (Quelle und Bereich bzw. Grund, warum es keinen Wert gibt)."""
    if not material:
        return None, tr("Kein Material gewählt")
    c = CURVES.get(material)
    if c is None:
        return None, tr("Für {m} ist keine belegte Eichkurve hinterlegt").format(m=material)
    note = tr("{s}; gültig {a}–{b} nm Durchmesser").format(s=c.source, a=f"{c.lo:g}", b=f"{c.hi:g}")
    if nm is None:
        return None, tr("Kein erstes Exzitonenmaximum") + " · " + note
    d = float(c.d(nm)) if c.nm_min <= nm <= c.nm_max else 0.0
    if not c.lo <= d <= c.hi:
        return None, tr("{x} nm liegt außerhalb des Gültigkeitsbereichs").format(x=f"{nm:.0f}") + " · " + note
    return d, note + " · " + tr("aus dem Maximum bei {x} nm; Unsicherheit der Kurve nicht angegeben, "
                                "Eichkurven verschiedener Arbeiten weichen ab").format(x=f"{nm:.1f}")


def exciton(view) -> tuple[float | None, str]:
    """Erstes Exzitonenmaximum: langwelligste Bande des UV/Vis-Reiters."""
    if not view.bands:
        return None, tr("Keine Bande gefunden")
    b = view.bands[-1]
    if b.a > uv.SATURATION:
        return None, tr("Detektor gesättigt")
    return b.nm, tr("Langwelligste Bande")


def rows(views: dict, why: dict, material: str, override: float = 0.0) -> list[tuple[str, str, str]]:
    """(Größe, Wert, Anmerkung). ``views``: geladene Methodenreiter je Quelle, ``why``: Grund, wenn einer fehlt."""
    out: list[tuple[str, str, str]] = []

    def add(label: str, value: float | None, fmt: str, note: str = "") -> None:
        out.append((tr(label), NONE if value is None else format(value, fmt), note))

    d = views.get("dls")
    st = d.st if d else None
    gone = why.get("dls", tr("Keine Verteilung in der Datei"))
    weight = tr("Gewichtung: {g}").format(g=d.basis.currentText()) if st else gone
    for label, attr in (("DLS-Modus / nm", "mode"), ("DLS-Mittelwert / nm", "mean"), ("DLS D10 / nm", "d10"),
                        ("DLS D50 / nm", "d50"), ("DLS D90 / nm", "d90")):
        add(label, getattr(st, attr) if st else None, ".1f", weight)

    u = views.get("uv")
    peak, note = exciton(u) if u else (None, why.get("uv", ""))
    if u and override:
        peak, note = override, tr("Von Hand eingetragen")
    add("1. Exzitonenmaximum / nm", peak, ".1f", note)

    t = u.tauc_res if u else None
    note = why.get("uv", "") if not u else tr("Keine ansteigende Kante gefunden")
    if t:
        nm = HC / u.x
        fit = u.y[(nm >= t.lo) & (nm <= t.hi)]
        direct = tr("direkt") if u.gap_mode.currentIndex() == 1 else tr("indirekt")
        note = f"Tauc {direct}" + (", Kubelka-Munk" if u.km.isChecked() else "") + f", {t.lo:.2f}–{t.hi:.2f} eV"
        if not u.km.isChecked() and fit.size and fit.max() > uv.SATURATION:
            t, note = None, tr("Detektor gesättigt")
    add("Absorptionskante / nm", HC / t.eg if t else None, ".0f", note)
    add("Optische Bandlücke Eg / eV", t.eg if t else None, ".2f", note)

    size, note = diameter(material, peak)
    add("Kerndurchmesser aus Eichkurve / nm", size, ".1f", note)

    p = views.get("pl")
    top = max(p.em, key=lambda b: b.a) if p and p.em else None
    note = why.get("pl", "") if not p else "" if top else tr("Kein Maximum gefunden")
    width = pl.fwhm(p.x, p.y, top.nm) if top else None
    add("Emissionsmaximum / nm", top.nm if top else None, ".1f", note)
    add("Halbwertsbreite / nm", width, ".0f", note or ("" if width else tr("Flanke unvollständig")))
    i = p.standard.currentIndex() if p else 0
    s = pl.STANDARDS[i - 1] if i > 0 else None
    disputed = tr("Standard {s} ist in der Literatur umstritten (Φ unsicher um mindestens den Faktor 2)"
                  ).format(s=s.name) if s and s.note.startswith("Umstritten") else ""
    if p and p.result:
        disputed = "; ".join(x for x in (tr("± {u} (95 %, Verdünnungsreihe)").format(u=f"{p.result.expanded:.2g}"),
                                         disputed) if x)
    add("Quantenausbeute ΦF", p.phi if p else None, ".3g" if p and p.phi is not None and p.phi < 0.01 else ".3f",
        why.get("pl", "") if not p else disputed if p.phi is not None else
        tr("A(λex), Standard, A und F im Reiter Fluoreszenz eintragen und von dort übernehmen"))
    return out


def hint() -> str:
    return tr("DLS misst den hydrodynamischen Durchmesser samt Ligandenhülle und Solvathülle, nicht den Kern.")
