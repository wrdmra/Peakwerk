"""Phasensuche (ohne GUI): Diffraktogramm gegen eine Sammlung von CIF-Dateien, auch als Gemisch (bis 3 Phasen).

Je CIF wird die Reflexliste simuliert (``cif.core.powder``) und unter dem Hash des Dateiinhalts und der Wellenlänge
zwischengespeichert. Die CIF-Dateien werden nur gelesen.

Bewertung je Phase (nachvollziehbare Zahlen, keine Wahrscheinlichkeit):
  a = Anteil der berechneten Intensität (im Messbereich), den die Messung trägt: Σ I_c·min(1, 2·A_o/(s·I_c)) / Σ I_c,
  b = Anteil der noch nicht erklärten gemessenen Intensität, den die Phase erklärt: Σ E / Σ Rest mit E = Rest, wenn
      Rest ≤ 2·s·I_c, sonst s·I_c,
  Punkte = 100·√(a·b).
A_o = Fläche des gemessenen Reflexes (Höhe × Halbwertsbreite), s = gewichteter Median von A_o/I_c.
Der Faktor 2 (``TEXTURE``) lässt Textur und ungenaue Halbwertsbreiten zu; erst darüber gilt ein Reflex als
mitbelegt von etwas anderem.
shortcut: nur Linienlagen und relative Flächen ohne Textur-/Absorptionskorrektur, Skalenfaktoren sind deshalb keine
Gewichtsanteile; für quantitative Phasenanalyse Rietveld-Programm (GSAS-II, FullProf, TOPAS)."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import core

# Kα2-Wellenlängen in Å (Hölzer et al., Phys. Rev. A 56 (1997) 4554; Mo/Ag: International Tables Vol. C)
KALPHA2 = {1.540598: 1.544426, 1.788965: 1.792850, 0.709300: 0.713590, 1.936042: 1.939980, 2.289760: 2.293606,
           0.559421: 0.563798}
MIN_LINE = 2.0  # berechnete Linien unter 2 % der stärksten im Bereich zählen nicht
STRONG = 10.0  # „starke“ Linien ab 10 %
TEXTURE = 2.0  # zulässige Abweichung der Flächen vom Skalenfaktor
CACHE_VERSION = 2


def kalpha2(wavelength: float) -> float | None:
    """Kα2 zur Kα1-Wellenlänge (Å) der bekannten Anoden, sonst ``None``."""
    for a1, a2 in KALPHA2.items():
        if abs(a1 - wavelength) < 0.001:
            return a2
    return None


@dataclass
class Entry:
    path: Path
    label: str  # Formel/Name aus der CIF
    lines: np.ndarray  # (n, 2): 2θ, I in % (Kα1)


@dataclass
class Hit:
    path: Path
    label: str
    score: float
    found: int  # getroffene starke Linien
    total: int  # starke Linien im Messbereich
    ref_fraction: float  # a
    explained: float  # b (Anteil am Rest)
    shift: float  # Nullpunktversatz in °, gemessen − berechnet
    scale: float  # s, nicht quantitativ
    n_matched: int
    n_new: int  # Treffer auf noch nicht erklärte Reflexe
    match: list = field(default_factory=list, repr=False)  # (Index gemessen, I_c)


@dataclass
class Result:
    phases: list[Hit]  # angenommene Phasen, Reihenfolge der Suche (höchstens 3)
    ranking: list[Hit]  # alle Kandidaten des ersten Durchgangs
    peaks: list  # gemessene Reflexe (core.Reflex)
    unexplained: list  # core.Reflex
    shift: float
    skipped: list[str]  # „Datei: Grund“


def cif_files(folders) -> list[Path]:
    """Alle CIF-Dateien der Ordner (mit Unterordnern), ohne Doppelte."""
    out = {}
    for folder in folders:
        folder = Path(folder)
        if folder.is_dir():
            for p in folder.rglob("*"):
                if p.suffix.lower() == ".cif" and p.is_file():
                    out[p.resolve()] = p
    return sorted(out.values(), key=lambda p: str(p).lower())


def simulate(path: Path, wavelength: float, tt_max: float, cache_dir: Path | None) -> tuple[str, np.ndarray]:
    """(Bezeichnung, Reflexliste) einer CIF, aus dem Zwischenspeicher oder neu gerechnet. Nicht rechenbar: ``ValueError``."""
    from ..cif import core as cif

    digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()[:24]
    cache = Path(cache_dir) / f"{digest}_{wavelength:.6f}_{tt_max:.0f}_v{CACHE_VERSION}.json" if cache_dir else None
    if cache and cache.exists():
        try:
            d = json.loads(cache.read_text(encoding="utf-8"))
            return d["label"], np.array(d["lines"], float).reshape(-1, 2)
        except (OSError, ValueError, KeyError):
            pass  # beschädigt: neu rechnen
    data, lps = cif.read(path)
    refl = cif.powder(data, lps, wavelength, tt_max)
    if not refl:
        raise ValueError("Keine Atomlagen oder Zelle in der CIF")
    lines = np.array([(t, i) for t, _d, i, _h in refl], float)
    name = cif.get(data, ["_chemical_name_mineral", "_chemical_name_common", "_chemical_name_systematic"])
    formula = cif.get(data, ["_chemical_formula_sum"]).strip("'\" ")
    sg = cif.get(data, ["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m"]).strip("'\" ")
    label = " ".join(x for x in (name.strip("'\" "), formula, f"({sg})" if sg else "") if x) or Path(path).stem
    if cache:
        try:
            cache.parent.mkdir(parents=True, exist_ok=True)
            cache.write_text(json.dumps({"label": label, "lines": lines.round(5).tolist()}), encoding="utf-8")
        except OSError:
            pass
    return label, lines


def strip_kalpha2(peaks: list, wavelength: float) -> list:
    """Kα2-Begleiter entfernen: schwächerer Reflex an der Kα2-Lage eines stärkeren (Verhältnis ≈ 0,5)."""
    lam2 = kalpha2(wavelength)
    if not lam2:
        return peaks
    drop = set()
    for i, p in sorted(enumerate(peaks), key=lambda x: -x[1].height):
        if i in drop:
            continue
        s = np.sin(np.radians(p.two_theta / 2)) * lam2 / wavelength
        if s >= 1:
            continue
        t2 = 2 * np.degrees(np.arcsin(s))
        for j, q in enumerate(peaks):
            if j != i and abs(q.two_theta - t2) <= max(0.03, 0.5 * p.fwhm) and 0.25 <= q.height / p.height <= 0.75:
                drop.add(j)
    return [p for i, p in enumerate(peaks) if i not in drop]


def _areas(peaks: list) -> np.ndarray:
    fw = np.array([p.fwhm for p in peaks], float)
    med = float(np.median(fw[fw > 0])) if (fw > 0).any() else 0.1
    return np.array([p.height for p in peaks]) * np.clip(np.where(fw > 0, fw, med), 0.5 * med, 3 * med)


def _merge(lines: np.ndarray, width: float) -> np.ndarray:
    """Berechnete Linien, die in der Messung zusammenfallen (näher als ``width``), zu einer zusammenfassen."""
    out: list[list[float]] = []
    for t, i in lines[np.argsort(lines[:, 0])]:
        if out and t - out[-1][0] < width:
            total = out[-1][1] + i
            out[-1] = [(out[-1][0] * out[-1][1] + t * i) / total, total]
        else:
            out.append([t, i])
    return np.array(out, float).reshape(-1, 2)


def _weighted_median(v: np.ndarray, w: np.ndarray) -> float:
    o = np.argsort(v)
    c = np.cumsum(w[o])
    return float(v[o][np.searchsorted(c, c[-1] / 2)])


def _evaluate(calc: np.ndarray, obs: np.ndarray, area: np.ndarray, rest: np.ndarray, shift: float, tol: float):
    """Zuordnung bei festem Versatz: stärkste berechnete Linie zuerst, jeder gemessene Reflex nur einmal."""
    used = np.zeros(len(obs), bool)
    match = []  # (k berechnet, j gemessen)
    for k in np.argsort(-calc[:, 1]):
        d = np.abs(obs - calc[k, 0] - shift)
        d[used] = np.inf
        j = int(np.argmin(d))
        if d[j] <= tol:
            used[j] = True
            match.append((int(k), j))
    if not match:
        return None
    ks, js = (np.array(x) for x in zip(*match))
    ic = calc[ks, 1]
    s = _weighted_median(area[js] / ic, ic)
    a = float(np.sum(ic * np.minimum(1, TEXTURE * area[js] / (s * ic))) / calc[:, 1].sum())
    explained = np.where(rest[js] <= TEXTURE * s * ic, rest[js], s * ic)
    b = float(explained.sum() / rest.sum()) if rest.sum() > 0 else 0.0
    err = float(np.sum(ic * np.abs(obs[js] - calc[ks, 0] - shift)) / ic.sum())
    return 100 * np.sqrt(a * b), -err, a, b, s, ks, js


def score(entry: Entry, obs: np.ndarray, area: np.ndarray, rest: np.ndarray, tt_range: tuple[float, float],
          tol: float, max_shift: float, shift: float | None = None) -> Hit | None:
    """Beste Bewertung einer Phase; ``shift`` = fest vorgegebener Nullpunktversatz, sonst höchstens ``max_shift``."""
    lo, hi = tt_range
    calc = entry.lines[(entry.lines[:, 0] >= lo) & (entry.lines[:, 0] <= hi)]
    if not len(calc) or not len(obs):
        return None
    calc = _merge(calc, 0.08)
    calc[:, 1] *= 100 / calc[:, 1].max()
    calc = calc[calc[:, 1] >= MIN_LINE]
    if shift is None:
        top = calc[np.argsort(-calc[:, 1])][:5, 0]
        d = (obs[None, :] - top[:, None]).ravel()
        cands = np.unique(np.round(np.append(d[np.abs(d) <= max_shift], 0.0), 3))
    else:
        cands = [shift]
    best = None
    for z in cands:
        r = _evaluate(calc, obs, area, rest, float(z), tol)
        if r and (best is None or r[:2] > best[0][:2]):
            best = (r, float(z))
    if best is None:
        return None
    r, z = best
    if shift is None:  # Versatz aus allen Treffern mitteln (nach Intensität gewichtet)
        ks, js = r[5], r[6]
        z2 = float(np.clip(np.average(obs[js] - calc[ks, 0], weights=calc[ks, 1]), -max_shift, max_shift))
        r2 = _evaluate(calc, obs, area, rest, z2, tol)
        if r2 and r2[0] >= r[0] - 0.5:
            r, z = r2, z2
    pts, _, a, b, s, ks, js = r
    strong = calc[:, 1] >= STRONG
    return Hit(entry.path, entry.label, float(pts), int(strong[ks].sum()), int(strong.sum()), a, b, z, float(s),
               len(ks), int((rest[js] > 0).sum()), [(int(j), float(calc[k, 1])) for k, j in zip(ks, js)])


def _accept(h: Hit, first: bool) -> bool:
    if h.total == 0 or h.found < 0.5 * h.total:
        return False
    if first:
        return h.ref_fraction >= 0.5 and h.explained >= 0.15 and h.n_matched >= min(3, h.total) and h.score >= 30
    return h.ref_fraction >= 0.6 and h.explained >= 0.3 and h.n_new >= 2 and h.score >= 40


def search(tt, y, wavelength: float, files: list[Path], *, cache_dir: Path | None = None, tol: float = 0.15,
           max_shift: float = 0.2, min_rel: float = 3.0, max_phases: int = 3, progress=None, cancel=None) -> Result | None:
    """Sucht bis zu ``max_phases`` Phasen. ``progress(i, n, Name)``; ``cancel()`` wahr → ``None``."""
    tt, y = np.asarray(tt, float), np.asarray(y, float)
    if len(tt) < 20 or len(tt) != len(y) or not (np.isfinite(tt).all() and np.isfinite(y).all()):
        raise ValueError("Diffraktogramm mit mindestens 20 endlichen Punkten nötig")
    if not wavelength > 0 or not tol > 0 or max_shift < 0:
        raise ValueError("Wellenlänge und Toleranz müssen positiv sein")
    if not files:
        raise ValueError("Keine CIF-Dateien gefunden")
    peaks = strip_kalpha2(core.reflexes(tt, y, wavelength, min_rel), wavelength)
    if len(peaks) < 2:
        raise ValueError("Zu wenige Reflexe für die Phasensuche")
    obs = np.array([p.two_theta for p in peaks])
    area = _areas(peaks)
    rng = (float(tt.min()), float(tt.max()))
    tt_max = min(160.0, float(np.ceil((rng[1] + 1) / 10) * 10))
    entries, skipped = [], []
    for i, f in enumerate(files):
        if cancel and cancel():
            return None
        if progress:
            progress(i, len(files), Path(f).name)
        try:
            label, lines = simulate(f, wavelength, tt_max, cache_dir)
        except Exception as e:  # noqa: BLE001 – eine kaputte CIF darf die Suche nicht beenden
            skipped.append(f"{Path(f).name}: {e}")
            continue
        entries.append(Entry(Path(f), label, lines))

    rest = area.copy()
    phases: list[Hit] = []
    ranking: list[Hit] = []
    shift = None
    for round_ in range(max_phases):
        hits = []
        for e in entries:
            if cancel and cancel():
                return None
            if any(e.path == p.path for p in phases):
                continue
            h = score(e, obs, area, rest, rng, tol, max_shift, shift)
            if h:
                hits.append(h)
        hits.sort(key=lambda h: (-h.score, -h.found, str(h.path)))
        if round_ == 0:
            ranking = hits
        best = next((h for h in hits if _accept(h, not phases)), None)
        if best is None:
            break
        phases.append(best)
        shift = phases[0].shift
        for j, ic in best.match:
            fit = best.scale * ic
            rest[j] = 0.0 if rest[j] <= TEXTURE * fit else rest[j] - fit
        if rest.sum() < 0.05 * area.sum():
            break
    return Result(phases, ranking, peaks, [p for p, r in zip(peaks, rest) if r > 0], shift or 0.0, skipped)
