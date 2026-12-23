"""DOSY: Diffusionskoeffizient aus der Signalabnahme mit dem Gradienten (Stejskal–Tanner)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

GAMMA_H = 2.675222e8  # gyromagnetisches Verhältnis ¹H, rad/(s·T)
K_B = 1.380649e-23  # J/K


@dataclass
class DosyFit:
    d: float  # Diffusionskoeffizient, m²/s
    i0: float  # Intensität ohne Gradient
    sd: float  # Standardfehler von d, m²/s
    r2: float  # Bestimmtheitsmaß des Fits ln I gegen b


def b_value(g, delta: float, big_delta: float, gamma: float = GAMMA_H) -> np.ndarray:
    """b = (γ·g·δ)²·(Δ − δ/3) in s/m². g in T/m (Feld an der Probe), δ Gradientenlänge und Δ Diffusionszeit in s."""
    g = np.asarray(g, dtype=float)
    if delta <= 0 or big_delta <= 0 or gamma <= 0:
        raise ValueError("Gradientenparameter müssen größer als 0 sein")
    if big_delta <= delta / 3:
        raise ValueError("Ungültige Diffusionszeit")
    return (gamma * g * delta) ** 2 * (big_delta - delta / 3)


def fit_diffusion(g, intensity, delta: float, big_delta: float, gamma: float = GAMMA_H) -> DosyFit:
    """I = I0·exp(−D·b): lineare Anpassung von ln I gegen b (nur numpy). Punkte mit Intensität ≤ 0 werden ausgelassen.
    Weniger als 3 verbleibende Punkte oder weniger als 3 verschiedene Gradienten, ungleich lange Eingaben:
    ``ValueError``. ``sd`` ist der Standardfehler der Steigung (n−2 Freiheitsgrade; 0, wenn n = 2 + 0 Rest)."""
    g = np.asarray(g, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    if g.ndim != 1 or intensity.ndim != 1 or g.shape != intensity.shape:
        raise ValueError("Gradient und Intensität müssen gleich lange Felder sein")
    if delta <= 0 or big_delta <= 0 or gamma <= 0:
        raise ValueError("Gradientenparameter müssen größer als 0 sein")

    positive = (intensity > 0) & np.isfinite(intensity) & np.isfinite(g)
    g = g[positive]
    intensity = intensity[positive]
    if len(g) < 3:
        raise ValueError("Weniger als drei positive Punkte")
    if np.unique(g).size < 3:
        raise ValueError("Weniger als drei verschiedene Gradienten")

    b = b_value(g, delta, big_delta, gamma)
    if np.unique(b).size < 3:
        raise ValueError("Keine ausreichende Streuung im b-Wert")
    y = np.log(intensity)
    slope, intercept = np.polyfit(b, y, 1)
    fitted = slope * b + intercept
    residual = y - fitted
    ss_res = float(np.sum(residual * residual))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 if ss_tot == 0 else 1.0 - ss_res / ss_tot

    n = len(b)
    if ss_res == 0:
        sd = 0.0
    else:
        ss_x = float(np.sum((b - np.mean(b)) ** 2))
        sd = float(np.sqrt((ss_res / (n - 2)) / ss_x))
    d = float(-slope)
    i0 = float(np.exp(intercept))
    return DosyFit(d, i0, sd, float(r2))


def stokes_einstein_radius(d: float, temperature: float = 298.15, viscosity: float = 0.89e-3) -> float:
    """Hydrodynamischer Radius r = k_B·T/(6π·η·D) in m (T in K, η in Pa·s). d, T, η ≤ 0: ``ValueError``."""
    if d <= 0 or temperature <= 0 or viscosity <= 0:
        raise ValueError("Diffusionskoeffizient, Temperatur und Viskosität müssen größer als 0 sein")
    return float(K_B * temperature / (6 * np.pi * viscosity * d))


def is_dosy(path):
    from pathlib import Path
    p = Path(path)
    return all((p / f).is_file() for f in ("acqus", "acqu2s", "ser", "difflist"))


def parameters(path):
    """Gradienten in T/m, δ und Δ in Sekunden; Einheit muss explizit dokumentiert sein."""
    import nmrglue as ng
    from pathlib import Path
    import re
    p = Path(path)
    if not is_dosy(p):
        raise ValueError("Kein DOSY-Experiment mit difflist geladen.")
    acq = ng.bruker.read_acqus_file(str(p))["acqus"]
    # TopSpin schreibt die difflist ohne Einheit in G/cm (DOSY-AU-Programm); eine angegebene Einheit hat Vorrang.
    unit = next((str(acq[k]) for k in ("DIFLISTUNIT", "GRADUNIT", "GUNIT", "DIFFUNIT") if k in acq), "G/cm")
    values = []
    for line in (p / "difflist").read_text(encoding="utf-8", errors="replace").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        match = re.fullmatch(r"([-+0-9.eE]+)\s*(.*)", line)
        if not match:
            raise ValueError("Ungültige Gradientenliste.")
        suffix = (match[2] or unit).strip("<> ").lower().replace(" ", "")
        if suffix not in ("t/m", "g/cm"):
            raise ValueError("Gradienteneinheit fehlt oder ist nicht T/m bzw. G/cm.")
        values.append(float(match[1]) * (0.01 if suffix == "g/cm" else 1))
    d, pulses = acq.get("D", []), acq.get("P", [])
    big = float(d[20]) if len(d) > 20 else 0
    delta = float(pulses[30]) * 1e-6 if len(pulses) > 30 else 0
    # Bipolare Bruker-Programme (ledbpgp2s, dstebpgp3s …): P30 ist die halbe Gradientendauer, δ = 2·P30.
    if "bp" in str(acq.get("PULPROG", "")).strip("<> ").lower():
        delta *= 2
    # Die difflist aus dem AU-Programm dosy ist schon rechteckäquivalent (Rampe × Integralfaktor der Form × gcalib),
    # deshalb hier kein Formfaktor. Was in Δ − δ/3 fehlt (Form, bipolare Pause), liefert ``correction``.
    # D16 ist bei vielen Programmen Erholzeit; nur mit ausdrücklich dokumentierter Verwendung als δ übernehmen.
    if not delta and len(d) > 16 and str(acq.get("DOSYDELTA", "")).upper().strip("<>") == "D16":
        delta = float(d[16])
    b_value(values, delta, big)
    if len(values) < 3 or not np.isfinite(values).all():
        raise ValueError("Mindestens drei gültige Gradientenstufen erforderlich.")
    return np.array(values), delta, big


def form_integral(values) -> float:
    """∫ f·(1−f) du über u = t/δ; f ist das normierte Zeitintegral der Gradientenform (Stützstellen je konstant).
    Rechteck 1/6, halbe Sinuswelle 1/8."""
    v = np.asarray(values, dtype=float)
    if v.ndim != 1 or not v.size or not np.isfinite(v).all() or v.sum() <= 0:
        raise ValueError("Ungültige Gradientenform.")
    f = np.concatenate(([0.0], np.cumsum(v))) / v.sum()
    a, b = f[:-1], f[1:]
    m = (a + b) / 2
    return float(np.mean(a * (1 - a) + 4 * m * (1 - m) + b * (1 - b)) / 6)  # Simpson, je Abschnitt exakt


def read_shape(path) -> np.ndarray:
    """Amplituden einer Bruker-Formdatei (JCAMP, ``lists/gp/<Name>``)."""
    from pathlib import Path

    values, inside = [], False
    for line in Path(path).read_text(encoding="latin-1").splitlines():
        if line.startswith("##"):
            inside = line.startswith(("##XYDATA", "##XYPOINTS"))
        elif inside and line.strip():
            values.append(float(line.split(",")[0].split()[0]))
    return np.array(values)


def correction(path) -> dict:
    """Vorschlag für Δ′ = Δ − δ/3 + shift (s) aus b = γ²∫F(t)²dt (Stejskal–Tanner) für Gradientenform und, bei
    bipolaren Paaren, die Pause τ = D16 + P2 zwischen den Hälften: monopolar Δ′ = Δ − 2I·δ, bipolar
    Δ′ = Δ − (1/4 + I/2)·δ − τ/2 mit I = ``form_integral``. Rechteck bipolar ergibt Δ − δ/3 − τ/2.
    ``known`` ist False bei anderen Pulsfolgen (dann shift 0)."""
    import re
    from pathlib import Path

    import nmrglue as ng

    _, delta, big = parameters(path)
    acq = ng.bruker.read_acqus_file(str(path))["acqus"]
    pulprog = str(acq.get("PULPROG", "")).strip("<> ").lower()
    names = acq.get("GPNAM", [])
    shape = str(names[6]).strip("<> ") if len(names) > 6 else ""
    info = dict(shift=0.0, delta=delta, big=big, pulprog=pulprog, shape=shape, integral=None, gap=0.0, known=False)
    # shortcut: nur ledgp/stegp/ledbpgp/stebpgp (Aufbau in den Bruker-Pulsprogrammen gesehen); Doppel-Echo (dste…),
    # oneshot u. a. erst mit eigener b-Formel.
    match = re.match(r"(?:led|ste)(bp)?(?:es)?gp", pulprog)
    if not match:
        return info
    info["known"] = True
    integral = 1 / 6
    file = Path(path) / "lists" / "gp" / shape
    if shape and Path(shape).name == shape and file.is_file():
        try:
            integral = info["integral"] = form_integral(read_shape(file))
        except ValueError:
            pass
    if match[1]:
        d, p = acq.get("D", []), acq.get("P", [])
        info["gap"] = (float(d[16]) if len(d) > 16 else 0.0) + (float(p[2]) * 1e-6 if len(p) > 2 else 0.0)
        share = 0.25 + integral / 2
    else:
        share = 2 * integral
    info["shift"] = (1 / 3 - share) * delta - info["gap"] / 2
    return info


def load(path):
    from . import relax
    gradients, _, _ = parameters(path)
    return relax.load(path, coordinates=gradients)


def spectrum_rows(spec, lo, hi=None):
    """Intensitäten aus gleich verarbeiteten SER-Zeilen, am Peak oder im Integralbereich."""
    from . import relax
    g, delta, big = parameters(spec.path)
    if spec.series is None or len(g) != len(spec.series):
        raise ValueError("Gradientenliste und SER-Zeilen stimmen nicht überein.")
    phased = [spec.phased(row) for row in spec.series]
    if hi is None:
        i = int(np.argmin(abs(spec.ppm - lo)))
        intensities = [float(y[i] - np.median(y)) for y in phased]
    else:
        sl = spec.window(lo, hi)
        intensities = [relax.region_integral(y, sl) for y in phased]
    return np.column_stack((g, intensities)), delta, big
