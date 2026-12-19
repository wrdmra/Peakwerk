"""Randles–Ševčík-Gleichung der Cyclovoltammetrie (reversibles Paar, lineare Diffusion)."""

from __future__ import annotations

import math

F = 96485.33212  # Faraday-Konstante, C/mol
R = 8.314462618  # J/(mol·K)


def peak_current(n: int, area_cm2: float, conc_mol_cm3: float, d_cm2_s: float, scan_v_s: float,
                 temperature: float = 298.15) -> float:
    """Spitzenstrom ip in A: ip = 0,4463·n·F·A·C·√(n·F·v·D/(R·T)).
    Einheiten: A in cm², C in mol/cm³, D in cm²/s, v in V/s, T in K. Alle Werte (auch n) müssen > 0 sein, sonst ``ValueError``."""
    if n <= 0 or area_cm2 <= 0 or conc_mol_cm3 <= 0 or d_cm2_s <= 0 or scan_v_s <= 0 or temperature <= 0:
        raise ValueError("Alle Werte müssen positiv sein")
    return 0.4463 * n * F * area_cm2 * conc_mol_cm3 * math.sqrt(n * F * scan_v_s * d_cm2_s / (R * temperature))


def diffusion_from_slope(slope_a_per_sqrt_vs: float, n: int, area_cm2: float, conc_mol_cm3: float,
                         temperature: float = 298.15) -> float:
    """Diffusionskoeffizient D in cm²/s aus der Steigung der Geraden ip gegen √v (in A/(V/s)^0,5): Umkehrung von
    ``peak_current``, d. h. D = (Steigung/(0,4463·n·F·A·C))²·R·T/(n·F). Alle Werte > 0, sonst ``ValueError``."""
    if slope_a_per_sqrt_vs <= 0 or n <= 0 or area_cm2 <= 0 or conc_mol_cm3 <= 0 or temperature <= 0:
        raise ValueError("Alle Werte müssen positiv sein")
    faktor = slope_a_per_sqrt_vs / (0.4463 * n * F * area_cm2 * conc_mol_cm3)
    return faktor * faktor * R * temperature / (n * F)


def nernst_delta_ep(n: int, temperature: float = 298.15) -> float:
    """Erwarteter Spitzenabstand ΔEp eines reversiblen Paares in V: 2,218·R·T/(n·F) (bei 298,15 K und n = 1 etwa 0,057 V).
    n ≤ 0 oder T ≤ 0: ``ValueError``."""
    if n <= 0 or temperature <= 0:
        raise ValueError("n und Temperatur müssen positiv sein")
    return 2.218 * R * temperature / (n * F)


def reversible(delta_ep_v: float, n: int, temperature: float = 298.15, tolerance: float = 0.15) -> bool:
    """True, wenn der gemessene Spitzenabstand höchstens (1 + tolerance)·``nernst_delta_ep`` beträgt (und nicht negativ ist).
    delta_ep_v < 0 oder tolerance < 0: ``ValueError``."""
    if delta_ep_v < 0 or tolerance < 0:
        raise ValueError("Spitzenabstand und Toleranz dürfen nicht negativ sein")
    return delta_ep_v <= (1.0 + tolerance) * nernst_delta_ep(n, temperature)
