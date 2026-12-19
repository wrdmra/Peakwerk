"""Randles–Ševčík-Gleichung der Cyclovoltammetrie (reversibles Paar, lineare Diffusion)."""

from __future__ import annotations

import math

F = 96485.33212  # Faraday-Konstante, C/mol
R = 8.314462618  # J/(mol·K)


def peak_current(n: int, area_cm2: float, conc_mol_cm3: float, d_cm2_s: float, scan_v_s: float,
                 temperature: float = 298.15) -> float:
    """Spitzenstrom ip in A: ip = 0,4463·n·F·A·C·√(n·F·v·D/(R·T)).
    Einheiten: A in cm², C in mol/cm³, D in cm²/s, v in V/s, T in K. Alle Werte (auch n) müssen > 0 sein, sonst ``ValueError``."""
    raise NotImplementedError


def diffusion_from_slope(slope_a_per_sqrt_vs: float, n: int, area_cm2: float, conc_mol_cm3: float,
                         temperature: float = 298.15) -> float:
    """Diffusionskoeffizient D in cm²/s aus der Steigung der Geraden ip gegen √v (in A/(V/s)^0,5): Umkehrung von
    ``peak_current``, d. h. D = (Steigung/(0,4463·n·F·A·C))²·R·T/(n·F). Alle Werte > 0, sonst ``ValueError``."""
    raise NotImplementedError


def nernst_delta_ep(n: int, temperature: float = 298.15) -> float:
    """Erwarteter Spitzenabstand ΔEp eines reversiblen Paares in V: 2,218·R·T/(n·F) (bei 298,15 K und n = 1 etwa 0,057 V).
    n ≤ 0 oder T ≤ 0: ``ValueError``."""
    raise NotImplementedError


def reversible(delta_ep_v: float, n: int, temperature: float = 298.15, tolerance: float = 0.15) -> bool:
    """True, wenn der gemessene Spitzenabstand höchstens (1 + tolerance)·``nernst_delta_ep`` beträgt (und nicht negativ ist).
    delta_ep_v < 0 oder tolerance < 0: ``ValueError``."""
    raise NotImplementedError
