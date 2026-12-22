"""Dispersionsmittel: Viskosität und Brechungsindex bei Temperatur T, nur belegte Werte.

η: NIST Chemistry WebBook, Thermophysical Properties of Fluid Systems, Isobare 0,101325 MPa (abgerufen 22.12.2026),
10–60 °C in 5-K-Schritten; dazwischen ln η linear in 1/T. Ethanol: Sotiriadou et al., Int. J. Thermophys. 44 (2023) 40,
Gl. 13 (0,1 MPa, Unsicherheit 2,3 %).
n bei 632,8 nm aus refractiveindex.info: Wasser Daimon/Masumura 2007 (20 °C); Toluol, Ethanol Kedenburg 2012 (20 °C);
Methanol, Hexan, Cyclohexan Kozma 2005 (22 °C); Heptan Kerl/Varchmin 1995 (20 °C). Temperaturgang von n aus der
NIST-Dichte über Lorentz–Lorenz, (n²−1)/(n²+2) ∝ ρ; Ethanol ohne Dichte: n konstant.
"""

from __future__ import annotations

import numpy as np

T = (10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60)  # °C
RANGE = (T[0], T[-1])

# Schlüssel: (Name, n(t0), t0 in °C, η in mPa·s je T, ρ in kg/m³ je T)
SOLVENTS = {
    "water": ("Wasser", 1.33211, 20,
              (1.3059, 1.1376, 1.0016, 0.89002, 0.79722, 0.71913, 0.65273, 0.59577, 0.54652, 0.50362, 0.46604),
              (999.7, 999.1, 998.21, 997.05, 995.65, 994.03, 992.22, 990.21, 988.04, 985.69, 983.2)),
    "toluene": ("Toluol", 1.49361, 20,
                (0.66873, 0.6258, 0.58714, 0.5522, 0.5205, 0.49164, 0.46529, 0.44116, 0.419, 0.39859, 0.37975),
                (876.17, 871.53, 866.89, 862.24, 857.57, 852.89, 848.2, 843.49, 838.76, 834.0, 829.23)),
    "hexane": ("n-Hexan", 1.37434, 22,
               (0.34718, 0.32954, 0.31317, 0.29796, 0.28379, 0.27055, 0.25816, 0.24655, 0.23563, 0.22535, 0.21566),
               (668.35, 663.88, 659.38, 654.85, 650.29, 645.68, 641.03, 636.34, 631.6, 626.81, 621.96)),
    "heptane": ("n-Heptan", 1.38753, 20,
                (0.46277, 0.43642, 0.41229, 0.39014, 0.36973, 0.35087, 0.33341, 0.31719, 0.30209, 0.28801, 0.27484),
                (692.27, 688.07, 683.85, 679.61, 675.35, 671.06, 666.75, 662.4, 658.03, 653.62, 649.18)),
    "cyclohexane": ("Cyclohexan", 1.42382, 22,
                    (1.1728, 1.0656, 0.97251, 0.89119, 0.81983, 0.7569, 0.70111, 0.65141, 0.60689, 0.56681, 0.53057),
                    (788.03, 783.37, 778.68, 773.97, 769.23, 764.47, 759.68, 754.87, 750.02, 745.14, 740.23)),
    "methanol": ("Methanol", 1.32695, 22,
                 (0.68323, 0.63158, 0.5853, 0.54371, 0.50623, 0.47235, 0.44164, 0.41373, 0.3883, 0.36505, 0.34376),
                 (800.37, 795.69, 791.01, 786.33, 781.63, 776.91, 772.17, 767.39, 762.58, 757.72, 752.81)),
    "ethanol": ("Ethanol", 1.3603, 20, None, None),
}


def properties(key: str, t_c: float) -> tuple[float, float] | None:
    """(η in mPa·s, n) bei ``t_c`` °C; None außerhalb von ``RANGE``."""
    if not RANGE[0] <= t_c <= RANGE[1]:
        return None
    _, n0, t0, eta, rho = SOLVENTS[key]
    if eta is None:  # Ethanol
        x = 273.15 / (t_c + 273.15)
        return float(np.exp(-0.721846 * x**4 + 5.91281 * x**3 - 15.0092 * x**2 + 20.9305 * x - 3.62716)) / 1000, n0
    inv = 1 / (np.array(T) + 273.15)
    value = np.exp(np.interp(1 / (t_c + 273.15), inv[::-1], np.log(eta)[::-1]))
    r = (n0**2 - 1) / (n0**2 + 2) * np.interp(t_c, T, rho) / np.interp(t0, T, rho)
    return float(value), float(np.sqrt((1 + 2 * r) / (1 - r)))
