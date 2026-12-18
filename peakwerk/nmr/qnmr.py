"""qNMR-Gehalt mit Messunsicherheit (GUM, Fortpflanzung relativer Standardunsicherheiten)."""

from __future__ import annotations

from dataclasses import dataclass
from math import sqrt

from .core import qnmr_content

PARTS = ("i_a", "i_s", "mw_a", "mw_s", "w_a", "w_s", "p_s")  # Größen mit Unsicherheit; die H-Zahlen sind exakt


@dataclass
class QnmrResult:
    content: float  # Gehalt in %, wie ``core.qnmr_content``
    u: float  # kombinierte Standardunsicherheit, in %-Punkten (k = 1)
    expanded: float  # erweiterte Unsicherheit k·u, in %-Punkten
    k: float
    shares: dict[str, float]  # Anteil jeder Größe in ``PARTS`` an der Varianz (Summe 1; alle 0, wenn keine Unsicherheit)


def qnmr_uncertainty(i_a: float, n_a: float, mw_a: float, w_a: float,
                     i_s: float, n_s: float, mw_s: float, w_s: float, p_s: float = 100.0, *,
                     u_i_a: float = 0.0, u_i_s: float = 0.0, u_mw_a: float = 0.0, u_mw_s: float = 0.0,
                     u_w_a: float = 0.0, u_w_s: float = 0.0, u_p_s: float = 0.0, k: float = 2.0) -> QnmrResult:
    """Gehalt (Formel von ``qnmr_content``) mit Unsicherheit. Die ``u_*`` sind relative Standardunsicherheiten
    (Anteile, 0,01 = 1 %) von Integral, Molmasse, Einwaage (Analyt a, Standard s) und Reinheit des Standards.
    Das Ergebnis ist ein Produkt aus Potenzen ±1, daher gilt (u/P)² = Σ u_rel². Negatives ``u_*`` oder ``k`` ≤ 0:
    ``ValueError``; Fehler der Eingangswerte wie bei ``qnmr_content``."""
    content = qnmr_content(i_a, n_a, mw_a, w_a, i_s, n_s, mw_s, w_s, p_s)
    uncertainties = {
        "i_a": u_i_a,
        "i_s": u_i_s,
        "mw_a": u_mw_a,
        "mw_s": u_mw_s,
        "w_a": u_w_a,
        "w_s": u_w_s,
        "p_s": u_p_s,
    }
    if any(value < 0 for value in uncertainties.values()):
        raise ValueError("Unsicherheiten dürfen nicht negativ sein")
    if k <= 0:
        raise ValueError("Erweiterungsfaktor muss positiv sein")

    variance = sum(value * value for value in uncertainties.values())
    shares = {
        name: value * value / variance if variance else 0.0
        for name, value in uncertainties.items()
    }
    u = content * sqrt(variance)
    return QnmrResult(content, u, k * u, k, shares)
