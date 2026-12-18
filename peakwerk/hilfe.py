"""Kurzhilfe je Methode (F1 bzw. Menü Hilfe). Ein Eintrag je Klasse in ``app.MODULES``; Texte nach den README-Abschnitten."""

from __future__ import annotations

HILFE: dict[str, str] = {
    "NmrView": "",
    "IrView": "",
    "MsView": "",
    "UvView": "",
    "ChromView": "",
    "ThermalView": "",
    "XrdView": "",
    "PlView": "",
    "CvView": "",
    "DecayView": "",
    "EprView": "",
    "RamanView": "",
    "CdView": "",
    "CifView": "",
    "DlsView": "",
}


def hilfe_text(widget) -> str:
    """Hilfetext der Methode, zu der das Widget gehört (leer, wenn es keinen gibt)."""
    return HILFE.get(type(widget).__name__, "")
