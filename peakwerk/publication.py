"""Gemeinsamer Inhalt für Experimentalteil und Supporting Information."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore as C, QtGui as G

from . import characterisation, probe
from .ms import core as msc
from .nmr import core
from .nmr.view2d import contour_image

METHODS = ("NMR", "IR", "MS", "UV/Vis", "HPLC / GC", "TGA / DSC", "PXRD", "PL", "CV",
           "τ", "EPR", "Raman", "CD", "CIF", "DLS")


@dataclass
class Section:
    label: str
    source: str
    text: str
    plot: object = None
    warning: str = ""
    block: str = ""  # eigener Textabschnitt vor der Charakterisierung (Molekül)


@dataclass
class Trace:
    x: np.ndarray
    y: np.ndarray
    horizontal: str
    vertical: str


def collect(window):
    """Alle Experimente der gewählten NMR-Probe, andere Methoden einzeln abwählbar."""
    nmr, ir, ms, *rest = window.views
    sections = []
    head = window.sample_head()
    if head:
        formula = window._formula() if window.sample.get("mass") else None
        source = f"Molmasse aus {msc.hill(formula)}" if formula else "Charakterisierung"
        sections.append(Section("Probe", source, head))
    evans = window._evans_line()
    if evans:
        sections.append(Section("Evans", "Charakterisierung", evans))
    for ds in window.nmr_sets():
        s = ds.spec
        if getattr(s, "derived", False):
            continue
        if hasattr(ds, "mults"):
            special = s.pulprog.lower().startswith(("dept", "apt", "jmod"))
            label = core._nuc(s.nucleus) + " NMR" + (" · " + s.pulprog if special else "")
            text = " ".join(characterisation.nmr_lines([ds]))
            warning = "" if text or special else "Signalliste fehlt"
        else:
            label = f"{s.kind} ({core._nuc(s.nuc2)} / {core._nuc(s.nuc1)})"
            text, warning = "", ""
        if not s.solvent:
            warning = (warning + " · " if warning else "") + "Lösungsmittel fehlt"
        sections.append(Section(label, s.path.name, text, ds, warning))
    if ir.path and window.belongs(ir):
        text = ir.exp_line() if ir.res else ""
        x, y = ir.curve.getOriginalDataset()
        if x is not None and len(x) > 1:
            if x[0] < x[-1]:
                x, y = x[::-1], y[::-1]
            trace = Trace(x, y, "ν̃ / cm⁻¹", "T (norm.) / %" if ir.trans.isChecked() else "A (norm.)")
            sections.append(Section("IR", ir.path.name, text, trace, "" if text else "IR nicht ausgewertet"))
    own_ms = window.belongs(ms)
    value = ms._found() if own_ms else None
    valid = value is not None and math.isfinite(value) and value > 0
    mass = ms.line() if valid else ""
    measured = ms._ea_found() if own_ms else {}
    ea = ms.ea_line() if measured and all(math.isfinite(x) and 0 <= x <= 100 for x in measured.values()) else ""
    if own_ms and (ms.path or ms.formula.text().strip() or ms.found.text().strip()):
        sections.append(Section("MS", ms.path.name if ms.path else "HRMS", mass, ms.plot if ms.path else None,
                                "" if mass else "Formel oder gültiges gemessenes m/z fehlt"))
    if measured:
        sections.append(Section("CHNS", "CHNS", ea, warning="" if ea else "Formel oder Messwerte prüfen"))
    for label, view in zip(METHODS[3:], rest):
        if view.path and window.belongs(view):
            plot = None if label == "CIF" and not view.struct else view.plot
            if label == "UV/Vis" and len(view.x) > 1:
                plot = Trace(view.x, view.y, "λ / nm", "−lg R" if view.km.isChecked() else "A")
            text = view.exp_line()
            sections.append(Section(label, view.path.name, text, plot, "" if text else "Ergebniszeile fehlt"))
    mol, props = window.probe_molecule()
    if mol:
        view = window.views[16]
        sections.append(Section("Molekül", probe.label(mol), "", view.image_of(840, 640), block=probe.text(mol, props, view.prediction)))
    scheme = _scheme(window)
    if scheme is not None:
        sections.append(Section("Reaktionsschema", "Ansatzrechner", "", scheme))
    return sections


def _scheme(window):
    """Reaktionsschema des Ansatzrechners, nur wenn dort für den Export angehakt."""
    state = window.table_tool_state().get("ansatz_dialog") or {}
    if not state.get("publish_scheme"):
        return None
    from . import ansatz, ansatz_view

    rows = [ansatz.Row.from_dict(d) for d in state.get("rows", [])]
    try:
        svg = ansatz.scheme_svg(rows, ansatz.calculate(rows, state.get("ref")), state.get("conditions", ""),
                                state.get("temperature", ""), state.get("time", ""), state.get("language") == "Deutsch")
    except ValueError:
        return None
    return ansatz_view.scheme_image(svg)


def check(window, sections, procedure):
    warnings = [f"{s.label} ({s.source}) – {s.warning}" for s in sections if s.warning]
    if not procedure.strip():
        warnings.append("Durchführung fehlt.")
    if not window.sample.get("mass"):
        warnings.append("Keine isolierte Masse angegeben.")
    elif not window._molar_mass():
        warnings.append("Molmasse fehlt. Ausbeute kann nicht berechnet werden.")
    for label in ("¹H NMR", "¹³C NMR", "IR", "MS"):
        if not any(s.label == label for s in sections):
            warnings.append(f"{label} nicht enthalten.")
    return warnings


def format_line(text, language, profile):
    """Redaktionelle Vorlagen. Messwerte und manuell eingegebene Texte bleiben erhalten."""
    if language == "Deutsch":
        if text.startswith("Yield: "):
            text = "Ausbeute " + text[7:]
        text = text.replace("; mp ", "; Schmp. ").replace("Evans method", "Evans-Methode")
        if text.startswith("mp "):
            text = "Schmp. " + text[3:]
        if text.startswith(("HRMS (", "Anal. calcd")):
            text = text.replace("calcd for", "ber. für").replace(", found ", ", gef. ").replace("Found:", "Gef.")
    if profile == "RSC":
        text = text.replace(" δ ", " δ = ").replace("calcd for", "calculated for")
    elif profile == "Wiley":
        text = text.replace(") δ ", "): δ = ").replace("calcd for", "calcd. for")
    return text


def contents(sections, title, procedure, language, profile):
    """Nummerierte Textabschnitte und Abbildungen mit einheitlichen Verweisen in allen Formaten."""
    de = language == "Deutsch"
    front = []
    if procedure.strip():
        front.append(("Durchführung" if de else "Experimental procedure", procedure.strip()))
    lines = [format_line(s.text, language, profile) for s in sections if s.text]
    front += [("Molekül" if de else "Molecule", s.block) for s in sections if s.block]
    if lines:
        if profile == "ACS":
            body = "\n".join(x.rstrip(".") + "." for x in lines)
        elif profile == "RSC":
            body = ". ".join(x.rstrip(".") for x in lines) + "."
        else:
            body = characterisation.paragraph(lines)
        front.append(("Charakterisierung" if de else "Characterization", body))
    figures = []
    for item in sections:
        if item.plot is None:
            continue
        tag = ("Abbildung" if de else "Figure") + f" S{len(figures)+1}"
        label = "Reaction scheme" if not de and item.label == "Reaktionsschema" else item.label
        if hasattr(item.plot, "spec"):
            s = item.plot.spec
            freq = getattr(s, "mhz", None) or getattr(s, "mhz2", None)
            meta = [f"{freq:.0f} MHz" if freq else "", s.solvent or ""]
            label += "  " + ", ".join(filter(None, meta))
        figures.append((f"{tag}. {label}".strip(), item.plot))
    return title.strip(), front, figures


def image(plot):
    """1D und 2D aus den Daten statt aus dem gerade sichtbaren NMR-Reiter zeichnen."""
    if isinstance(plot, G.QImage):  # fertiges Bild (Strukturbild)
        return plot
    trace = isinstance(plot, Trace)
    if not trace and not hasattr(plot, "spec"):
        from pyqtgraph.exporters import ImageExporter
        exporter = ImageExporter(plot.getPlotItem())
        exporter.parameters()["width"] = 2400
        exporter.parameters()["background"] = G.QColor("white")
        return exporter.export(toBytes=True)

    s = None if trace else plot.spec
    two = not trace and not hasattr(plot, "mults")
    y_axis = two or trace
    out = G.QImage(2400, 2040 if two else 1160, G.QImage.Format.Format_RGB32)
    out.fill(G.QColor("white"))
    painter = G.QPainter(out)
    try:
        painter.setRenderHint(G.QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(G.QPainter.RenderHint.SmoothPixmapTransform)
        area = C.QRectF(225 if y_axis else 95, 55, 2075 if y_axis else 2205, out.height()-245)
        ink = G.QColor("#182b40")
        font = G.QFont("Arial")
        font.setPixelSize(36)
        painter.setFont(font)
        painter.setPen(G.QPen(ink, 3))
        horizontal = plot.horizontal if trace else f"δ ({core._nuc(s.nuc2 if two else s.nucleus)}) / ppm"
        if two:
            axes = [s.f2, s.f1]
            rgba = np.ascontiguousarray(contour_image(s.data, plot.level, s.signed))
            frame = G.QImage(rgba.data, rgba.shape[1], rgba.shape[0], rgba.strides[0], G.QImage.Format.Format_RGBA8888)
            painter.drawImage(area, frame)
            painter.drawRect(area)
        else:
            axis = np.asarray(plot.x if trace else s.ppm, dtype=float)
            y = np.asarray(plot.y if trace else s.real, dtype=float)
            if not np.all(np.isfinite(y)) or not np.all(np.isfinite(axis)) or axis[0] == axis[-1]:
                raise ValueError(f"Ungültige Daten für {horizontal}.")
            low, high = float(np.min(y)), float(np.max(y))
            pad = (high-low or 1) * 0.04
            low, high = low-pad, high+pad
            axes = [axis, (high, low)] if trace else [axis]
            x = area.left() + (axis-axis[0]) * area.width() / (axis[-1]-axis[0])
            y = area.bottom() - area.height() * (y-low) / (high-low)
            painter.setPen(G.QPen(G.QColor("#174762"), 2))
            painter.drawPath(pg.arrayToQPath(x, y, connect="all"))
        painter.setPen(G.QPen(ink, 3))
        painter.drawLine(area.bottomLeft(), area.bottomRight())
        center = C.Qt.AlignmentFlag.AlignCenter
        if trace:
            painter.drawLine(area.topLeft(), area.bottomLeft())
        for vertical, axis in enumerate(axes):
            length = abs(float(axis[-1]-axis[0]))
            if not length:
                continue
            unit = 10 ** math.floor(math.log10(length/10))
            step = next(k*unit for k in (1, 2, 2.5, 5, 10) if k*unit >= length/13)
            for i in range(math.ceil(min(axis[0], axis[-1])/step), math.floor(max(axis[0], axis[-1])/step)+1):
                frac = (i*step-axis[0])/(axis[-1]-axis[0])
                if vertical:
                    y0 = area.top() + area.height()*frac
                    painter.drawLine(C.QPointF(area.left()-16, y0), C.QPointF(area.left(), y0))
                    painter.drawText(C.QRectF(57, y0-29, 145, 58), center, f"{i*step:g}")
                else:
                    x0 = area.left() + area.width()*frac
                    painter.drawLine(C.QPointF(x0, area.bottom()), C.QPointF(x0, area.bottom()+16))
                    painter.drawText(C.QRectF(x0-88, area.bottom()+18, 176, 58), center, f"{i*step:g}")
        painter.drawText(C.QRectF(area.left(), area.bottom()+81, area.width(), 65), center, horizontal)
        if y_axis:
            painter.rotate(-90)
            label = plot.vertical if trace else f"δ ({core._nuc(s.nuc1)}) / ppm"
            painter.drawText(C.QRectF(-area.bottom(), 0, area.height(), 60), center, label)
    finally:
        painter.end()
    return out
