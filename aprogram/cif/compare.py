"""Paarweiser Vergleich mit der geöffneten Verfeinerung als Referenz."""
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import re

import gemmi
import numpy as np

from . import core


METRICS = (
    ("R1 (Schwelle)", "_refine_ls_r_factor_gt", 5),
    ("R1 (alle)", "_refine_ls_r_factor_all", 5),
    ("wR2", "_refine_ls_wr_factor_ref", 5),
    ("GooF", "_refine_ls_goodness_of_fit_ref", 4),
    ("Rint", "_diffrn_reflns_av_r_equivalents", 5),
    ("Δρ max / e Å⁻³", "_refine_diff_density_max", 4),
    ("Δρ min / e Å⁻³", "_refine_diff_density_min", 4),
    ("Reflexe (Verfeinerung)", "_refine_ls_number_reflns", 0),
    ("Parameter", "_refine_ls_number_parameters", 0),
    ("Restraints", "_refine_ls_number_restraints", 0),
    ("Temperatur / K", "_diffrn_ambient_temperature", 2),
    ("Wellenlänge / Å", "_diffrn_radiation_wavelength", 5),
    ("Atomlagen", "sites", 0),
    ("Q-Peaks", "peaks", 0),
    ("Höchster Q-Peak / e Å⁻³", "highest", 4),
)
METRIC_HEADERS = ["Kennzahl", "A", "B", "B − A"]
ATOM_HEADERS = ["Atom", "Änderung", "Weg / Å", "Besetzung A", "Besetzung B", "Gruppe A", "Gruppe B"]
DASH = "—"


@dataclass
class Comparison:
    metrics: list
    atoms: list
    notes: list


def _values(d, loops):
    values = {}
    for _, key, _ in METRICS:
        if key in d:
            value = core.number(d[key])
            if value is not None and np.isfinite(value):
                values[key] = value
    values["sites"] = len(core._sites(loops))
    key = "_aprogram_peak_height"
    heights = core._loop(loops, key).get(key)
    if heights:
        values.update(peaks=len(heights), highest=max(map(float, heights)))
    return values


def _symmetry(loops):
    for key in ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz"):
        if ops := core._loop(loops, key).get(key):
            try:
                return {gemmi.Op(op).wrap().triplet() for op in ops}
            except (RuntimeError, ValueError):
                return None
    return None


def _atoms(d, loops):
    # SHELX gewichtet die SOF auf Speziallagen mit der relativen Multiplizität.
    ops = core.symops(loops) if d.get("source_format") == "shelx" else []
    by_name = defaultdict(list)
    lp = core._loop(loops, "_atom_site_label")
    unknown = {name for name, value in zip(lp.get("_atom_site_label", []), lp.get("_atom_site_occupancy", []))
               if core.number(value) is None}
    for label, element, xyz, occ, _, part in core._sites(loops):
        if label in unknown:
            occ = None
        elif len(ops) > 1:
            stabilizer = 0
            for rotation, translation in ops:
                shift = rotation @ xyz + translation - xyz
                if np.max(np.abs(shift - np.rint(shift))) < 1e-5:
                    stabilizer += 1
            occ *= max(1, stabilizer)
        by_name[label.casefold()].append((label, element, xyz, occ, part))
    return by_name


def _changes(left, right, cell):
    changes = []
    for key in sorted(left.keys() | right.keys()):
        a, b = left.get(key, []), right.get(key, [])
        label = (a or b)[0][0]
        if len(a) > 1 or len(b) > 1:
            changes.append((0, [label, "Name mehrdeutig"] + [DASH]*5))
            continue
        reasons = []
        distance = None
        if not a or not b:
            reasons.append("neu" if b else "entfernt")
        else:
            _, ea, xa, oa, pa = a[0]
            _, eb, xb, ob, pb = b[0]
            if ea != eb:
                reasons.append(f"{ea} → {eb}")
            if oa is None or ob is None:
                reasons.append("Besetzung unklar")
            elif abs(oa-ob) >= .00005:
                reasons.append("Besetzung")
            if pa != pb:
                reasons.append("Gruppe")
            if cell is not None and np.isfinite([xa, xb]).all():
                distance = cell.find_nearest_pbc_image(gemmi.Fractional(*xa), gemmi.Fractional(*xb)).dist()
                if distance >= .0005:
                    reasons.append("Position")
        if reasons:
            changes.append((distance or 0, [label, ", ".join(reasons),
                            f"{distance:.3f}" if distance is not None else DASH,
                            *[f"{x[0][3]:.4f}" if x and x[0][3] is not None else DASH for x in (a, b)],
                            *[str(x[0][4]) if x else DASH for x in (a, b)]]))
    return [row for _, row in sorted(changes, key=lambda x: -x[0])]


def compare(reference, candidate):
    da, la = reference
    db, lb = candidate
    a, b = _values(da, la), _values(db, lb)
    metrics, notes = [], []
    for name, key, digits in METRICS:
        if key not in a and key not in b:
            continue
        delta = DASH
        if key in a and key in b:
            delta = f"{b[key]-a[key]:+.{digits}f}"
        metrics.append([name, *[f"{v[key]:.{digits}f}" if key in v else DASH for v in (a, b)], delta])
    for key, title in (("_refine_ls_number_reflns", "Reflexzahl"), ("_diffrn_radiation_wavelength", "Wellenlänge"),
                       ("_diffrn_ambient_temperature", "Temperatur")):
        if key in a and key in b and not np.isclose(a[key], b[key]):
            notes.append(f"{title} weicht ab.")
    threshold = [core.get(d, ["_reflns_threshold_expression"]) for d in (da, db)]
    if threshold[0] != threshold[1]:
        notes.append("R1-Schwellen unterschiedlich oder unvollständig.")
    if not a["sites"] or not b["sites"]:
        notes.append("Atomkoordinaten fehlen. Kein Atomvergleich.")
        return Comparison(metrics, [], notes)
    ca, cb = core.cell(da), core.cell(db)
    sa, sb = _symmetry(la), _symmetry(lb)
    cell = None
    if not all(ca) or not all(cb) or not np.allclose(ca, cb, rtol=.002, atol=.005):
        notes.append("Zellen unterschiedlich oder unvollständig.")
    elif not sa or sa != sb:
        notes.append("Symmetrieoperationen unterschiedlich oder unbekannt.")
    else:
        cell = gemmi.UnitCell(*ca)
    if cell is None:
        notes.append("Kein Positionsvergleich.")
    return Comparison(metrics, _changes(_atoms(da, la), _atoms(db, lb), cell), notes)


HISTORY = ("R1 (Schwelle)", "R1 (alle)", "wR2", "GooF", "Δρ max / e Å⁻³", "Δρ min / e Å⁻³",
           "Reflexe (Verfeinerung)", "Parameter", "Restraints")
CONDITIONS = (("_refine_ls_number_reflns", "Reflexzahl"), ("_reflns_threshold_expression", "R1-Schwelle"),
              ("_refine_ls_weighting_details", "Gewichtung"))


def history(runs):
    """Kennzahlen mehrerer Läufe in Laufreihenfolge. ``runs``: [(Name, (d, loops))].
    Rückgabe (Zeilen [Kennzahl, Wert je Lauf oder None], Hinweise). Fehlende Werte bleiben None, damit
    Tabelle und Diagramm eine Lücke zeigen. Kein Lauf wird nach den Kennzahlen ausgewählt oder bewertet."""
    values = [_values(d, loops) for _, (d, loops) in runs]
    rows = [[name, *(v.get(key) for v in values)] for name, key, _ in METRICS
            if name in HISTORY and any(key in v for v in values)]
    notes = []
    first = runs[0][1][0] if runs else {}
    for k, (name, (d, _)) in enumerate(runs[1:], 2):
        differ = [title for key, title in CONDITIONS if str(d.get(key, "")).strip() != str(first.get(key, "")).strip()]
        if differ:
            notes.append(f"Lauf {k} ({name}): {', '.join(differ)} abweichend oder unbekannt – nur eingeschränkt "
                         "mit Lauf 1 vergleichbar.")
    return rows, notes


def digits(name):
    return next(n for label, _, n in METRICS if label == name)


def provenance(path, d):
    """(Programmversion, Eingabedateien, Protokoll) eines Laufs aus der Datei und gleichnamigen Nachbardateien.
    shortcut: Version nur aus _computing_structure_refinement oder einem „SHELXL-2018/3“-Muster, sonst leer."""
    path = Path(path)
    version = str(d.get("_computing_structure_refinement", "")).strip(" '\";")
    if not version:
        try:
            text = path.read_text(encoding="utf-8", errors="replace")
        except OSError:
            text = ""
        match = re.search(r"\bSHELX[LT]?[- ]?\d{4}/\d+", text, re.I)
        version = match.group(0) if match else ""
    inputs = [p for p in (path.with_suffix(s) for s in (".ins", ".hkl", ".fab")) if p != path and p.is_file()]
    log = path.with_suffix(".lst")
    return version, inputs, log if log.is_file() else None
