"""Lokale Plausibilitätsprüfungen für den Kristallbericht."""
import re
from collections import defaultdict

import numpy as np

from . import core


def symmetry(d, lps):
    import gemmi

    hm = core.get(d, ["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m", "_space_group_name_h-m_ref"])
    hall = core.get(d, ["_space_group_name_hall", "_symmetry_space_group_name_hall"])
    it = core.get(d, ["_space_group_it_number", "_symmetry_int_tables_number"])
    groups = []
    if hm:
        alpha, _, gamma = core.cell(d)[3:]
        groups.append(gemmi.find_spacegroup_by_name(hm, alpha, gamma))
    if hall:
        groups.append(next((g for g in gemmi.spacegroup_table() if g.hall.split() == hall.split()), None))
    if it:
        groups.append(gemmi.get_spacegroup_reference_setting(int(it))
                      if it.isdecimal() and len(it) <= 3 and 1 <= int(it) <= 230 else None)
    if None in groups or len({g.number for g in groups}) > 1:
        yield "Raumgruppe", " / ".join(filter(None, (hm, hall, it))), 2, "Unbekannte oder widersprüchliche Angaben"
    keys = ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz")
    raw = next((lp[k] for lp in lps for k in keys if lp.get(k)), [])
    if not raw:
        yield "Symmetrie", "keine Operationen", 1, "Nur Identität angenommen"
        return
    ops = set()
    duplicate = False
    for entry in raw:
        try:
            op = gemmi.Op(entry)
            if abs(op.det_rot()) != op.DEN ** 3:
                raise ValueError
            canonical = op.wrap().triplet()
            duplicate |= canonical in ops
            ops.add(canonical)
        except (ValueError, RuntimeError):
            yield "Symmetrieoperation", entry, 2, "Ungültige Operation"
    if "x,y,z" not in ops:
        yield "Symmetrie", "Identität fehlt", 2, "Operationen auf Vollständigkeit prüfen"
    if duplicate:
        yield "Symmetrie", "Duplikate", 1, "Mehrfach angegebene Operationen prüfen"
    group = next((g for g in groups if g), None)
    if group:
        expected = {op.wrap().triplet() for op in group.operations()}
        if len(ops) != len(expected):
            yield "Symmetrie", f"{len(ops)} statt {len(expected)}", 2, f"Anzahl für {group.xhm()} prüfen"
        elif ops != expected and (hm or hall):
            yield "Symmetrie", group.xhm(), 1, "Operationen weichen ab. Aufstellung und Ursprung prüfen"
    if d.get("symmetry_note"):
        yield "Symmetrie", "abgeleitet", 1, d["symmetry_note"]


def disorder(lps):
    lp = core._loop(lps, "_atom_site_label")
    alternatives = defaultdict(dict)
    for i, label in enumerate(lp.get("_atom_site_label", [])):
        if "_atom_site_occupancy" not in lp:
            continue
        occ = core.number(lp["_atom_site_occupancy"][i])
        if occ is None or not 0 <= occ <= 1:
            yield "Besetzung", label, 2, "Besetzung fehlt oder liegt außerhalb von 0 bis 1"
            continue
        part = lp["_atom_site_disorder_group"][i] if "_atom_site_disorder_group" in lp else "."
        if part in (".", "?", "0", ""):
            if 0 < occ < 1:
                yield "Teilbesetzung", f"{label} · {occ:g}", 1, "Keine Gruppe angegeben. Speziallage prüfen"
            continue
        assembly = lp["_atom_site_disorder_assembly"][i] if "_atom_site_disorder_assembly" in lp else "."
        # Nur passende Platznamen (z. B. C2A/C2B) innerhalb derselben Baugruppe vergleichen.
        match = re.fullmatch(r"(.+\d)[A-Za-z]", label)
        if match:
            alternatives[assembly, match[1]][part] = occ
    for (_, site), parts in alternatives.items():
        total = sum(parts.values())
        if len(parts) > 1 and abs(total - 1) > 0.02:
            yield "Fehlordnung", f"{site} · Σ {total:.3f}", 1, "Besetzungen der Alternativen und Zuordnung prüfen"


def geometry(s, bonds, angles):
    elements = dict(zip(s.labels, s.elements))
    parts = dict(zip(s.labels, s.part))
    light = {"B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Br", "I"}
    for a, b, distance in bonds:
        if {elements[a], elements[b]} <= light:
            ratio = distance / (core.COV[elements[a]] + core.COV[elements[b]])
            if ratio < 0.75 or ratio > 1.2:
                yield "Bindung", f"{a}–{b} · {distance:.3f} Å", 1, f"{ratio:.0%} der Summe der Kovalenzradien"
    for a, b, c, angle in angles:
        if parts[a] and parts[c] and parts[a] != parts[c]:
            continue
        if angle < 75 and {elements[a], elements[b], elements[c]} <= light:
            yield "Winkel", f"{a}–{b}–{c} · {angle:.1f}°", 1, "Unter 75°. Kleine Ringe und Atomzuordnung prüfen"


def report(d, lps, s, bonds, angles):
    rows = core.quality(d, s, lps)
    rows.extend(symmetry(d, lps))
    rows.extend(disorder(lps))
    if s is not None:
        rows.extend(geometry(s, bonds, angles))
        for label, tensor in core.adps(lps).items():
            values = np.linalg.eigvalsh(core.u_cart(tensor, s.cell_m))
            if values[0] <= 0:
                rows.append(("Ellipsoid", label, 2, "Nicht positiv definit"))
            elif (ratio := values[-1] / values[0]) > 4:
                rows.append(("Ellipsoid", label, 2 if ratio > 8 else 1, f"Umax/Umin = {ratio:.2f} · Fehlordnung prüfen"))
    return sorted(rows, key=lambda row: -row[2])
