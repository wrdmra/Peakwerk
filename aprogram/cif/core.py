"""Einkristallstruktur (CIF) ohne GUI: Kristalldaten lesen (Zelle, Raumgruppe, Messung, Verfeinerung), Absatz
„Crystal data …“ für den Experimentalteil, Summenformel für den Abgleich mit MS/EA."""

from __future__ import annotations

import re
import shlex
from pathlib import Path

import numpy as np

FIELDS = [  # (Anzeige, CIF-Namen in Vorrangfolge)
    ("Summenformel", ["_chemical_formula_sum"]),
    ("M / g mol⁻¹", ["_chemical_formula_weight"]),
    ("Kristallsystem", ["_space_group_crystal_system", "_symmetry_cell_setting"]),
    ("Raumgruppe", ["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m"]),
    ("Nr.", ["_space_group_it_number", "_symmetry_int_tables_number"]),
    ("a / Å", ["_cell_length_a"]), ("b / Å", ["_cell_length_b"]), ("c / Å", ["_cell_length_c"]),
    ("α / °", ["_cell_angle_alpha"]), ("β / °", ["_cell_angle_beta"]), ("γ / °", ["_cell_angle_gamma"]),
    ("V / Å³", ["_cell_volume"]), ("Z", ["_cell_formula_units_z"]),
    ("T / K", ["_diffrn_ambient_temperature", "_cell_measurement_temperature"]),
    ("Strahlung", ["_diffrn_radiation_type"]), ("λ / Å", ["_diffrn_radiation_wavelength"]),
    ("μ / mm⁻¹", ["_exptl_absorpt_coefficient_mu"]), ("Dcalc / g cm⁻³", ["_exptl_crystal_density_diffrn"]),
    ("Reflexe gemessen", ["_diffrn_reflns_number"]), ("unabhängig", ["_reflns_number_total"]),
    ("Rint", ["_diffrn_reflns_av_r_equivalents"]),
    ("R1 (I > 2σ)", ["_refine_ls_r_factor_gt"]), ("wR2 (alle)", ["_refine_ls_wr_factor_ref"]),
    ("GooF", ["_refine_ls_goodness_of_fit_ref"]), ("Flack", ["_refine_ls_abs_structure_flack"]),
    ("CCDC", ["_database_code_depnum_ccdc_archive"]),
]


def parse(text: str) -> dict[str, str]:
    """Schlüssel (klein geschrieben) → Wert als Text (mit Standardabweichung in Klammern) des ersten Datenblocks mit
    Zellparametern. Schleifen (loop_) werden übersprungen."""
    blocks: list[dict[str, str]] = []
    cur: dict[str, str] = {}
    lines = text.splitlines()
    i = 0
    in_loop = False
    while i < len(lines):
        raw = lines[i]
        line = raw.strip()
        i += 1
        if line.lower().startswith("data_"):
            cur = {}
            blocks.append(cur)
            in_loop = False
            continue
        if line.lower() == "loop_":
            in_loop = True
            continue
        if raw.startswith(";"):  # Textblock bis zur nächsten Zeile mit ';' am Anfang
            while i < len(lines) and not lines[i].startswith(";"):
                i += 1
            i += 1
            continue
        if not line or line.startswith("#"):
            continue
        if line.startswith("_"):
            parts = line.split(None, 1)
            if in_loop and len(parts) == 1:
                continue  # Spaltenname einer Schleife
            in_loop = False
            key = parts[0].lower()
            if len(parts) == 2:
                val = parts[1]
            elif i < len(lines) and lines[i].startswith(";"):  # Wert als Textblock
                j = i + 1
                buf = []
                while j < len(lines) and not lines[j].startswith(";"):
                    buf.append(lines[j].strip())
                    j += 1
                val, i = " ".join(buf), j + 1
            elif i < len(lines):
                val, i = lines[i].strip(), i + 1
            else:
                val = ""
            try:
                val = " ".join(shlex.split(val)) if val[:1] in "'\"" else val
            except ValueError:
                val = val.strip("'\"")
            if not blocks:
                blocks.append(cur)
            cur[key] = val
    for b in blocks:
        if "_cell_length_a" in b:
            return b
    return blocks[0] if blocks else {}


def load(path) -> dict[str, str]:
    d = parse(Path(path).read_text(encoding="utf-8", errors="replace"))
    if "_cell_length_a" not in d:
        raise ValueError(f"Keine Zellparameter in {path} – ist das eine CIF-Datei?")
    return d


def get(d: dict[str, str], names: list[str]) -> str:
    for n in names:
        v = d.get(n, "").strip()
        if v and v not in ("?", "."):
            return v
    return ""


def table(d: dict[str, str]) -> list[tuple[str, str]]:
    return [(label, v.replace("\\a", "α").replace("\\b", "β")) for label, names in FIELDS if (v := get(d, names))]


def number(v: str) -> float | None:
    """'10.123(4)' → 10.123."""
    m = re.match(r"\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)", v)
    return float(m.group(1)) if m else None


def formula(d: dict[str, str]) -> str:
    """'C20 H24 N2 O2' → 'C20H24N2O2'."""
    return get(d, ["_chemical_formula_sum"]).replace(" ", "")


def _radiation(v: str) -> str:
    v = v.replace("\\a", "α").replace("\\b", "β").replace(" ", "")
    return v or ""


def paragraph(d: dict[str, str], name: str = "") -> str:
    """Absatz im üblichen Zeitschriftenstil (wie Olex2): Zelle mit Standardabweichungen, nur Winkel ≠ 90°."""
    g = lambda *n: get(d, list(n))  # noqa: E731
    f = formula(d)
    if not f and not g("_cell_length_a"):
        return ""
    mw = g("_chemical_formula_weight")
    inner = ", ".join(x for x in (f if name else "", f"M = {mw} g/mol" if mw else "") if x)
    head = f"Crystal data for {name or f}" + (f" ({inner})" if inner else "")
    sys_ = g("_space_group_crystal_system", "_symmetry_cell_setting")
    sg = g("_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m").replace(" ", "")
    nr = g("_space_group_it_number", "_symmetry_int_tables_number")
    cell = [x for x in (sys_, f"space group {sg}" + (f" (no. {nr})" if nr else "") if sg else "") if x]
    for lab, key in (("a", "_cell_length_a"), ("b", "_cell_length_b"), ("c", "_cell_length_c")):
        if g(key):
            cell.append(f"{lab} = {g(key)} Å")
    for lab, key in (("α", "_cell_angle_alpha"), ("β", "_cell_angle_beta"), ("γ", "_cell_angle_gamma")):
        v = g(key)
        if v and number(v) is not None and abs(number(v) - 90) > 1e-6:
            cell.append(f"{lab} = {v}°")
    if g("_cell_volume"):
        cell.append(f"V = {g('_cell_volume')} Å3")
    if g("_cell_formula_units_z"):
        cell.append(f"Z = {g('_cell_formula_units_z')}")
    t = g("_diffrn_ambient_temperature", "_cell_measurement_temperature")
    if t:
        cell.append(f"T = {t} K")
    mu = g("_exptl_absorpt_coefficient_mu")
    if mu:
        rad = _radiation(g("_diffrn_radiation_type"))
        cell.append(f"μ({rad}) = {mu} mm−1" if rad else f"μ = {mu} mm−1")
    if g("_exptl_crystal_density_diffrn"):
        cell.append(f"Dcalc = {g('_exptl_crystal_density_diffrn')} g/cm3")
    if g("_diffrn_reflns_number"):
        cell.append(f"{g('_diffrn_reflns_number')} reflections measured")
    if g("_reflns_number_total"):
        cell.append(f"{g('_reflns_number_total')} unique" + (f" (Rint = {g('_diffrn_reflns_av_r_equivalents')})"
                                                              if g("_diffrn_reflns_av_r_equivalents") else ""))
    s = head + ": " + ", ".join(cell) + "."
    ref = []
    if g("_refine_ls_r_factor_gt"):
        ref.append(f"R1 = {g('_refine_ls_r_factor_gt')} (I > 2σ(I))")
    if g("_refine_ls_wr_factor_ref"):
        ref.append(f"wR2 = {g('_refine_ls_wr_factor_ref')} (all data)")
    if g("_refine_ls_goodness_of_fit_ref"):
        ref.append(f"GooF = {g('_refine_ls_goodness_of_fit_ref')}")
    if g("_refine_ls_abs_structure_flack"):
        ref.append(f"Flack parameter = {g('_refine_ls_abs_structure_flack')}")
    if ref:
        s += " Final " + ", ".join(ref) + "."
    ccdc = re.sub(r"(?i)^ccdc\s*", "", g("_database_code_depnum_ccdc_archive"))
    if ccdc:
        s += f" CCDC {ccdc}."
    return s


def checks(d: dict[str, str]) -> list[str]:
    """Hinweise auf auffällige Gütewerte (grobe Faustregeln aus checkCIF)."""
    out = []
    r1, wr2, goof = (number(get(d, [k])) if get(d, [k]) else None for k in
                     ("_refine_ls_r_factor_gt", "_refine_ls_wr_factor_ref", "_refine_ls_goodness_of_fit_ref"))
    if r1 is not None and r1 > 0.10:
        out.append(f"R1 = {r1:.3f} über 0,10")
    if wr2 is not None and wr2 > 0.25:
        out.append(f"wR2 = {wr2:.3f} über 0,25")
    if goof is not None and not 0.8 <= goof <= 1.5:
        out.append(f"GooF = {goof:.2f} außerhalb 0,8–1,5")
    fl = get(d, ["_refine_ls_abs_structure_flack"])
    if fl and number(fl) is not None and abs(number(fl)) > 0.3:
        out.append(f"Flack = {fl}: absolute Konfiguration unsicher oder invertiert")
    if not get(d, ["_database_code_depnum_ccdc_archive"]):
        out.append("keine CCDC-Nummer eingetragen")
    return out


# ------------------------------------------------------------------ berechnetes Pulverdiagramm

ELEMENTS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr "
            "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta "
            "W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U").split()


def _tokens(line: str) -> list[str]:
    try:
        return shlex.split(line)
    except ValueError:  # Apostroph in einem Namen wie C1'
        return line.split()


def loops(text: str) -> list[dict[str, list[str]]]:
    """Alle Schleifen des Datenblocks mit Zellparametern: Spaltenname (klein) → Werte."""
    blocks = re.split(r"(?im)^\s*data_", text)
    lines = next((b for b in blocks if "_cell_length_a" in b.lower()), blocks[-1]).splitlines()
    out: list[dict[str, list[str]]] = []
    i = 0
    while i < len(lines):
        if lines[i].strip().lower() != "loop_":
            i += 1
            continue
        i += 1
        cols = []
        while i < len(lines) and lines[i].strip().startswith("_"):
            cols.append(lines[i].strip().split()[0].lower())
            i += 1
        vals: list[str] = []
        while i < len(lines):
            s = lines[i].strip()
            if not s or s.startswith("_") or s.lower() == "loop_":
                break
            if not s.startswith("#"):
                vals += _tokens(s)
            i += 1
        rows = len(vals) // max(len(cols), 1)
        out.append({c: vals[k::len(cols)][:rows] for k, c in enumerate(cols)})
    return out


def _loop(lps: list[dict[str, list[str]]], key: str) -> dict[str, list[str]]:
    return next((lp for lp in lps if key in lp), {})


def symops(lps: list[dict[str, list[str]]]) -> list[tuple[np.ndarray, np.ndarray]]:
    """Symmetrieoperationen 'x, -y+1/2, z-1/2' als (Matrix, Verschiebung); ohne Schleife nur die Identität."""
    lp = _loop(lps, "_space_group_symop_operation_xyz") or _loop(lps, "_symmetry_equiv_pos_as_xyz")
    ops = lp.get("_space_group_symop_operation_xyz") or lp.get("_symmetry_equiv_pos_as_xyz") or ["x,y,z"]
    out = []
    for op in ops:
        m, t = np.zeros((3, 3)), np.zeros(3)
        for r, part in enumerate(op.lower().replace(" ", "").split(",")[:3]):
            for sign, num, den, var in re.findall(r"([+-]?)(?:(\d*\.?\d+)(?:/(\d+))?)?\*?([xyz]?)", part):
                if not (num or var):
                    continue
                v = (-1 if sign == "-" else 1) * ((float(num) / (float(den) if den else 1)) if num else 1)
                if var:
                    m[r, "xyz".index(var)] += v
                else:
                    t[r] += v
        out.append((m, t))
    return out


def atoms(lps: list[dict[str, list[str]]]) -> list[tuple[int, np.ndarray, float, float]]:
    """(Ordnungszahl, Lage, Besetzung, Uiso) je Atom der asymmetrischen Einheit."""
    lp = _loop(lps, "_atom_site_label")
    out = []
    for k, label in enumerate(lp.get("_atom_site_label", [])):
        sym = lp.get("_atom_site_type_symbol", [label] * (k + 1))[k]
        el = re.match(r"[A-Za-z]{1,2}", sym)
        el = el.group(0).capitalize() if el else ""
        if el not in ELEMENTS:
            el = el[:1]
        if el not in ELEMENTS:
            continue
        try:
            xyz = np.array([number(lp[f"_atom_site_fract_{c}"][k]) for c in "xyz"], float)
        except (KeyError, TypeError):
            continue
        occ = number(lp.get("_atom_site_occupancy", ["1"] * (k + 1))[k]) or 1.0
        u = number(lp.get("_atom_site_u_iso_or_equiv", ["0.02"] * (k + 1))[k]) or 0.02
        out.append((ELEMENTS.index(el) + 1, xyz, occ, u))
    return out


def cell(d: dict[str, str]) -> tuple[float, ...]:
    return tuple(number(get(d, [k])) or 0.0 for k in ("_cell_length_a", "_cell_length_b", "_cell_length_c",
                                                       "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"))


def powder(d: dict[str, str], lps: list[dict[str, list[str]]], wavelength: float, tt_max: float = 60.0,
           min_rel: float = 0.5) -> list[tuple[float, float, float, tuple[int, int, int]]]:
    """Berechnete Reflexe (2θ, d, I in % des stärksten, ein hkl) bis ``tt_max``: Strukturfaktor über alle
    symmetrieäquivalenten Lagen (Auslöschungen ergeben sich daraus), Lorentz-Polarisation, Flächenhäufigkeit durch
    Zusammenfassen gleicher d-Werte. shortcut: Atomformfaktor als Z·exp(−13·Z^−0,3·s²) statt Cromer-Mann-Tabelle
    und isotrope Auslenkung (ohne Angabe U = 0,02 Å²) – Lagen exakt, Intensitäten nur näherungsweise (±20 %); für Rietveld echte Faktoren nachrüsten."""
    a, b, c, al, be, ga = cell(d)
    if not (a and b and c):
        return []
    ca, cb, cg = (np.cos(np.radians(x or 90)) for x in (al, be, ga))
    g = np.array([[a * a, a * b * cg, a * c * cb], [a * b * cg, b * b, b * c * ca], [a * c * cb, b * c * ca, c * c]])
    gs = np.linalg.inv(g)
    ops = symops(lps)
    pos, zs, occ, us = [], [], [], []
    for z, xyz, o, u in atoms(lps):
        seen: list[np.ndarray] = []
        for m, t in ops:  # alle äquivalenten Lagen, doppelte (spezielle Lagen) nur einmal
            p = (m @ xyz + t) % 1.0
            if not any(np.all(np.abs((p - q + 0.5) % 1.0 - 0.5) < 1e-3) for q in seen):
                seen.append(p)
        pos += seen
        zs += [z] * len(seen)
        occ += [o] * len(seen)
        us += [u] * len(seen)
    if not pos:
        return []
    pos, zs, occ, us = np.array(pos), np.array(zs, float), np.array(occ), np.array(us)
    dmin = wavelength / (2 * np.sin(np.radians(tt_max / 2)))
    hmax = [int(np.ceil(x / dmin)) for x in (a, b, c)]
    hkl = np.array(np.meshgrid(*[np.arange(-n, n + 1) for n in hmax], indexing="ij")).reshape(3, -1).T
    hkl = hkl[np.any(hkl != 0, axis=1)]
    inv_d2 = np.einsum("ij,jk,ik->i", hkl, gs, hkl)
    hkl, inv_d2 = hkl[inv_d2 <= 1 / dmin ** 2], inv_d2[inv_d2 <= 1 / dmin ** 2]
    s2 = inv_d2 / 4  # (sin θ / λ)²
    f = zs[None, :] * np.exp(-13 * zs[None, :] ** -0.3 * s2[:, None]) * occ[None, :] * np.exp(-8 * np.pi ** 2 * us[None, :] * s2[:, None])
    phase = np.exp(2j * np.pi * (hkl @ pos.T))
    inten = np.abs(np.sum(f * phase, axis=1)) ** 2
    dd = 1 / np.sqrt(inv_d2)
    th = np.arcsin(np.clip(wavelength / (2 * dd), 0, 1))
    inten = inten * (1 + np.cos(2 * th) ** 2) / (np.sin(th) ** 2 * np.cos(th))
    order = np.argsort(-dd)
    groups: list[list[int]] = []
    for k in order:
        if groups and abs(dd[groups[-1][0]] - dd[k]) < 1e-4:
            groups[-1].append(k)
        else:
            groups.append([k])
    refl = []
    for grp in groups:
        tot = float(inten[grp].sum())
        best = max(grp, key=lambda k: tuple(hkl[k]))  # positives hkl als Bezeichnung
        refl.append((float(np.degrees(2 * th[grp[0]])), float(dd[grp[0]]), tot, tuple(int(x) for x in hkl[best])))
    top = max((r[2] for r in refl), default=0.0) or 1.0
    return [(t, dv, 100 * i / top, h) for t, dv, i, h in refl if 100 * i / top >= max(min_rel, 1e-6)]  # ausgelöscht ≈ 0
