"""Einkristallstruktur (CIF) ohne GUI: Kristalldaten lesen (Zelle, Raumgruppe, Messung, Verfeinerung), Absatz
„Crystal data …“ für den Experimentalteil, Summenformel für den Abgleich mit MS/EA."""

from __future__ import annotations

import os
import re
import shlex
from dataclasses import dataclass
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
    rows = [(label, v.replace("\\a", "α").replace("\\b", "β")) for label, names in FIELDS if (v := get(d, names))]
    if (rho := density(d)) is not None:
        rows.append(("ρ berechnet / g cm⁻³", f"{rho:.3f}"))
    return rows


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


def density(d: dict[str, str]) -> float | None:
    """Röntgendichte ρ = Z·M / (N_A·V) in g/cm³ (V in Å³, also N_A·10⁻²⁴ = 0,602214076); M aus der CIF oder aus
    der Summenformel."""
    from ..ms import core as ms

    z, v = (number(get(d, [k])) for k in ("_cell_formula_units_z", "_cell_volume"))
    mw = number(get(d, ["_chemical_formula_weight"])) if get(d, ["_chemical_formula_weight"]) else None
    if mw is None and formula(d):
        try:
            mw = ms.average_mass(ms.parse_formula(formula(d)))
        except (ValueError, KeyError):
            return None
    return z * mw / (v * 0.602214076) if z and v and mw else None


def checks(d: dict[str, str]) -> list[str]:
    """Hinweise, die nicht in der Ampel (quality) stehen: Dichte passt nicht zu Z·M/V, keine CCDC-Nummer."""
    out = []
    rho, given = density(d), get(d, ["_exptl_crystal_density_diffrn"])
    if rho and given and number(given) and abs(rho - number(given)) > 0.01:
        out.append(f"Dcalc in der CIF {given} g/cm³, aus Z·M/V berechnet {rho:.3f} g/cm³ (Z oder Formel prüfen)")
    if not get(d, ["_database_code_depnum_ccdc_archive"]):
        out.append("keine CCDC-Nummer eingetragen")
    return out


_STUFE = {"A": 2, "B": 2, "C": 1, None: 0}  # Ampel: A und B rot, C gelb


def _centro(d: dict[str, str], lps: list[dict[str, list[str]]] | None) -> bool:
    """Zentrosymmetrisch: Inversion −x,−y,−z unter den Symmetrieoperationen, sonst über den Raumgruppennamen.
    shortcut: ohne Schleife und ohne lesbaren Namen gilt zentrosymmetrisch (mildere Grenzen), bei Bedarf prüfen."""
    if lps is not None and (_loop(lps, "_space_group_symop_operation_xyz") or _loop(lps, "_symmetry_equiv_pos_as_xyz")):
        return any(np.allclose(m, -np.eye(3)) for m, _t in symops(lps))
    hm = get(d, ["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m", "_space_group_name_h-m_ref"])
    try:
        import gemmi

        return bool(hm and gemmi.find_spacegroup_by_name(hm).is_centrosymmetric())
    except (ImportError, ValueError, AttributeError, RuntimeError):
        return True


def quality(d: dict[str, str], s: Structure | None,
            lps: list[dict[str, list[str]]] | None = None) -> list[tuple[str, str, int, str]]:
    """Kurzprüfung nach Art von checkCIF: (Größe, Wert, 0 grün / 1 gelb / 2 rot, Hinweis). Der Hinweis nennt bei
    Alerts die Stufe (A/B/C wie checkCIF) und die Test-Kennung; „Eigenregel“ = kein Test der IUCr-Liste. Fehlt ein
    Wert in der Datei, fehlt die Zeile. Kennungen und Grenzen: https://journals.iucr.org/services/cif/checking/validlist.html
    (Stand 15.12.2026). shortcut: nur Auswahl der checkCIF-Tests (R1, wR2, Rint, GooF, θmax, Reflexe/Parameter,
    shift/s.u., Δρ, Flack), kein vollständiges checkCIF; für die Veröffentlichung weiter checkCIF der IUCr."""
    out = []

    def val(key: str) -> float | None:
        v = get(d, [key])
        return number(v) if v else None

    def worst(*found: tuple[str | None, str]) -> tuple[str | None, str]:
        """Schlimmste Stufe (A vor B vor C) mit ihrer Kennung."""
        hit = [f for f in found if f[0]]
        return min(hit) if hit else (None, found[0][1])

    def add(name: str, value: str, found: tuple[str | None, str], text: str) -> None:
        alert, kennung = found
        out.append((name, value, _STUFE[alert], (f"{kennung} ({alert}): " if alert else "") + text))

    def over(x: float, kennung: str, a: float, b: float, c: float) -> tuple[str | None, str]:
        return next(((k, kennung) for k, lim in (("A", a), ("B", b), ("C", c)) if x > lim), (None, kennung))

    def under(x: float, kennung: str, a: float, b: float, c: float) -> tuple[str | None, str]:
        return over(-x, kennung, -a, -b, -c)

    if (x := val("_refine_ls_r_factor_gt")) is not None:
        add("R1 (I > 2σ)", f"{x:.4f}", over(x, "RFACG01", 0.20, 0.15, 0.10), "R1 über 0,10 gilt als hoch")
    if (x := val("_refine_ls_wr_factor_ref")) is not None:
        add("wR2 (alle Daten)", f"{x:.4f}", over(x, "RFACR01", 0.45, 0.35, 0.25), "wR2 über 0,25 gilt als hoch")
    if (x := val("_diffrn_reflns_av_r_equivalents")) is not None:
        add("Rint", f"{x:.4f}", worst(over(x, "RINTA01", 0.20, 0.15, 0.10), ("A" if x < 0 else None, "RINTA01")),
            "Übereinstimmung gleichwertiger Reflexe; über 0,10 hoch")
    if (g := val("_refine_ls_goodness_of_fit_ref")) is not None:
        add("GooF", f"{g:.3f}", worst(over(g, "GOODF01", 6.0, 4.0, 2.0), under(g, "GOODF01", 0.4, 0.6, 0.8)),
            "sollte nahe 1 liegen (Gewichtung passt); unter 0,8 oder über 2,0 auffällig")
    if (c := val("_diffrn_measured_fraction_theta_full")) is not None:
        al = "B" if 1 - c > 0.05 else "C" if 1 - c > 0.02 else None
        out.append(("Vollständigkeit", f"{100 * c:.1f} %", _STUFE[al],
                    (f"Eigenregel ({al}): " if al else "") + "gemessene Reflexe bis θ(full)"))
    wl = val("_diffrn_radiation_wavelength")
    if wl is None:
        wl = {"MoKα": 0.71073, "CuKα": 1.54184}.get(_radiation(get(d, ["_diffrn_radiation_type"])))
    sl = None
    if (th := val("_diffrn_reflns_theta_max")) is not None and wl:
        sl = np.sin(np.radians(th)) / wl
        add("sin θmax/λ", f"{sl:.3f} Å⁻¹ (θmax {th:g}°)", under(sl, "THETM01", 0.55, 0.575, 0.59),
            "unter 0,59 Å⁻¹ ist der Datensatz klein (Mo: θmax ≥ 24,8°; Cu: ≥ 63,6°)")
    n, p, tot = val("_refine_ls_number_reflns"), val("_refine_ls_number_parameters"), val("_reflns_number_total")
    if n and p and ((sl is not None and sl < 0.59) or (tot and n / tot < 0.95)):  # REFNR01 nur bei kleinem Datensatz
        zmax = max((ELEMENTS.index(e) + 1 for e in re.findall(r"[A-Z][a-z]?", formula(d)) if e in ELEMENTS), default=0)
        lim = (10, 8, 6) if _centro(d, lps) or zmax > 18 else (8, 6, 4)
        add("Reflexe/Parameter", f"{n / p:.1f}", under(n / p, "REFNR01", lim[2], lim[1], lim[0]),
            f"unter {lim[0]} ist das Verhältnis klein ({'zentrosymmetrisch oder Z > 18' if lim[0] == 10 else 'nicht-zentrosymmetrisch, Z ≤ 18'})")
    if (x := val("_refine_ls_shift/su_max")) is not None:
        add("max. shift/s.u.", f"{x:.3f}", over(abs(x), "SHFSU01", 0.20, 0.10, 0.05), "nicht konvergiert: Verfeinerung fortsetzen")
    hi, lo = val("_refine_diff_density_max"), val("_refine_diff_density_min")
    if hi is not None or lo is not None:
        zmax = max((ELEMENTS.index(e) + 1 for e in re.findall(r"[A-Z][a-z]?", formula(d)) if e in ELEMENTS), default=0)
        if s is not None:
            zmax = max([zmax] + [ELEMENTS.index(e) + 1 for e in s.elements if e in ELEMENTS])
        dt = 0.1 * zmax  # DTEST
        found = [(None, "DIFMX01")]
        if zmax:
            if hi is not None:
                found.append(over(hi, "DIFMX01", 2 * dt, dt, 0.75 * dt))
            if lo is not None:
                found.append(under(lo, "DIFMN02", -2 * dt, -dt, -0.75 * dt))
        if hi is not None and lo is not None and lo >= hi:
            found.append(("A", "DIFMN01"))
        add("Restelektronendichte", f"{hi or 0:+.2f} / {lo or 0:+.2f} e/Å³", worst(*found),
            f"Rest über 0,75·DTEST = {0.75 * dt:.2f} e/Å³ auffällig (DTEST = 0,1·Z, Z = {zmax} des schwersten Atoms)")
    if (f := val("_refine_ls_abs_structure_flack")) is not None:  # nur nicht-zentrosymmetrisch vorhanden
        raw = get(d, ["_refine_ls_abs_structure_flack"])
        found = ("C", "STRVA01") if f > 0.7 else ("C", "Eigenregel") if su(raw) >= 0.3 else (None, "STRVA01")
        add("Flack-Parameter", raw, found,
            "über 0,7: Chiralität invertiert?" if found[1] == "STRVA01" else
            "s.u. ab 0,3: absolute Struktur nicht sicher bestimmbar" if found[0] else
            "nahe 0: absolute Konfiguration richtig; nahe 1: invertiert")
    if s is not None:
        asym = np.flatnonzero(s.asym & s.aniso)
        ev = np.linalg.eigvalsh(s.u[asym]) if len(asym) else np.zeros((0, 3))
        npd = [s.labels[i] for i, e in zip(asym, ev) if e[0] <= 0]
        out.append(("Ellipsoide (Modell)", f"{len(npd)} NPD" if npd else ("positiv definit" if len(asym) else "keine ADP"), 2 if npd else 0,
                    "Eigenregel (B): " + ", ".join(npd[:8]) + (" …" if len(npd) > 8 else "") if npd else ("Positive Hauptwerte" if len(asym) else "Keine anisotropen Atome im Modell")))
        ok = [(lab, e[2] / e[0]) for lab, e in zip((s.labels[i] for i in asym), ev) if e[0] > 0]
        long = sorted((r, lab) for lab, r in ok if r > 4)[::-1]
        if ok:
            r = max(r for _, r in ok)
            al = "B" if r > 8 else "C" if r > 4 else None
            out.append(("Ellipsoidform (Umax/Umin)", f"max. {r:.1f}", _STUFE[al],
                        (f"Eigenregel ({al}): " if al else "") + (("lang gestreckt: " + ", ".join(lab for _, lab in long[:6])) if long else
                        "größter/kleinster Hauptwert von U; ab 4 auf Fehlordnung prüfen")))
        if re.search(r"H(?![a-z])", formula(d)) and "H" not in s.elements:  # H, nicht Hf/Hg/Ho/He
            out.append(("H-Atome", "fehlen im Modell", 1, "Eigenregel (C): die Summenformel enthält H, die Struktur keine H-Atome"))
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


def _raw_loops(text: str) -> list[dict[str, list[str]]]:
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


_QUOTED = re.compile(r"""(?m)(?<!\S)(['"])(.*?)\1(?=\s|$)|['"]""")
_HIDE, _SHOW = str.maketrans("'\"", "\x01\x02"), str.maketrans("\x01\x02", "'\"")


def _quote_safe(text: str) -> str:
    """CIF-Regeln für :func:`_raw_loops` (auch den Rust-Port): Anführungszeichen begrenzen nur am Anfang eines
    Werts (C1' ist ein Name, kein offener Text), Leerzeilen und Kommentarzeilen beenden keine Schleife."""
    text = re.sub(r"(?m)^[ \t]*(?:#[^\n]*)?\r?\n", "", text)
    return _QUOTED.sub(lambda m: m[1] + m[2].translate(_HIDE) + m[1] if m[1] else m[0].translate(_HIDE), text)


def loops(text: str, d: dict[str, str] | None = None) -> list[dict[str, list[str]]]:
    """CIF-Schleifen mit gemeinsamer Symmetrie für Struktur, Kontakte und beide PXRD-Kerne."""
    lps = [{k: [v.translate(_SHOW) for v in col] for k, col in lp.items()} for lp in _raw_loops(_quote_safe(text))]
    for lp in lps:  # Restdichte-Peaks aus Exporten vor 2.1.0 (damals „aprogram“)
        for k in [k for k in lp if k.startswith("_aprogram_peak_")]:
            lp["_peakwerk_peak_" + k[len("_aprogram_peak_"):]] = lp.pop(k)
    key = "_space_group_symop_operation_xyz"
    for tag in (key, "_symmetry_equiv_pos_as_xyz"):
        lp = _loop(lps, tag)
        if tag in lp:
            if any(op.strip() not in ("", ".", "?") for op in lp[tag]):
                if any(op.strip() in ("", ".", "?") for op in lp[tag]):
                    raise ValueError("Unvollständige Symmetrieoperationen in der CIF.")
                return lps
            del lp[tag]
    if d is None:
        d = parse(text)
    hall = get(d, ["_space_group_name_hall", "_symmetry_space_group_name_hall"])
    hm = get(d, ["_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m", "_space_group_name_h-m_ref"])
    it = get(d, ["_space_group_it_number", "_symmetry_int_tables_number"])
    if not (hall or hm or it):
        d["symmetry_note"] = "Keine Symmetrieangaben, nur Identität angenommen"
        return lps

    import gemmi

    if hall:
        group = next((g for g in gemmi.spacegroup_table() if g.hall.split() == hall.split()), None)
    elif hm:
        alpha, _, gamma = cell(d)[3:]
        group = gemmi.find_spacegroup_by_name(hm, alpha, gamma)
    elif it.isdecimal() and 1 <= int(it) <= 230:
        group = gemmi.get_spacegroup_reference_setting(int(it))
    else:
        group = None
    if group is None:
        raise ValueError(f"Raumgruppe {hall or hm or it} unbekannt. CIF mit Symmetrieoperationen verwenden.")
    if it and (not it.isdecimal() or int(it) != group.number):
        raise ValueError(f"Raumgruppe {group.xhm()} und IT-Nummer {it} widersprechen sich.")
    ops = [op.triplet() for op in group.operations()]
    lps.append({key: ops})
    d["symmetry_note"] = f"{len(ops)} Operationen aus {group.xhm()} abgeleitet, Aufstellung prüfen"
    return lps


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
    return [(ELEMENTS.index(el) + 1, xyz, occ, u) for _lab, el, xyz, occ, u, _p in _sites(lps)]


def _sites(lps: list[dict[str, list[str]]]) -> list[tuple[str, str, np.ndarray, float, float, int]]:
    """(Label, Element, Lage, Besetzung, Uiso, Fehlordnungslage PART) je Atom der asymmetrischen Einheit."""
    lp = _loop(lps, "_atom_site_label")
    out = []
    for k, label in enumerate(lp.get("_atom_site_label", [])):
        sym = lp.get("_atom_site_type_symbol", [label] * (k + 1))[k]
        if sym in ("?", "."):
            sym = label
        el = re.match(r"[A-Za-z]{1,2}", sym)
        el = el.group(0).capitalize() if el else ""
        if el not in ELEMENTS:
            el = el[:1]
        if el == "D":  # Deuterium wie H
            el = "H"
        if el not in ELEMENTS:
            continue
        try:
            xyz = np.array([number(lp[f"_atom_site_fract_{c}"][k]) for c in "xyz"], float)
        except (KeyError, TypeError):
            continue
        if not np.isfinite(xyz).all():  # Koordinate „?“ oder „.“: Atom ohne Lage (z. B. nicht verfeinertes H)
            continue
        occ = number(lp.get("_atom_site_occupancy", ["1"] * (k + 1))[k])
        u = number(lp.get("_atom_site_u_iso_or_equiv", ["0.02"] * (k + 1))[k])
        part = number(lp.get("_atom_site_disorder_group", ["."] * (k + 1))[k])
        out.append((label, el, xyz, 1.0 if occ is None else occ, 0.02 if u is None else u,
                    abs(int(part)) if part is not None else 0))
    return out


ANISO = ("11", "22", "33", "12", "13", "23")  # Reihenfolge der CIF-Spalten _atom_site_aniso_U_ij


def adps(lps: list[dict[str, list[str]]]) -> dict[str, np.ndarray]:
    """Label → anisotrope Auslenkung U (3×3, Å², auf die Kristallachsen bezogen wie in der CIF)."""
    lp = _loop(lps, "_atom_site_aniso_label")
    out = {}
    for k, lab in enumerate(lp.get("_atom_site_aniso_label", [])):
        try:
            u11, u22, u33, u12, u13, u23 = (number(lp[f"_atom_site_aniso_u_{ij}"][k]) for ij in ANISO)
        except (KeyError, IndexError):
            break
        if None not in (u11, u22, u33, u12, u13, u23):
            out[lab] = np.array([[u11, u12, u13], [u12, u22, u23], [u13, u23, u33]])
    return out


def cell(d: dict[str, str]) -> tuple[float, ...]:
    return tuple(number(get(d, [k])) or 0.0 for k in ("_cell_length_a", "_cell_length_b", "_cell_length_c",
                                                       "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"))


def _f0(zs: np.ndarray, s2: np.ndarray) -> np.ndarray:
    """Atomformfaktor f0 (Zeilen: s² = (sin θ/λ)², Spalten: Atome) nach Cromer-Mann: Σ aᵢ·exp(−bᵢ·s²) + c."""
    import gemmi  # erst hier: teurer Import, nur fürs Pulverdiagramm nötig

    out = np.empty((len(s2), len(zs)))
    for z in np.unique(zs):
        it = gemmi.Element(int(z)).it92
        col = zs == z
        if sum(it.a) + it.c > 0:
            out[:, col] = (sum(a * np.exp(-b * s2) for a, b in zip(it.a, it.b)) + it.c)[:, None]
        else:  # shortcut: ohne Koeffizienten alte Näherung Z·exp(−13·Z^−0,3·s²), bei Bedarf Tabelle ergänzen
            out[:, col] = (z * np.exp(-13 * z ** -0.3 * s2))[:, None]
    return out


def powder(d: dict[str, str], lps: list[dict[str, list[str]]], wavelength: float, tt_max: float = 60.0,
           min_rel: float = 0.5) -> list[tuple[float, float, float, tuple[int, int, int]]]:
    """Berechnete Reflexe (2θ, d, I in % des stärksten, ein hkl) bis ``tt_max``: Strukturfaktor über alle
    symmetrieäquivalenten Lagen (Auslöschungen ergeben sich daraus), Lorentz-Polarisation, Flächenhäufigkeit durch
    Zusammenfassen gleicher d-Werte. Atomformfaktor: Cromer-Mann (International Tables Vol. C, Tab. 6.1.1.4, über
    gemmi ``it92``). Anomale Dispersion f′/f″ für ``wavelength`` nach Cromer-Liberman (gemmi). shortcut: nur isotrope
    Auslenkung (ohne Angabe U = 0,02 Å²), keine Absorption und Textur, f′/f″ nur bis Z = 92 und dicht an Absorptionskanten
    ungenau – Lagen exakt, Intensitäten gut genähert; für Rietveld nachrüsten."""
    a, b, c, al, be, ga = cell(d)
    if not (a and b and c):
        return []
    ca, cb, cg = (np.cos(np.radians(x or 90)) for x in (al, be, ga))
    g = np.array([[a * a, a * b * cg, a * c * cb], [a * b * cg, b * b, b * c * ca], [a * c * cb, b * c * ca, c * c]])
    gs = np.linalg.inv(g)
    ops = symops(lps)
    pos, zs, occ, us = [], [], [], []
    for z, xyz, o, u in atoms(lps):
        if o == 0:
            continue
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
    import gemmi  # erst hier, wie in _f0

    ev = 12398.42 / wavelength  # hc in eV·Å
    anom = {z: complex(*gemmi.cromer_liberman(int(z), ev)) for z in np.unique(zs)}
    # f″ macht F komplex; (hkl) und (-h-k-l) sind beide in der Liste, die Summe je d mittelt die Friedel-Paare
    f = (_f0(zs, s2) + np.array([anom[z] for z in zs])) * occ[None, :] * np.exp(-8 * np.pi ** 2 * us[None, :] * s2[:, None])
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


# ------------------------------------------------------------------ SHELX .res/.ins

# Befehle, die kein Atom sind (SHELXL-Handbuch); alles andere mit SFAC-Nummer und drei Koordinaten ist ein Atom
SHELX_CMDS = set("""TITL CELL ZERR LATT SYMM SFAC DISP UNIT LAUE REM MORE TIME END HKLF OMIT SHEL BASF TWIN EXTI SWAT
HOPE MERG SPEC RESI MOVE ANIS AFIX HFIX FRAG FEND EXYZ EADP EQIV CONN PART BIND FREE DFIX DANG BUMP SAME SADI CHIV
FLAT DELU SIMU DEFS ISOR NCSY SUMP L.S. CGLS BLOC DAMP STIR WGHT FVAR BOND CONF MPLA RTAB HTAB LIST ACTA SIZE TEMP
WPDB FMAP GRID PLAN MOLE NEUT ABIN ANSC ANSR NOTR XNPD RIGU WIGL STEP PRIG BEDT LONE""".split())
LATT_CENTRING = {1: [], 2: [(0.5, 0.5, 0.5)], 3: [(2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)],
                 4: [(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)], 5: [(0, 0.5, 0.5)], 6: [(0.5, 0, 0.5)],
                 7: [(0.5, 0.5, 0)]}


def _fv(v: float, fvars: list[float]) -> float:
    """SHELX-Kodierung 10·m + p: m = 1 fest, m ≥ 2 an die freie Variable m gekoppelt (negativ: p·(1 − fv))."""
    a = abs(v)
    m = int(round(a / 10)) if a >= 5 else 0
    p = a - 10 * m
    if m == 0:
        return v
    if m == 1:
        return p if v > 0 else -p
    fv = fvars[m - 1] if m - 1 < len(fvars) else 1.0
    return p * fv if v > 0 else p * (1 - fv)


def _xyz_op(m: np.ndarray, t: np.ndarray) -> str:
    parts = []
    for r in range(3):
        s = "".join(("+" if m[r, c] > 0 else "-") + "xyz"[c] for c in range(3) if m[r, c])
        if t[r]:
            s += f"{t[r]:+.4g}"
        parts.append(s.lstrip("+") or "0")
    return ",".join(parts)


def shelx(text: str) -> tuple[dict[str, str], list[dict[str, list[str]]]]:
    """SHELX-Datei (.res/.ins) in dieselbe Form wie eine CIF: Kenngrößen (CIF-Namen) und Schleifen mit
    Symmetrieoperationen und Atomlagen. Liest CELL, ZERR, LATT, SYMM, SFAC, UNIT, FVAR, Atome und die R-Werte aus den
    REM-Zeilen einer .res. Die Kodierung 10·m + p (:func:`_fv`) gilt für Lagen, Besetzung und U-Werte. Atome in
    ``RESI n`` heißen wie im CIF von SHELXL ``Name_n``, damit gleiche Namen verschiedener Reste eindeutig bleiben.
    Reitende H (U = −k) erhalten k·Ueq des letzten Nicht-H-Atoms (SHELXL-Konvention). Die Besetzung wird wie in der
    CIF chemisch angegeben: SHELX schreibt für Atome auf speziellen Lagen die Besetzung einschließlich des Bruchteils
    der Lage (z. B. 10,33333 auf einer dreizähligen Achse), hier mal Ordnung der Lagesymmetrie.
    shortcut: Ueq anisotroper Atome als Mittel von U11, U22, U33 – genügt für Bild, Geometrie und Pulverdiagramm;
    für Verfeinerung SHELXL verwenden."""
    raw = text.splitlines()
    lines: list[str] = []
    for ln in raw:  # Fortsetzungszeilen: '=' am Zeilenende
        if lines and lines[-1].endswith("="):
            lines[-1] = lines[-1][:-1] + " " + ln.strip()
        else:
            lines.append(ln.rstrip())
    d: dict[str, str] = {}
    sfac: list[str] = []
    unit: list[float] = []
    fvars: list[float] = [1.0]
    latt = 1
    ops = [(np.eye(3), np.zeros(3))]
    at: dict[str, list[str]] = {k: [] for k in ("_atom_site_label", "_atom_site_type_symbol", "_atom_site_fract_x",
                                                 "_atom_site_fract_y", "_atom_site_fract_z", "_atom_site_occupancy",
                                                 "_atom_site_u_iso_or_equiv", "_atom_site_disorder_group")}
    an: dict[str, list[str]] = {"_atom_site_aniso_label": [], **{f"_atom_site_aniso_u_{ij}": [] for ij in ANISO}}
    part = 0
    resi = ""  # Nummer (ggf. mit Kette, „A:12“) des laufenden Rests; "" = Rest 0
    parent_u = 0.02  # Ueq des letzten Nicht-H-Atoms für reitende H
    after = False  # nach HKLF folgen in einer .res nur noch R-Werte (REM) und Q-Peaks
    for ln in lines:
        tok = ln.split()
        if not tok or ln.startswith(" "):
            continue
        cmd = tok[0].upper()
        if cmd == "END":
            break
        if cmd == "HKLF":
            after = True
        elif after and cmd != "REM":
            continue
        elif cmd == "TITL" and (m := re.search(r"\bin\s+(\S+)", ln, re.I)):
            d["_symmetry_space_group_name_h-m"] = m.group(1).replace("(", "").replace(")", "")
        elif cmd == "CELL" and len(tok) >= 8:
            d["_diffrn_radiation_wavelength"] = tok[1]
            for k, v in zip(("a", "b", "c"), tok[2:5]):
                d[f"_cell_length_{k}"] = v
            for k, v in zip(("alpha", "beta", "gamma"), tok[5:8]):
                d[f"_cell_angle_{k}"] = v
        elif cmd == "ZERR" and len(tok) > 1:
            d["_cell_formula_units_z"] = tok[1]
        elif cmd == "LATT" and len(tok) > 1:
            latt = int(float(tok[1]))
        elif cmd == "SYMM":
            ops += symops([{"_symmetry_equiv_pos_as_xyz": [" ".join(tok[1:])]}])
        elif cmd == "SFAC":
            sfac += [x.capitalize() for x in tok[1:] if re.fullmatch(r"[A-Za-z]{1,2}", x)]
        elif cmd == "UNIT":
            unit = [float(x) for x in tok[1:]]
        elif cmd == "FVAR":
            fvars = [float(x) for x in tok[1:]] or [1.0]
        elif cmd == "RESI":
            resi = next((t for t in tok[1:] if re.fullmatch(r"(\w+:)?-?\d+", t)), "")
            resi = "" if resi == "0" else resi
        elif cmd == "PART":
            part = int(float(tok[1])) if len(tok) > 1 and re.fullmatch(r"-?\d+", tok[1]) else 0
        elif cmd == "REM":
            for key, pat in (("_refine_ls_r_factor_gt", r"R1\s*=\s*([\d.]+)"),
                             ("_refine_ls_wr_factor_ref", r"wR2\s*=\s*([\d.]+)"),
                             ("_refine_ls_goodness_of_fit_ref", r"GooF\s*=\s*S\s*=\s*([\d.]+)")):
                if key not in d and (m := re.search(pat, ln)):
                    d[key] = m.group(1)
        elif cmd not in SHELX_CMDS and len(tok) >= 5 and re.fullmatch(r"[A-Za-z][\w'^]*", tok[0]) \
                and not re.fullmatch(r"Q\d+", tok[0], re.I):  # Restelektronendichte-Peaks nicht als Atome
            try:
                n = int(tok[1])
                x, y, z = (_fv(float(v), fvars) for v in tok[2:5])
                sof = _fv(float(tok[5]), fvars) if len(tok) > 5 else 1.0
                us = [_fv(float(v), fvars) for v in tok[6:12]]
            except ValueError:
                continue
            if not 1 <= n <= len(sfac):
                continue
            u = (sum(us[:3]) / 3 if len(us) >= 6 else us[0]) if us else 0.02
            if u < 0:
                u = -u * parent_u
            elif sfac[n - 1] not in ("H", "D"):
                parent_u = u
            name = f"{tok[0]}_{resi}" if resi else tok[0]
            for k, v in zip(at, (name, sfac[n - 1], x, y, z, sof, u if u > 0 else 0.03, part)):
                at[k].append(str(v))
            if len(us) >= 6:  # SHELX-Reihenfolge U11 U22 U33 U23 U13 U12
                an["_atom_site_aniso_label"].append(name)
                for ij, v in zip(("11", "22", "33", "23", "13", "12"), us):
                    an[f"_atom_site_aniso_u_{ij}"].append(str(v))
    # LATT: positiv = zentrosymmetrisch (Inversion ergänzen), Betrag = Zentrierung
    if latt > 0:
        ops += [(-m, -t) for m, t in ops]
    ops += [(m, t + np.array(c)) for c in LATT_CENTRING.get(abs(latt), []) for m, t in list(ops)]
    for i, occ in enumerate(at["_atom_site_occupancy"]):
        p = np.array([float(at[f"_atom_site_fract_{k}"][i]) for k in "xyz"])
        order = sum(bool(np.all(np.abs((m @ p + t - p + 0.5) % 1 - 0.5) < 2e-3)) for m, t in ops)
        if order > 1:
            at["_atom_site_occupancy"][i] = str(round(min(float(occ) * order, 1.0), 4))
    z = number(d.get("_cell_formula_units_z", "")) or 0
    if sfac and len(unit) == len(sfac) and z:
        d["_chemical_formula_sum"] = " ".join(f"{e}{n / z:g}" if n / z != 1 else e for e, n in zip(sfac, unit) if n)
    a, b, c, al, be, ga = cell(d)
    if a and b and c:
        ca, cb, cg = (np.cos(np.radians(x)) for x in (al, be, ga))
        d["_cell_volume"] = f"{a * b * c * np.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg):.1f}"
    sym = {"_space_group_symop_operation_xyz": [_xyz_op(m, t) for m, t in ops]}
    return d, [sym, at, an]


def _one_fvar(text: str) -> str:
    """SHELXL schreibt viele freie Variablen auf mehrere FVAR-Zeilen; :func:`shelx` erwartet sie in einer."""
    text = re.sub(r"=[ \t]*\r?\n", " ", text)
    pattern = r"(?im)^FVAR\b([^!\r\n]*).*\r?\n?"
    values = " ".join(v.strip() for v in re.findall(pattern, text))
    seen = iter([f"FVAR {values}\n"])
    return re.sub(pattern, lambda _: next(seen, ""), text)


def read(path) -> tuple[dict[str, str], list[dict[str, list[str]]]]:
    """Kenngrößen und Schleifen aus einer CIF oder SHELX-Datei (.res/.ins)."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    if Path(path).suffix.lower() in (".res", ".ins"):
        d, lps = shelx(_one_fvar(text))
        d["source_format"] = "shelx"
        # Ergänzungen aus dem SHELXL-Abschluss für beide Parser.
        for line in text.splitlines():
            if (match := re.match(r"^\s*WGHT\s+([-+\d.\s]+?)\s*$", line, re.I)) and "_refine_ls_weighting_details" not in d:
                d["_refine_ls_weighting_details"] = "WGHT " + " ".join(match.group(1).split())
            if not re.match(r"^\s*REM\s+", line, re.I):
                continue
            if match := re.search(r"R1\s*=\s*[\d.]+\s+for\s+\d+\s+(Fo\s*>\s*[\d.]+\s*sig\(Fo\))", line, re.I):
                d["_reflns_threshold_expression"] = " ".join(match.group(1).split())
            if match := re.search(r"R1\s*=.*?\band\s+([\d.]+)\s+for all\s+(\d+)\s+data", line, re.I):
                d["_refine_ls_r_factor_all"], d["_refine_ls_number_reflns"] = match.groups()
            if match := re.search(r"(\d+)\s+parameters refined using\s+(\d+)\s+restraints", line, re.I):
                d["_refine_ls_number_parameters"], d["_refine_ls_number_restraints"] = match.groups()
            if match := re.search(r"Highest difference peak\s+([+-]?[\d.]+),?\s+deepest hole\s+([+-]?[\d.]+)", line, re.I):
                d["_refine_diff_density_max"], d["_refine_diff_density_min"] = match.groups()
        # Beide Parser lassen Q-Peaks aus dem Atommodell heraus.
        peaks = []
        for line in text.splitlines():
            fields = line.partition("!")[0].split()
            if len(fields) != 8 or not re.fullmatch(r"Q\d+", fields[0], re.I):
                continue
            try:
                values = np.asarray(fields[1:], dtype=float)
            except ValueError:
                continue
            if np.isfinite(values).all():
                peaks.append((fields[0], *values[1:4], values[-1]))
        if peaks:
            peaks.sort(key=lambda row: -row[-1])
            lps.append({"_peakwerk_peak_" + key: list(map(str, column))
                        for key, column in zip(("label", "x", "y", "z", "height"), zip(*peaks))})
        if not any(cell(d)[:3]):
            raise ValueError(f"{Path(path).name}: keine CELL-Zeile – keine SHELX-Datei?")
        return d, lps
    d = parse(text)
    if not d:
        raise ValueError(f"{Path(path).name}: kein Datenblock mit Zellparametern gefunden")
    return d, loops(text, d)


# ------------------------------------------------------------------ Geometrie und Bild

# Kovalenzradien in Å (Cordero et al., Dalton Trans. 2008); fehlende Elemente 1,5 Å
COV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11, "P": 1.07, "S": 1.05,
       "Cl": 1.02, "Br": 1.20, "I": 1.39, "Li": 1.28, "Na": 1.66, "K": 2.03, "Mg": 1.41, "Ca": 1.76, "Al": 1.21,
       "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32, "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22,
       "Ga": 1.22, "Ge": 1.20, "As": 1.19, "Se": 1.20, "Zr": 1.75, "Mo": 1.54, "Ru": 1.46, "Rh": 1.42, "Pd": 1.39,
       "Ag": 1.45, "Cd": 1.44, "Sn": 1.39, "Sb": 1.39, "Te": 1.38, "W": 1.62, "Re": 1.51, "Os": 1.44, "Ir": 1.41,
       "Pt": 1.36, "Au": 1.36, "Hg": 1.32, "Pb": 1.46, "Bi": 1.48, "Ln": 1.9}
# Van-der-Waals-Radien in Å (Bondi 1964; Ag, Se u. a. nach Alvarez 2013) für das Kalottenmodell; sonst 2,0 Å
VDW = {"H": 1.20, "B": 1.92, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "Si": 2.10, "P": 1.80, "S": 1.80,
       "Cl": 1.75, "Br": 1.85, "I": 1.98, "Se": 1.90, "Te": 2.06, "As": 1.85, "Na": 2.27, "K": 2.75, "Mg": 1.73,
       "Ni": 1.63, "Cu": 1.40, "Zn": 1.39, "Pd": 1.63, "Ag": 1.72, "Pt": 1.75, "Au": 1.66, "Hg": 1.55, "Sn": 2.17}
# Farben nach dem üblichen CPK/Jmol-Schema
COLOR = {"H": "#ffffff", "C": "#8e8a8a", "N": "#3050f8", "O": "#ff0d0d", "F": "#90e050", "Cl": "#1ff01f",
         "Br": "#a62929", "I": "#940094", "S": "#ffff30", "P": "#ff8000", "B": "#ffb5b5", "Si": "#f0c8a0",
         "Fe": "#e06633", "Co": "#f090a0", "Ni": "#50d050", "Cu": "#c88033", "Zn": "#7d80b0", "Pd": "#006985",
         "Pt": "#d0d0e0", "Au": "#ffd123", "Ag": "#34479a", "Ru": "#248f8f", "Rh": "#0a7d8c", "Ir": "#175487",
         "Li": "#cc80ff", "Na": "#ab5cf2", "K": "#8f40d4", "Mg": "#8aff00", "Ca": "#3dff00",
         "Se": "#7d9cc4", "Te": "#d47a00", "As": "#bd80e3", "Sb": "#9e63b5", "Sn": "#668080", "Ge": "#668f8f",
         "Ga": "#c28f8f", "Al": "#bfa6a6", "Hg": "#b8b8d0", "Cd": "#ffd98f", "Pb": "#575961", "Bi": "#9e4fb5",
         "Mo": "#54b5b5", "W": "#2194d6", "Mn": "#9c7ac7", "Cr": "#8a99c7", "Ti": "#bfc2c7", "V": "#a6a6ab",
         "Zr": "#94e0e0", "Os": "#266696", "Re": "#267dab", "Ln": "#70d4ff"}  # C, Ag, Se wie in Olex2, sonst Jmol


def to_cartesian(c: tuple[float, ...]) -> np.ndarray:
    """Matrix von Bruch- in kartesische Koordinaten (Å), a entlang x, b in der xy-Ebene."""
    a, b, cc, al, be, ga = c
    ca, cb, cg, sg = np.cos(np.radians(al)), np.cos(np.radians(be)), np.cos(np.radians(ga)), np.sin(np.radians(ga))
    v = np.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)
    return np.array([[a, b * cg, cc * cb], [0, b * sg, cc * (ca - cb * cg) / sg], [0, 0, cc * v / sg]])


@dataclass
class Structure:
    labels: list[str]
    elements: list[str]
    xyz: np.ndarray  # kartesisch, Å
    asym: np.ndarray  # True = Atom der asymmetrischen Einheit, False = symmetrieerzeugt
    bonds: list[tuple[int, int]]
    cell_m: np.ndarray  # Bruch → kartesisch
    u: np.ndarray  # (n, 3, 3) Auslenkung kartesisch, Å²; isotrope Atome U·I
    aniso: np.ndarray  # True = anisotrop verfeinert
    part: np.ndarray  # Fehlordnungslage (SHELX PART, CIF _atom_site_disorder_group), 0 = geordnet
    occ: np.ndarray | None = None  # Besetzung
    periodic: bool = False  # bereits auf eine Zelle begrenztes Bindungsnetz
    operations: list[tuple[np.ndarray, np.ndarray]] | None = None
    names: list[str] | None = None  # Atomname in der CIF je Atom (auch für Symmetriekopien)

    def name(self, i: int) -> str:
        return self.names[i] if self.names else self.labels[i]

    def symmetry(self, i):
        return _xyz_op(*self.operations[i]) if self.operations else "x,y,z"


# Halbachsen-Faktor des 50-%-Ellipsoids: √χ²(0,5; 3 Freiheitsgrade)
TELP = {30: 1.19316899, 50: 1.53817225, 70: 1.91438522, 90: 2.50027771}  # √χ²(3, p)
TELP50 = TELP[50]


def u_cart(u: np.ndarray, m: np.ndarray) -> np.ndarray:
    """CIF-Uij (auf a, b, c bezogen) → kartesisch: U_c = M·N·U·N·Mᵀ mit N = diag(a*, b*, c*)."""
    an = m @ np.diag(np.linalg.norm(np.linalg.inv(m), axis=1))
    return an @ u @ an.T


def _bond_ok(els: list[str], part: np.ndarray, i: np.ndarray, j: np.ndarray, dist: np.ndarray) -> np.ndarray:
    """Bindung, wenn 0,5 Å < d < r_i + r_j + 0,45 Å; nie H–H und nie zwischen verschiedenen Fehlordnungslagen
    (PART n bindet nur an PART 0 und an PART n, wie in SHELXL)."""
    r = np.array([COV.get(e, 1.5) for e in els])
    h = np.array([e == "H" for e in els])
    return ((dist > 0.5) & (dist < r[i] + r[j] + 0.45) & ~(h[i] & h[j])
            & ((part[i] == 0) | (part[j] == 0) | (part[i] == part[j])))


def _bond_list(els: list[str], xyz: np.ndarray, part: np.ndarray) -> list[tuple[int, int]]:
    from scipy.spatial import cKDTree

    if len(xyz) < 2:
        return []
    cut = 2 * max(COV.get(e, 1.5) for e in els) + 0.45
    pr = cKDTree(xyz).query_pairs(cut, output_type="ndarray")
    if not len(pr):
        return []
    i, j = pr[:, 0], pr[:, 1]
    ok = _bond_ok(els, part, i, j, np.linalg.norm(xyz[i] - xyz[j], axis=1))
    return sorted((int(x), int(y)) for x, y in zip(i[ok], j[ok]))


def _near(f: np.ndarray, centre: np.ndarray) -> np.ndarray:
    """Bild um ganze Zellen neben ``centre`` legen; die Suche über −1…+1 Zellen erfasst dann auch Atome der
    asymmetrischen Einheit außerhalb von 0…1 (z. B. auf einer Achse bei x = y = 1)."""
    return f - np.round(f - centre)


def major(occ: float, part: int) -> bool:
    """Gehört das Atom zur Hauptlage? PART 0 immer; sonst Besetzung > 0,5, bei genau 0,5 die ungerade Lage.
    shortcut: wertet jedes Atom einzeln aus – bei Fehlordnung mit drei Lagen (je < 0,5) entfallen alle; dann
    „Fehlordnung: alle Lagen“ wählen."""
    return part == 0 or occ > 0.5 + 1e-6 or (abs(occ - 0.5) < 1e-6 and part % 2 == 1)


def structure(d: dict[str, str], lps: list[dict[str, list[str]]], grow: bool = True,
              minor: bool = False) -> Structure | None:
    """Atome mit Bindungen (Abstand < Summe der Kovalenzradien + 0,45 Å). Mit ``grow`` werden Moleküle, die die
    asymmetrische Einheit über Symmetrie fortsetzt, vervollständigt (wie „grow“ in Olex2), höchstens zehn Runden.
    Ohne ``minor`` nur die Hauptlage fehlgeordneter Gruppen."""
    from scipy.spatial import cKDTree

    c = cell(d)
    if not all(c[:3]):
        return None
    m = to_cartesian(tuple(x or 90.0 for x in c))
    base = [x for x in _sites(lps) if x[3] != 0 and (minor or major(x[3], x[5]))]
    if not base:
        return None
    labels, els = [b[0] for b in base], [b[1] for b in base]
    names = list(labels)
    frac = np.array([b[2] for b in base])
    part = np.array([b[5] for b in base])
    ani = adps(lps)
    us = [u_cart(ani[b[0]], m) if b[0] in ani else b[4] * np.eye(3) for b in base]
    aniso = [lab in ani for lab in labels]
    occ = [b[3] for b in base]
    asym = [True] * len(base)
    operations = [(np.eye(3), np.zeros(3))] * len(base)
    if grow:
        ops = symops(lps)
        minv = np.linalg.inv(m)
        rots = [m @ mm @ minv for mm, _t in ops]  # Drehung kartesisch für U
        shifts = np.array(list(np.ndindex(3, 3, 3))) - 1
        # alle Bilder: Atom × Operation × Verschiebung −1, 0, +1
        src = np.repeat(np.arange(len(base)), len(ops) * len(shifts))
        opi = np.tile(np.repeat(np.arange(len(ops)), len(shifts)), len(base))
        cen = frac.mean(axis=0)
        cf = np.concatenate([np.concatenate([_near(f @ mm.T + t, cen) + shifts for mm, t in ops])
                             for f in frac[:, None, :]])
        cq = cf @ m.T
        cut = 2 * max(COV.get(e, 1.5) for e in els) + 0.45
        cart = frac @ m.T
        sources = list(range(len(base)))
        for _ in range(10):
            dist, idx = cKDTree(cart).query(cq, k=min(12, len(cart)), distance_upper_bound=cut)
            dist, idx = dist.reshape(len(cq), -1), idx.reshape(len(cq), -1)
            new = dist[:, 0] >= 0.1  # noch nicht vorhanden
            found = idx < len(cart)
            jj = np.where(found, idx, 0)
            r = np.array([COV.get(e, 1.5) for e in els])  # vorhandene Atome; die ersten len(base) sind die Quellen
            h = np.array([e == "H" for e in els])
            ok = np.zeros(len(cq), bool)
            for k in range(dist.shape[1]):  # gleiche Regel wie _bond_ok: vorhandenes Atom j ↔ Bild von src
                j, dk = jj[:, k], dist[:, k]
                ok |= (found[:, k] & (dk > 0.5) & (dk < r[j] + r[src] + 0.45) & ~(h[j] & h[src])
                       & ((part[j] == 0) | (part[src] == 0) | (part[j] == part[src])))
            pick = np.flatnonzero(new & ok)
            if not len(pick):
                break
            keep: list[int] = []  # gleiche Lage über zwei Operationen nur einmal
            for k in pick:
                if not keep or np.min(np.linalg.norm(cq[keep] - cq[k], axis=1)) >= 0.1:
                    keep.append(int(k))
            for k in keep:
                i = int(src[k])
                mm, t = ops[opi[k]]
                operations.append((mm, t + np.rint(cf[k] - mm @ frac[i] - t)))
                labels.append(labels[i] + "'")
                names.append(names[i])
                els.append(els[i])
                us.append(rots[opi[k]] @ us[i] @ rots[opi[k]].T)
                aniso.append(aniso[i])
                occ.append(occ[i])
                asym.append(False)
            part = np.concatenate([part, part[src[keep]]])
            cart = np.vstack([cart, cq[keep]])
            frac = np.vstack([frac, cf[keep]])
            # Erreicht ein Bindungsweg dasselbe Atom in einer anderen Zelle, wächst das Netz unbegrenzt.
            sources.extend(src[keep])
            sites = [(i, *f) for i, f in zip(sources, np.round(frac, 6) % 1)]
            for group in _components(len(cart), _bond_list(els, cart, part)):
                if len({sites[i] for i in group}) < len(group):
                    unit = structure(d, lps, grow=False, minor=minor)
                    return pack(unit, lps, network=True)
    xyz = frac @ m.T
    return Structure(labels, els, xyz, np.array(asym), _bond_list(els, xyz, part), m, np.array(us), np.array(aniso),
                     part, np.array(occ), operations=operations, names=names)


HB_ELEMENTS = {"N", "O", "F", "S", "Cl", "Br"}  # Donoren und Akzeptoren


@dataclass
class HBond:
    d: str
    h: str
    a: str
    d_dh: float
    d_ha: float
    d_da: float
    angle: float  # D–H···A, °
    sym: str  # Symmetrieoperation des Akzeptors, leer = asymmetrische Einheit
    h_i: int  # Index des H in Structure
    a_xyz: np.ndarray  # Akzeptorlage kartesisch, Å


def hbonds(s: Structure, lps: list[dict[str, list[str]]], max_da: float = 3.2,
           min_angle: float = 120.0) -> list[HBond]:
    """Wasserstoffbrücken D–H···A der asymmetrischen Einheit: D, A ∈ N, O, F, S, Cl, Br, D···A ≤ ``max_da`` und
    D–H···A ≥ ``min_angle``. Akzeptoren auch in Nachbarmolekülen (alle Symmetrieoperationen, Zellen −1…+1).
    shortcut: feste Grenzen statt van-der-Waals-Summen – für lange Brücken zu Cl/Br ``max_da`` erhöhen."""
    asym = np.flatnonzero(s.asym)
    minv = np.linalg.inv(s.cell_m)
    acc = [i for i in asym if s.elements[i] in HB_ELEMENTS]
    if not acc:
        return []
    ops = symops(lps)
    shifts = np.array(list(np.ndindex(3, 3, 3))) - 1
    fa = np.array([minv @ s.xyz[i] for i in acc])
    out = []
    for i, j in s.bonds:
        for h, dn in ((i, j), (j, i)):
            if s.elements[h] != "H" or s.elements[dn] not in HB_ELEMENTS or not s.asym[h]:
                continue
            seen: list[np.ndarray] = []
            for mm, t in ops:
                img = fa @ mm.T + t
                base = _near(img, minv @ s.xyz[dn])  # Bilder neben dem Donor
                for sh in shifts:
                    q = (base + sh) @ s.cell_m.T
                    dda = np.linalg.norm(q - s.xyz[dn], axis=1)
                    for n in np.flatnonzero((dda <= max_da) & (dda > 0.5)):
                        if any(np.linalg.norm(q[n] - x) < 0.01 for x in seen):
                            continue
                        u, v = s.xyz[dn] - s.xyz[h], q[n] - s.xyz[h]
                        ang = float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))
                        if ang < min_angle:
                            continue
                        seen.append(q[n])
                        tr = np.round(base[n] + sh - img[n]) + t  # tatsächliche Verschiebung des Akzeptors
                        same = np.array_equal(mm, np.eye(3)) and not tr.any()
                        out.append(HBond(s.labels[dn], s.labels[h], s.labels[acc[n]], float(np.linalg.norm(u)),
                                         float(np.linalg.norm(v)), float(dda[n]), ang,
                                         "" if same else _xyz_op(mm, tr), h, q[n]))
    return sorted(out, key=lambda b: b.d_da)


def _geometry_idx(s: Structure):
    """Wie :func:`geometry`, aber mit Atomindizes statt Namen: ([(i, j, d)], [(a, c, b, Winkel)])."""
    heavy = {i for i, e in enumerate(s.elements) if e != "H"}
    nb: dict[int, list[int]] = {i: [] for i in heavy}
    bonds = []
    for i, j in s.bonds:
        if i in heavy and j in heavy and (s.asym[i] or s.asym[j]):
            bonds.append((i, j, float(np.linalg.norm(s.xyz[i] - s.xyz[j]))))
        if i in heavy and j in heavy:
            nb[i].append(j)
            nb[j].append(i)
    angles = []
    for c in sorted(heavy):
        if not s.asym[c]:
            continue
        for k, a in enumerate(nb[c]):
            for b in nb[c][k + 1:]:
                u, v = s.xyz[a] - s.xyz[c], s.xyz[b] - s.xyz[c]
                ang = float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))
                angles.append((a, c, b, ang))
    return bonds, angles


def geometry(s: Structure) -> tuple[list[tuple[str, str, float]], list[tuple[str, str, str, float]]]:
    """Bindungslängen (Å) und Winkel (°) ohne H, nur mit mindestens einem Atom der asymmetrischen Einheit.
    Ohne Standardabweichungen; mit s.u. liefert :func:`geometry_text` die Tabellentexte."""
    bonds, angles = _geometry_idx(s)
    lab = s.labels
    return ([(lab[i], lab[j], x) for i, j, x in bonds], [(lab[a], lab[c], lab[b], x) for a, c, b, x in angles])


def su(v: str) -> float:
    """Standardabweichung in Einheiten des Werts: '1.523(3)' → 0.003; ohne Klammer 0."""
    m = re.match(r"\s*[-+]?\d*\.?(\d*)(?:[eE][-+]?\d+)?\((\d+)\)", v)
    return int(m.group(2)) * 10.0 ** -len(m.group(1)) if m else 0.0


def fmt_su(x: float, s: float) -> str:
    """Wert mit s.u. in Klammern, IUCr-Regel 19: s.u. mit 1 oder 2 Stellen (2, wenn die erste Stelle 1 ist):
    (1.5234, 0.0030) → '1.523(3)', (1.5234, 0.0012) → '1.5234(12)'."""
    if not s > 0:
        return f"{x:g}"
    e = int(np.floor(np.log10(s)))
    dec = max(0, -e + (1 if s / 10.0 ** e < 1.95 else 0))
    return f"{x:.{dec}f}({round(s * 10 ** dec)})"


def _coord_su(lps: list[dict[str, list[str]]]) -> dict[str, np.ndarray]:
    lp = _loop(lps, "_atom_site_label")
    cols = [lp.get(f"_atom_site_fract_{c}", []) for c in "xyz"]
    return {lab: np.array([su(c[k]) if k < len(c) else 0.0 for c in cols])
            for k, lab in enumerate(lp.get("_atom_site_label", []))}


def _calc_su(s: Structure, d: dict[str, str], sig: dict[str, np.ndarray], idx: list[int]) -> float:
    """s.u. eines Abstands (2 Atome) oder Winkels (3 Atome) aus den s.u. der Atomlagen und der Zelle.
    shortcut: Fehlerfortpflanzung ohne Kovarianzen (wie PLATON-Näherung) – bei korrelierten Lagen etwas zu groß
    oder zu klein; für die Publikation die _geom-Werte aus SHELXL, bei .fcf/Kovarianz-Lesen hier nachrüsten."""
    base = {s.name(i): i for i in range(len(s.labels)) if s.asym[i]}
    ops = s.operations or [(np.eye(3), np.zeros(3))] * len(s.labels)
    minv = np.linalg.inv(s.cell_m)
    names = [s.name(i) for i in idx]
    if any(n not in base or n not in sig for n in names):
        return 0.0
    f0 = [minv @ s.xyz[base[n]] for n in names]
    c0 = np.array(cell(d))
    cs = np.array([su(get(d, [k])) for k in ("_cell_length_a", "_cell_length_b", "_cell_length_c",
                                              "_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma")])
    p0 = np.concatenate([np.ravel(f0), c0])
    sp = np.concatenate([np.concatenate([sig[n] for n in names]), cs])

    def value(p):
        m = to_cartesian(tuple(p[-6:]))
        x = [m @ (ops[i][0] @ p[3 * k:3 * k + 3] + ops[i][1]) for k, i in enumerate(idx)]
        if len(x) == 2:
            return float(np.linalg.norm(x[0] - x[1]))
        u, v = x[0] - x[1], x[2] - x[1]
        return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))

    var = 0.0
    for k in np.flatnonzero(sp > 0):
        h = np.zeros_like(p0)
        h[k] = 1e-6
        var += ((value(p0 + h) - value(p0 - h)) / 2e-6 * sp[k]) ** 2
    return float(np.sqrt(var))


def geometry_text(s: Structure, d: dict[str, str], lps: list[dict[str, list[str]]],
                  esd: dict[tuple[str, ...], str] | None = None):
    """Tabellentexte zu :func:`geometry` mit s.u.: bevorzugt der _geom-Wert der CIF (``esd`` aus :func:`geom_esd`),
    sonst berechnet (:func:`_calc_su`), sonst ohne s.u. Zeilen: (Atom, Atom, 'Wert') und (Atom, Atom, Atom, 'Wert')."""
    esd = esd if esd is not None else geom_esd(lps)
    sig = _coord_su(lps)
    bonds, angles = _geometry_idx(s)

    def text(idx, x, tol, dec):
        labs = [s.name(i) for i in idx]
        if (t := with_esd(esd, labs, x, tol)) is not None:
            return t
        e = _calc_su(s, d, sig, idx)
        return fmt_su(x, e) if e > 0 else f"{x:.{dec}f}"

    return ([(s.labels[i], s.labels[j], text([i, j], x, 0.01, 3)) for i, j, x in bonds],
            [(s.labels[a], s.labels[c], s.labels[b], text([a, c, b], x, 0.2, 1)) for a, c, b, x in angles])


def torsion(a: np.ndarray, b: np.ndarray, c: np.ndarray, d: np.ndarray) -> float:
    """Torsionswinkel A–B–C–D in ° (−180…180, IUPAC-Vorzeichen: im Uhrzeigersinn positiv)."""
    b0, b1, b2 = b - a, c - b, d - c
    n1, n2 = np.cross(b0, b1), np.cross(b1, b2)
    return float(np.degrees(np.arctan2(np.cross(n1, n2) @ b1 / np.linalg.norm(b1), n1 @ n2)))


def torsions(s: Structure) -> list[tuple[str, str, str, str, float]]:
    """Torsionswinkel ohne H über jede Bindung B–C mit mindestens einem Atom der asymmetrischen Einheit."""
    heavy = {i for i, e in enumerate(s.elements) if e != "H"}
    nb: dict[int, list[int]] = {i: [] for i in heavy}
    for i, j in s.bonds:
        if i in heavy and j in heavy:
            nb[i].append(j)
            nb[j].append(i)
    out = []
    for b, c in s.bonds:
        if b not in heavy or c not in heavy or not (s.asym[b] or s.asym[c]):
            continue
        for a in nb[b]:
            for d in nb[c]:
                if a != c and d != b and a != d:
                    out.append((s.labels[a], s.labels[b], s.labels[c], s.labels[d],
                                torsion(s.xyz[a], s.xyz[b], s.xyz[c], s.xyz[d])))
    return out


def _components(n: int, bonds: list[tuple[int, int]]) -> list[list[int]]:
    parent = list(range(n))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in bonds:
        parent[root(i)] = root(j)
    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(root(i), []).append(i)
    return list(groups.values())


def pack(s: Structure, lps: list[dict[str, list[str]]], *, network: bool = False) -> Structure:
    """Packung wie „pack“ in Olex2: jedes Molekül mit allen Symmetrieoperationen, so verschoben, dass sein
    Schwerpunkt in der Elementarzelle liegt (0 ≤ f < 1). Die Ausgangsatome bleiben unverändert vorne (gleiche
    Indizes, H-Brücken passen weiter); Kopien sind symmetrieerzeugt (asym = False)."""
    if s.periodic:
        return s
    minv = np.linalg.inv(s.cell_m)
    frac = s.xyz @ minv.T
    labels, els, pos, us, ani, asym = list(s.labels), list(s.elements), list(frac), list(s.u), list(s.aniso), list(s.asym)
    operations = list(s.operations or [(np.eye(3), np.zeros(3))] * len(labels))
    parts = list(s.part)
    names = [s.name(i) for i in range(len(labels))]
    occs = list(s.occ) if s.occ is not None else [1.0] * len(labels)
    bonds = [] if network else list(s.bonds)
    groups = _components(len(frac), bonds)
    cents = [frac[g].mean(axis=0) for g in groups]
    ops = symops(lps)
    for g in groups:
        local = {i: k for k, i in enumerate(g)}
        gb = [] if network else [(local[i], local[j]) for i, j in s.bonds if i in local]
        for mm, t in ops:
            f = frac[g] @ mm.T + t
            shift = np.floor(f.mean(axis=0) + 1e-6)
            f -= shift
            c = f.mean(axis=0)
            if any(np.linalg.norm(((c - x + 0.5) % 1.0 - 0.5) @ s.cell_m.T) < 0.05 for x in cents):
                continue  # dieses Molekül liegt schon da (auch um eine Zelle verschoben)
            cents.append(c)
            r = s.cell_m @ mm @ minv
            off = len(pos)
            for k, i in enumerate(g):
                old_m, old_t = operations[i]
                operations.append((mm @ old_m, mm @ old_t + t - shift))
                labels.append(s.labels[i] + "'" if s.asym[i] else s.labels[i])
                names.append(s.name(i))
                els.append(s.elements[i])
                pos.append(f[k])
                us.append(r @ s.u[i] @ r.T)
                ani.append(s.aniso[i])
                parts.append(s.part[i])
                occs.append(occs[i])
                asym.append(False)
            bonds += [(off + i, off + j) for i, j in gb]
    xyz = np.array(pos) @ s.cell_m.T
    if network:
        bonds = _bond_list(els, xyz, np.array(parts))
    return Structure(labels, els, xyz, np.array(asym), bonds, s.cell_m, np.array(us),
                     np.array(ani), np.array(parts), np.array(occs), periodic=network, operations=operations,
                     names=names)


def pretty(label: str, el: str) -> str:
    """SHELX schreibt Namen oft groß („AG16“); angezeigt wird das Element wie üblich („Ag16“)."""
    return el + label[len(el):] if label[:len(el)].upper() == el.upper() else label


def _name(s: Structure, i: int) -> str:
    return pretty(s.labels[i], s.elements[i])


def atom_info(s: Structure, i: int) -> list[str]:
    """Angaben zu einem Atom wie beim Überfahren in Olex2: Name, Lage, Besetzung, Auslenkung, Bindungen."""
    f = np.linalg.solve(s.cell_m, s.xyz[i])
    out = [f"{_name(s, i)} ({s.elements[i]})" + ("" if s.asym[i] else " – symmetrieerzeugt"),
           f"x, y, z = {f[0]:.4f}, {f[1]:.4f}, {f[2]:.4f}"]
    occ = float(s.occ[i]) if s.occ is not None else 1.0
    out.append(f"Besetzung {occ:.3f}" + (f", PART {int(s.part[i])}" if s.part[i] else ""))
    w = np.linalg.eigvalsh(s.u[i])
    if s.aniso[i]:
        out.append(f"Ueq = {np.trace(s.u[i]) / 3:.4f} Å² (U₁, U₂, U₃ = {w[2]:.4f}, {w[1]:.4f}, {w[0]:.4f})")
        if w[0] <= 0:
            out.append("nicht positiv definit (NPD)!")
    else:
        out.append(f"Uiso = {w[0]:.4f} Å²")
    out.append(f"Symmetrie {s.symmetry(i)}")
    nb = sorted(((float(np.linalg.norm(s.xyz[i] - s.xyz[j])), _name(s, j)) for a, b in s.bonds if i in (a, b)
                 for j in (b if a == i else a,)))
    if nb:
        out.append("Bindungen: " + ", ".join(f"{lab} {d:.3f} Å" for d, lab in nb))
    return out


_GEOM = (("_geom_bond_atom_site_label_", 2, "_geom_bond_distance"),
         ("_geom_angle_atom_site_label_", 3, "_geom_angle"),
         ("_geom_torsion_atom_site_label_", 4, "_geom_torsion"))


def geom_esd(lps: list[dict[str, list[str]]]) -> dict[tuple[str, ...], str]:
    """Abstände, Winkel und Torsionen mit Standardabweichung aus den _geom-Schleifen der CIF, z. B.
    ('C1', 'O1') → '1.234(2)'; jede Atomfolge auch rückwärts. Ohne Schleifen leer (z. B. SHELX .res)."""
    out: dict[tuple[str, ...], str] = {}
    for prefix, n, value in _GEOM:
        lp = _loop(lps, prefix + "1")
        cols = [lp.get(f"{prefix}{k}", []) for k in range(1, n + 1)]
        for k, v in enumerate(lp.get(value, [])):
            try:
                labs = tuple(c[k] for c in cols)
            except IndexError:
                break
            out[labs] = out[labs[::-1]] = v
    return out


def with_esd(esd: dict[tuple[str, ...], str], labels: list[str], value: float, tol: float) -> str | None:
    """CIF-Wert mit Standardabweichung für diese Atome (Namen wie in der CIF, :meth:`Structure.name`), wenn er zum
    berechneten Wert passt (|Δ| ≤ ``tol``: dieselbe Atomfolge kann über eine andere Symmetrie anders sein)."""
    v = esd.get(tuple(labels)) or esd.get(tuple(lab.rstrip("'") for lab in labels))
    return v if v is not None and (x := number(v)) is not None and abs(x - value) <= tol else None


def measure(s: Structure, sel: list[int], esd: dict[tuple[str, ...], str] | None = None) -> str:
    """Messung der ausgewählten Atome wie in Olex2: 2 → Abstand, 3 → Winkel am mittleren Atom, 4 → Torsion,
    ab 5 → mittlere Ebene (RMS- und größte Abweichung). Mit ``esd`` (aus :func:`geom_esd`) stehen Werte, die die
    CIF mit Standardabweichung angibt, in dieser Form da, z. B. „2.634(1) Å“."""
    lab = [_name(s, i) for i in sel]
    x = s.xyz[sel]
    raw = [s.name(i) for i in sel]
    if len(sel) == 2:
        d = float(np.linalg.norm(x[0] - x[1]))
        return f"{lab[0]}–{lab[1]}  {with_esd(esd or {}, raw, d, 0.01) or f'{d:.3f}'} Å"
    if len(sel) == 3:
        u, v = x[0] - x[1], x[2] - x[1]
        ang = float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))
        return f"{lab[0]}–{lab[1]}–{lab[2]}  {with_esd(esd or {}, raw, ang, 0.2) or f'{ang:.2f}'}°"
    if len(sel) == 4:
        tor = torsion(*x)
        return f"{'–'.join(lab)}  {with_esd(esd or {}, raw, tor, 0.5) or f'{tor:.2f}'}° (Torsion)"
    if len(sel) >= 5:
        from .rings import plane
        try:
            fit = plane(x)
        except ValueError as exc:
            return str(exc)
        d = fit.deviations
        return (f"Ebene durch {len(sel)} Atome: RMS {fit.rms:.3f} Å, "
                f"größte Abweichung {lab[int(np.argmax(abs(d)))]} {np.max(abs(d)):.3f} Å")
    return ""


# Rust-Port aus rust/cif-rs (alle aufgezeichneten Fälle gleich, ADR-006); ohne Build gelten die Fassungen oben.
# Auch die Python-Funktionen oben rufen dann die Rust-Fassungen (gleiche Namen im Modul).
try:  # PEAKWERK_PYTHON_ONLY=1: nur Python, z. B. zum Aufzeichnen des Originals für rust-anything
    import cif_rs as _rs
except ImportError:
    _rs = None
if _rs is not None and not os.environ.get("PEAKWERK_PYTHON_ONLY"):
    # nur parse und loops spürbar schneller (87 ms bei einer 500-KB-CIF); number, powder, shelx, major
    # sparen unter 20 ms (major ist gar nicht schneller) und bleiben Python
    parse, _raw_loops = _rs.parse, _rs.loops  # noqa: F811
