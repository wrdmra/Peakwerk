"""Ansatzrechner: Einwaagen, Äquivalente, Ausbeute, Reaktionsschema und Mengentext (ohne GUI).

Alle Größen folgen linear aus der Stoffmenge n (mmol = mg / (g/mol)); Vorgaben werden nie aus Rechenwerten
zurückgeschrieben, gerundet wird nur bei der Ausgabe.

* n = m · w / M          (Einwaage m in mg, Gehalt w als Massenanteil, M in g/mol)
* m = V · ρ · 1000       (V in mL, ρ in g/mL)
* n = c · V              (Lösung: c in mol/L, V in mL)
* Limitierend: kleinster Formelumsatz ξ = n/ν (IUPAC Green Book, Reaktionsumsatz) unter Edukten und Reagenzien
* theoretische Ausbeute n(P) = ξ · ν(P); Ausbeute = n(isoliert) / n(P)

Molmassen: mittlere Atommassen aus dem Periodensystem von RDKit (wie ``mol.core.Molecule.mass``).
"""

from __future__ import annotations

import html
import math
import re
from dataclasses import asdict, dataclass, field, fields

ROLES = ("Edukt", "Reagenz", "Katalysator", "Lösungsmittel", "Produkt")
EDUKT, REAGENZ, KATALYSATOR, LOESUNGSMITTEL, PRODUKT = ROLES
# Vorgabe je Zeile: Kennung -> Beschriftung
GIVEN = {"": "–", "eq": "Äq.", "molpct": "mol-%", "n": "n / mmol", "mg": "m / mg", "g": "m / g", "ml": "V / mL",
         "ul": "V / µL", "ziel": "c Ansatz / (mol/L)"}
AMOUNTS = ("n", "mg", "g", "ml", "ul")


@dataclass
class Row:
    role: str = EDUKT
    name: str = ""
    formula: str = ""  # auch Hydrat/Salz: „CuSO4·5H2O“
    smiles: str = ""  # nur für das Schema
    m: float | None = None  # Molmasse von Hand (g/mol); sonst aus der Formel
    nu: float = 1.0  # stöchiometrischer Koeffizient; 0 = nicht an der Bilanz beteiligt
    given: str = ""
    value: float | None = None
    density: float | None = None  # g/mL
    density_source: str = ""
    purity: float | None = None  # % (w/w)
    conc: float | None = None  # mol/L, wenn als Lösung eingesetzt
    cid: int | None = None

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "Row":
        names = {f.name for f in fields(cls)}
        row = cls(**{k: v for k, v in d.items() if k in names})
        if row.role not in ROLES:
            row.role = EDUKT
        if row.given not in GIVEN:
            row.given = ""
        return row


@dataclass
class Out:
    m: float | None = None  # verwendete Molmasse
    n: float | None = None  # mmol (Produkt: isoliert)
    eq: float | None = None
    mass: float | None = None  # mg, wie eingewogen (inkl. Verunreinigung bzw. Lösung)
    volume: float | None = None  # mL
    theo_n: float | None = None
    theo_mass: float | None = None  # mg Reinstoff
    yield_pct: float | None = None
    error: str = ""


@dataclass
class Result:
    rows: list[Out]
    n_ref: float | None = None
    xi: float | None = None  # mmol Formelumsatz
    limiting: list[int] = field(default_factory=list)
    conc: float | None = None  # mol/L Bezugskomponente in den Lösungsmittelvolumina
    warnings: list[str] = field(default_factory=list)


# ------------------------------------------------------------------ Molmasse
def formula_mass(text: str) -> float:
    """Molmasse (g/mol) einer Summen- oder Halbstrukturformel mit Klammern und Addukten („Cu(OAc)2“ nicht:
    Gruppenkürzel werden abgelehnt), z. B. „CuSO4·5H2O“, „Pd(P(C6H5)3)4“."""
    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    bad = ValueError(f"Summenformel nicht lesbar: {text!r}")
    total = 0.0
    for part in re.split(r"[·•*]", text.replace(" ", "")):
        lead = re.match(r"\d+(?:\.\d+)?", part)
        factor, part = (float(lead[0]), part[lead.end():]) if lead else (1.0, part)
        stack, pos = [0.0], 0
        for m in re.finditer(r"([A-Z][a-z]?)(\d*)|([(\[])|([)\]])(\d*)", part):
            if m.start() != pos:
                raise bad
            pos = m.end()
            element, count, opening, closing, times = m.groups()
            if element:
                # shortcut: Ac und Ts sind fast immer Acetyl/Tosyl, nicht Actinium/Tenness
                if element in ("Ac", "Ts"):
                    raise bad
                try:
                    weight = 2.014102 if element == "D" else table.GetAtomicWeight(table.GetAtomicNumber(element))
                except RuntimeError:
                    raise bad from None
                stack[-1] += weight * int(count or 1)
            elif opening:
                stack.append(0.0)
            else:
                if len(stack) == 1:
                    raise bad
                group = stack.pop()
                stack[-1] += group * int(times or 1)
        if pos != len(part) or len(stack) != 1 or not stack[0]:
            raise bad
        total += factor * stack[0]
    return total


def molar_mass(row: Row) -> float | None:
    if row.m is not None:
        return row.m
    return formula_mass(row.formula) if row.formula.strip() else None


# ------------------------------------------------------------------ Rechnung
def _positive(value, name: str, upper: float = math.inf) -> None:
    if value is not None and not (math.isfinite(value) and 0 < value <= upper):
        raise ValueError(f"{name} muss größer als 0" + (f" und höchstens {upper:g}" if upper < math.inf else "") + " sein")


def _amount(row: Row, n_ref: float | None) -> Out:
    """n, Masse und Volumen einer Zeile aus ihrer Vorgabe."""
    out = Out()
    _positive(row.value, "Die Vorgabe")
    _positive(row.density, "Die Dichte")
    _positive(row.purity, "Der Gehalt", 100)
    _positive(row.conc, "Die Konzentration der Lösung")
    _positive(row.m, "Die Molmasse")
    if not (math.isfinite(row.nu) and row.nu >= 0):
        raise ValueError("Der Koeffizient darf nicht negativ sein")
    out.m = molar_mass(row)
    w = (row.purity or 100.0) / 100.0
    v, kind = row.value, row.given if row.value is not None else ""
    d, c = row.density, row.conc

    def need_m() -> float:
        if out.m is None:
            raise ValueError("Molmasse fehlt (Formel oder M eintragen)")
        return out.m

    def need_d() -> float:
        if d is None:
            raise ValueError("Dichte fehlt")
        return d

    if kind in ("n", "eq", "molpct"):
        if kind == "n":
            out.n = v
        elif n_ref is None:
            return out
        else:
            out.n = v * n_ref * (0.01 if kind == "molpct" else 1.0)
        if c is not None:
            out.volume = out.n / c
            out.mass = out.volume * d * 1000 if d else None
        else:
            out.mass = out.n * need_m() / w
            out.volume = out.mass / (d * 1000) if d else None
    elif kind in ("mg", "g"):
        out.mass = v * (1000 if kind == "g" else 1)
        out.volume = out.mass / (d * 1000) if d else None
        if c is not None:
            out.n = c * out.mass / (need_d() * 1000)
        elif row.role != LOESUNGSMITTEL:
            out.n = out.mass * w / need_m()
        elif out.m:
            out.n = out.mass * w / out.m
    elif kind in ("ml", "ul"):
        out.volume = v / (1000 if kind == "ul" else 1)
        out.mass = out.volume * d * 1000 if d else None
        if c is not None:
            out.n = c * out.volume
        elif row.role != LOESUNGSMITTEL:
            need_d()
            out.n = out.mass * w / need_m()
        elif out.m and out.mass:
            out.n = out.mass * w / out.m
    return out


def calculate(rows: list[Row], ref: int | None) -> Result:
    """``ref``: Index der Bezugskomponente (1.00 Äq.); ihre Vorgabe muss eine Menge sein."""
    res = Result([Out() for _ in rows])

    def run(i: int, n_ref: float | None) -> Out:
        try:
            return _amount(rows[i], n_ref)
        except ValueError as e:
            return Out(error=str(e))

    if ref is not None and 0 <= ref < len(rows):
        if rows[ref].given in AMOUNTS and rows[ref].value is not None:
            res.n_ref = run(ref, None).n
        else:
            res.warnings.append("Die Bezugskomponente braucht eine Menge (n, Masse oder Volumen).")
    res.rows = [run(i, res.n_ref) for i in range(len(rows))]

    xi = {}
    incomplete = False
    for i, (row, out) in enumerate(zip(rows, res.rows)):
        if res.n_ref and out.n is not None and row.role not in (PRODUKT, LOESUNGSMITTEL):
            out.eq = out.n / res.n_ref
        if row.role in (EDUKT, REAGENZ) and row.nu > 0:
            if out.n is None:
                incomplete = True
            else:
                xi[i] = out.n / row.nu
    if xi:
        res.xi = min(xi.values())
        res.limiting = [i for i, v in xi.items() if v <= res.xi * (1 + 1e-9)]
        if incomplete:
            res.warnings.append("Nicht alle Edukte und Reagenzien haben eine Menge: limitierende Komponente und "
                                "theoretische Ausbeute gelten nur für die berechneten Zeilen.")

    for i, (row, out) in enumerate(zip(rows, res.rows)):
        if row.role != PRODUKT:
            continue
        if res.xi is not None and row.nu > 0:
            out.theo_n = res.xi * row.nu
            out.theo_mass = out.theo_n * out.m if out.m else None
            if out.n is not None:
                out.yield_pct = 100 * out.n / out.theo_n
                if out.yield_pct > 100 + 1e-9:
                    res.warnings.append(f"Zeile {i + 1}: Ausbeute über 100 % – Lösungsmittelreste, Verunreinigung "
                                        "oder falsche Vorgabe?")

    # Lösungsmittel mit Zielkonzentration: Rest zu n_ref / c
    solvents = [i for i, r in enumerate(rows) if r.role == LOESUNGSMITTEL]
    targets = [i for i in solvents if rows[i].given == "ziel" and rows[i].value is not None and not res.rows[i].error]
    if targets and res.n_ref:
        i = targets[0]
        others = sum(res.rows[k].volume or 0 for k in solvents if k != i)
        volume = res.n_ref / rows[i].value - others
        if volume <= 0 or len(targets) > 1:
            res.rows[i].error = ("Nur ein Lösungsmittel kann die Zielkonzentration vorgeben" if len(targets) > 1
                                 else "Die anderen Lösungsmittel sind schon mehr als für diese Konzentration")
        else:
            out = res.rows[i]
            out.volume = volume
            if rows[i].density:
                out.mass = volume * rows[i].density * 1000
                out.n = out.mass * (rows[i].purity or 100) / 100 / out.m if out.m else None
    total = sum(res.rows[i].volume or 0 for i in solvents)
    if res.n_ref and total > 0:
        res.conc = res.n_ref / total
    return res


def scale(rows: list[Row], factor: float) -> list[Row]:
    """Neuer Ansatz: absolute Mengen mal ``factor``. Äquivalente und Konzentrationen bleiben; isolierte Ausbeuten
    der Produkte gehören zum alten Ansatz und werden geleert."""
    _positive(factor, "Der Faktor")
    if factor is None:
        raise ValueError("Der Faktor muss größer als 0 sein")
    out = []
    for row in rows:
        new = Row.from_dict(row.to_dict())
        if new.role == PRODUKT:
            new.value = None
        elif new.given in AMOUNTS and new.value is not None:
            new.value *= factor
        out.append(new)
    return out


# ------------------------------------------------------------------ Zahlen und Text
def sig(x: float, digits: int = 3, german: bool = False) -> str:
    """``digits`` signifikante Stellen ohne Exponentialschreibweise; Nullen am Ende bleiben („10.0“)."""
    if x == 0 or not math.isfinite(x):
        return "0" if x == 0 else "–"
    x = float(f"{x:.{digits - 1}e}")
    text = f"{x:.{max(digits - 1 - math.floor(math.log10(abs(x))), 0)}f}"
    return text.replace(".", ",") if german else text


def mass_text(mg: float, german: bool = False) -> str:
    return f"{sig(mg / 1000, 3, german)} g" if mg >= 999.5 else f"{sig(mg, 3, german)} mg"


def volume_text(ml: float, german: bool = False) -> str:
    return f"{sig(ml, 3, german)} mL" if ml >= 0.9995 else f"{sig(ml * 1000, 3, german)} µL"


def eq_text(row: Row, eq: float, german: bool = False) -> str:
    if row.role == KATALYSATOR:
        return f"{sig(eq * 100, 2, german)} {'Mol-%' if german else 'mol%'}"
    text = f"{eq:.2f}" if eq >= 0.0995 else sig(eq, 2)
    return f"{text.replace('.', ',')} Äq." if german else f"{text} eq"


def label(row: Row) -> str:
    return row.name.strip() or row.formula.strip() or row.smiles.strip() or "?"


def _item(row: Row, out: Out, german: bool) -> str:
    parts = []
    if row.role == LOESUNGSMITTEL:
        if out.volume is not None:
            parts.append(volume_text(out.volume, german))
        elif out.mass is not None:
            parts.append(mass_text(out.mass, german))
    else:
        if row.conc is not None:
            if out.volume is not None:
                parts.append(volume_text(out.volume, german))
            parts.append(f"{sig(row.conc, 3, german)} M")
        else:
            liquid = row.density is not None and out.volume is not None
            if liquid:
                parts.append(volume_text(out.volume, german))
            if out.mass is not None:
                parts.append(mass_text(out.mass, german))
            if row.purity is not None and row.purity < 100:
                pct = f"{row.purity:g}".replace(".", "," if german else ".")
                parts.append(f"{pct} % {'Gehalt' if german else 'purity'}")
        if out.n is not None:
            parts.append(f"{sig(out.n, 3, german)} mmol")
        if out.eq is not None:
            parts.append(eq_text(row, out.eq, german))
    return f"{label(row)} ({', '.join(parts)})" if parts else label(row)


def procedure_text(rows: list[Row], res: Result, language: str = "English") -> str:
    """Nur Mengenangaben aus der Tabelle – keine Arbeitsschritte."""
    german = language == "Deutsch"
    used = [(r, o) for r, o in zip(rows, res.rows) if r.role != PRODUKT and not o.error and (o.n or o.volume or o.mass)]
    lines = []
    if used:
        lines.append("; ".join(_item(r, o, german) for r, o in used) + ".")
    for row, out in zip(rows, res.rows):
        if row.role == PRODUKT and out.n is not None and out.mass is not None:
            parts = [mass_text(out.mass, german), f"{sig(out.n, 3, german)} mmol"]
            if out.yield_pct is not None:
                parts.append(f"{out.yield_pct:.0f} %" if german else f"{out.yield_pct:.0f}%")
            lines.append(f"{label(row)} ({', '.join(parts)}).")
    return "\n".join(lines)


HEAD = ["Rolle", "Name", "Formel", "M / (g/mol)", "ν", "Äq.", "n / mmol", "Masse / mg", "Volumen / mL",
        "Dichte / (g/mL)", "Gehalt / %", "c Lösung / (mol/L)", "n theor. / mmol", "Masse theor. / mg", "Ausbeute / %"]


def table(rows: list[Row], res: Result) -> list[list[str]]:
    def num(x, digits=5):
        return "" if x is None else f"{x:.{digits}g}"

    return [[r.role, r.name, r.formula, num(o.m, 7), num(r.nu), num(o.eq, 4), num(o.n), num(o.mass), num(o.volume),
             num(r.density), num(r.purity), num(r.conc), num(o.theo_n), num(o.theo_mass),
             "" if o.yield_pct is None else f"{o.yield_pct:.1f}"] for r, o in zip(rows, res.rows)]


# ------------------------------------------------------------------ Reaktionsschema
BOND = 30  # einheitliche Bindungslänge in SVG-Einheiten
FONT = 15
_SUB = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def _structure(smiles: str) -> tuple[str, float, float] | None:
    """(SVG-Inhalt ohne Wurzelelement, Breite, Höhe) mit fester Bindungslänge; None ohne lesbare Struktur."""
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    if mol is None:
        return None
    rdDepictor.Compute2DCoords(mol)
    draw = rdMolDraw2D.MolDraw2DSVG(-1, -1)  # Zeichenfläche wächst mit dem Molekül
    options = draw.drawOptions()
    options.clearBackground = False
    options.fixedBondLength = BOND
    options.useBWAtomPalette()
    rdMolDraw2D.PrepareAndDrawMolecule(draw, mol)
    draw.FinishDrawing()
    text = draw.GetDrawingText()
    root = re.search(r"<svg[^>]*?width='([\d.]+)px' height='([\d.]+)px'[^>]*>", text, re.S)
    body = text[root.end():text.rindex("</svg>")]
    return body.replace("<!-- END OF HEADER -->", "").strip(), float(root[1]), float(root[2])


def _formula_text(formula: str) -> str:
    """Ziffern nach Element oder Klammer tiefstellen, Vorfaktoren nicht."""
    return re.sub(r"(?<=[A-Za-z)\]])\d+", lambda m: m[0].translate(_SUB), formula)


def _text(x: float, y: float, content: str, size: int = FONT) -> str:
    return (f"<text x='{x:.1f}' y='{y:.1f}' font-family='Arial, Helvetica, sans-serif' font-size='{size}' "
            f"text-anchor='middle' fill='#000000'>{html.escape(content)}</text>")


def _width(content: str, size: int = FONT) -> float:
    return 0.6 * size * len(content)  # shortcut: geschätzte Textbreite, echte Schriftmaße nur bei Überlappung nötig


def scheme_svg(rows: list[Row], res: Result, conditions: str = "", temperature: str = "", time: str = "",
               german: bool = True) -> str:
    """Eigenständiges, vektorielles SVG: Edukte → Produkte, Reagenzien über, Lösungsmittel/T/Zeit unter dem Pfeil."""
    def name(row):
        text = row.name.strip()
        return _formula_text(row.formula.strip()) or row.smiles if text in ("", row.formula.strip()) else text

    above, below, left, right = [], [], [], []
    for row, out in zip(rows, res.rows):
        if row.role in (REAGENZ, KATALYSATOR):
            extra = f" ({eq_text(row, out.eq, german)})" if out.eq is not None else ""
            above.append(name(row) + extra)
        elif row.role == LOESUNGSMITTEL:
            below.append(name(row))
        else:
            (left if row.role == EDUKT else right).append(row)
    if not left or not right:
        raise ValueError("Für das Schema braucht es mindestens ein Edukt und ein Produkt.")
    above += [line.strip() for line in conditions.splitlines() if line.strip()]
    tail = ", ".join(x.strip() for x in (temperature, time) if x.strip())
    if below:
        below = [", ".join(below)]
    if tail:
        below.append(tail)

    def side(entries):
        blocks = []
        for row in entries:
            drawn = _structure(row.smiles)
            caption = name(row) if drawn is not None else ""
            text = caption if drawn is not None else name(row)
            nu = f"{row.nu:g}" if row.nu not in (0, 1) else ""
            w, h = (drawn[1], drawn[2]) if drawn else (_width(text, FONT + 3) + 8, BOND)
            blocks.append((drawn, text, nu, max(w, _width(caption)), w, h))
        return blocks

    blocks = [side(left), side(right)]
    top = max(BOND, *(b[5] for s in blocks for b in s))
    arrow = max(110.0, *(_width(t) + 30 for t in above + below), 0.0)
    line = FONT + 6
    middle = max(top / 2, len(above) * line + 8) + 10
    height = middle + max(top / 2 + line + 8, len(below) * line + 14) + 10

    parts, x = [], 12.0

    def add_side(entries):
        nonlocal x
        for k, (drawn, text, nu, slot, w, h) in enumerate(entries):
            if k:
                parts.append(_text(x + 14, middle + 6, "+", 22))
                x += 28
            if nu:
                parts.append(_text(x + 8, middle + 6, nu, 18))
                x += _width(nu, 18) + 8
            if drawn:
                parts.append(f"<g transform='translate({x + (slot - w) / 2:.1f},{middle - h / 2:.1f})'>{drawn[0]}</g>")
                parts.append(_text(x + slot / 2, middle + top / 2 + line - 4, text, FONT - 1))
            else:
                parts.append(_text(x + slot / 2, middle + 6, text, FONT + 3))
            x += slot

    add_side(blocks[0])
    x += 14
    parts.append(f"<path d='M {x:.1f},{middle:.1f} L {x + arrow - 9:.1f},{middle:.1f}' stroke='#000000' "
                 f"stroke-width='1.8' fill='none'/>")
    parts.append(f"<path d='M {x + arrow:.1f},{middle:.1f} L {x + arrow - 11:.1f},{middle - 5:.1f} "
                 f"L {x + arrow - 11:.1f},{middle + 5:.1f} Z' stroke='none' fill='#000000'/>")
    for k, t in enumerate(above):
        parts.append(_text(x + arrow / 2, middle - 9 - (len(above) - 1 - k) * line, t))
    for k, t in enumerate(below):
        parts.append(_text(x + arrow / 2, middle + 19 + k * line, t))
    x += arrow + 14
    add_side(blocks[1])
    width = x + 12
    return (f"<?xml version='1.0' encoding='UTF-8'?>\n<svg xmlns='http://www.w3.org/2000/svg' version='1.1' "
            f"width='{width:.0f}' height='{height:.0f}' viewBox='0 0 {width:.0f} {height:.0f}'>\n"
            + "\n".join(parts) + "\n</svg>\n")
