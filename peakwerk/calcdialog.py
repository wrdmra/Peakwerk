"""Gemeinsamer Dialog für die unabhängigen Rechenkerne."""
from __future__ import annotations

from .i18n import KeyComboBox

import math
from dataclasses import dataclass

from PySide6 import QtWidgets

from . import units
from .chrom import metrics
from .cv import randles
from .i18n import tr
from .ms import adducts, core as ms, kendrick
from .nmr import karplus, ab_system, c13net
from .thermal import kinetics
from .xrd import lattice


def number(text):
    value = float(text.replace(",", "."))
    if not math.isfinite(value):
        raise ValueError(tr("Endliche Zahl erforderlich."))
    return value


def integer(text):
    value = number(text)
    if value != int(value):
        raise ValueError(tr("Ganze Zahl erforderlich."))
    return int(value)


def numbers(text):
    return [number(part) for part in text.replace(";", " ").split()]


def line(label, value, unit=""):
    return f"{tr(label)}: {value:.7g} {unit}".rstrip() if value is not None else f"{tr(label)}: {tr('nicht erreichbar')}"


def unit_calc(v):
    mode, raw, freq, wavelength = v
    x = number(raw)
    if mode in ("nm", "cm⁻¹", "eV"):
        nm = x if mode == "nm" else units.wavenumber_to_nm(x) if mode == "cm⁻¹" else units.ev_to_nm(x)
        return [line("Wellenlänge", nm, "nm"), line("Wellenzahl", units.nm_to_wavenumber(nm), "cm⁻¹"),
                line("Energie", units.nm_to_ev(nm), "eV")]
    if mode == "ppm":
        return [line("Frequenzabstand", units.ppm_to_hz(x, number(freq)), "Hz")]
    if mode == "Hz":
        return [line("Chemische Verschiebung", units.hz_to_ppm(x, number(freq)), "ppm")]
    if mode == "2θ":
        return [line("Streuvektor", units.two_theta_to_q(x, number(wavelength)), "Å⁻¹")]
    return [line("Beugungswinkel", units.q_to_two_theta(x, number(wavelength)), "°")]


def karplus_calc(v):
    mode, value, a, b, c = v
    x, a, b, c = map(number, (value, a, b, c))
    if mode == "Winkel → J":
        return [line("Kopplung", karplus.karplus(x, a, b, c), "Hz")]
    angles = karplus.dihedral_from_j(x, a, b, c)
    return [line("Diederwinkel", angle, "°") for angle in angles] or [tr("Keine Lösung.")]


def esi_calc(v):
    mode, text = v
    if mode == "m/z → Masse":
        value = number(text)
        return [line(name, adducts.neutral_mass(value, name), "u") for name in adducts.ADDUCTS]
    try:
        mass = number(text)
    except ValueError:
        mass = ms.mass(ms.parse_formula(text))
    return [line("Neutrale Masse", mass, "u")] + [line(name, adducts.mz(mass, name)) for name in adducts.ADDUCTS]


def chrom_calc(v):
    t0, t1, t2, w1, w2, a, b = map(number, v)
    return [line("Retentionsfaktor k₁", metrics.capacity_factor(t1, t0)),
            line("Retentionsfaktor k₂", metrics.capacity_factor(t2, t0)),
            line("Trennfaktor α", metrics.selectivity(t1, t2, t0)),
            line("Auflösung Rs", metrics.resolution(t1, t2, w1, w2)),
            line("Bodenzahl N₁", metrics.plates_tangent(t1, w1)),
            line("Bodenzahl N₂", metrics.plates_tangent(t2, w2)),
            line("Tailingfaktor T", metrics.tailing_factor(a, b))]


def cv_calc(v):
    n, area, conc, d, scan, temp, slope = integer(v[0]), *map(number, v[1:])
    return [line("Spitzenstrom", randles.peak_current(n, area, conc, d, scan, temp), "A"),
            line("Diffusionskoeffizient", randles.diffusion_from_slope(slope, n, area, conc, temp), "cm²/s"),
            line("Spitzenabstand", randles.nernst_delta_ep(n, temp), "V")]


def lattice_calc(v):
    a, b, c, alpha, beta, gamma = map(number, v[:6])
    h, k, l = map(integer, v[6:9])
    wavelength = number(v[9])
    return [line("Zellvolumen", lattice.cell_volume(a, b, c, alpha, beta, gamma), "Å³"),
            line("Netzebenenabstand", lattice.d_spacing(h, k, l, a, b, c, alpha, beta, gamma), "Å"),
            line("Beugungswinkel", lattice.two_theta(h, k, l, a, b, c, wavelength, alpha, beta, gamma), "°")]


def kinetics_calc(v):
    rates, temps = map(numbers, v[:2])
    kiss, ozawa = kinetics.kissinger(rates, temps), kinetics.ozawa(rates, temps)
    return [line("Kissinger Eₐ", kiss.ea_kj, "kJ/mol"), line("Kissinger R²", kiss.r2),
            line("Ozawa Eₐ", ozawa.ea_kj, "kJ/mol"), line("Ozawa R²", ozawa.r2),
            line("Kristallinität", kinetics.crystallinity(*map(number, v[2:])), "%")]


def ab_calc(v):
    mode, raw = v
    values = numbers(raw)
    if mode == "Linien → Parameter":
        if len(values) != 4:
            raise ValueError(tr("Vier Linienlagen erforderlich."))
        p = ab_system.ab_parameters(*values)
        return [line("Kopplung", p.j, "Hz"), line("Verschiebungsunterschied", p.delta_nu, "Hz"),
                line("Mitte", p.center, "Hz")]
    if len(values) != 3:
        raise ValueError(tr("Mitte, J und Δν erforderlich."))
    return [line("Linienlage", x, "Hz") + " / " + line("Intensität", y) for x, y in ab_system.ab_lines(*values)]


def kendrick_calc(v):
    masses, base, nominal = numbers(v[0]), number(v[1]), integer(v[2])
    if not masses:
        raise ValueError(tr("Mindestens eine Masse erforderlich."))
    return [f"m/z {m:g} – " + line("Kendrick-Masse", kendrick.kendrick_mass(m, base, nominal)) + " / " +
            line("Kendrick-Defekt", round(kendrick.kendrick_defect(m, base, nominal), 12) or 0.0) for m in masses]


def c13_calc(v):
    from . import chem
    mol = chem.parse_smiles(v[0])
    rows = c13net.predict(mol, next((k for k, name in c13net.SOLVENTS.items() if name == v[1]), None))
    source = " / ".join(sorted({tr(r["source"]) for r in rows}))
    return [f"C{r['atom'] + 1} ({mol.atoms[r['atom']].h} H): " + (
        f"{r['shift']:.1f} ± {max(r['sd'], 0.1):.1f} ppm" if r["shift"] is not None
        else tr("keine Vorhersage")) for r in rows] + [tr("Quelle") + f": {source} (shiftpred, NMRShiftDB2, NMRexp)"]


@dataclass(frozen=True)
class Calculator:
    name: str
    fields: tuple
    calculate: object


# Feld: Beschriftung, Voreinstellung (oder Auswahlliste).
CALCULATORS = [
    Calculator("Einheiten", (("Eingabeeinheit", ("nm", "cm⁻¹", "eV", "ppm", "Hz", "2θ", "q")),
                             ("Wert", "500"), ("Messfrequenz (MHz)", "400"), ("Wellenlänge (Å)", "1.5406")), unit_calc),
    Calculator("Karplus", (("Richtung", ("Winkel → J", "J → Winkel")), ("Wert (° / Hz)", "60"),
                           ("A (Hz)", "7.76"), ("B (Hz)", "-1.10"), ("C (Hz)", "1.40")), karplus_calc),
    Calculator("ESI-Addukte", (("Richtung", ("Masse → m/z", "m/z → Masse")), ("Formel / Masse / m/z", "100")), esi_calc),
    Calculator("Chromatographie-Kennzahlen", (("Totzeit t₀", "1"), ("Retention t₁", "5"), ("Retention t₂", "6"),
              ("Basisbreite w₁", "0.2"), ("Basisbreite w₂", "0.3"), ("Breite vorn bei 5 %", "0.1"),
              ("Breite hinten bei 5 %", "0.15")), chrom_calc),
    Calculator("Randles–Ševčík", (("Elektronenzahl n", "1"), ("Fläche (cm²)", "0.1"), ("Konzentration (mol/cm³)", "1e-6"),
              ("D (cm²/s)", "1e-5"), ("Scanrate (V/s)", "0.1"), ("Temperatur (K)", "298.15"),
              ("Steigung (A/√(V/s))", "0.0001")), cv_calc),
    Calculator("Gitter / d(hkl)", (("a (Å)", "5"), ("b (Å)", "5"), ("c (Å)", "5"), ("α (°)", "90"),
              ("β (°)", "90"), ("γ (°)", "90"), ("h", "1"), ("k", "0"), ("l", "0"), ("λ (Å)", "1.5406")), lattice_calc),
    Calculator("DSC-Kinetik / Kristallinität", (("Heizraten (K/min, Leerzeichen)", "5 10 20"),
              ("Peaktemperaturen (K, Leerzeichen)", "420 430 440"), ("ΔH Schmelzen (J/g)", "50"),
              ("ΔH 100 % kristallin (J/g)", "100"), ("ΔH Kaltkristallisation (J/g)", "0"), ("Füllstoffanteil", "0")), kinetics_calc),
    Calculator("AB-System", (("Richtung", ("Parameter → Linien", "Linien → Parameter")),
              ("Mitte J Δν / vier Linien (Hz, Leerzeichen)", "100 10 20")), ab_calc),
    Calculator("Kendrick-Defekt", (("m/z (Leerzeichen)", "14.01565"), ("Basismasse (u)", "14.01565"),
              ("Nominalmasse", "14")), kendrick_calc),
    Calculator("¹³C-Vorhersage", (("SMILES", "CC(=O)OCC"),
              ("Lösungsmittel", ("unbekannt", *c13net.SOLVENTS.values()))), c13_calc),
]


class CalcDialog(QtWidgets.QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle(tr("Rechner"))
        self.resize(780, 530)
        self.menu = QtWidgets.QListWidget()
        self.menu.addItems([tr(c.name) for c in CALCULATORS])
        self.form = QtWidgets.QFormLayout()
        self.result = QtWidgets.QPlainTextEdit(readOnly=True)
        self.copy = QtWidgets.QPushButton(tr("Ergebnis kopieren"))
        self.copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self.result.toPlainText()))
        calculate = QtWidgets.QPushButton(tr("Berechnen"))
        calculate.clicked.connect(self.calculate)
        right = QtWidgets.QVBoxLayout()
        right.addLayout(self.form)
        right.addWidget(calculate)
        right.addWidget(self.result)
        right.addWidget(self.copy)
        layout = QtWidgets.QHBoxLayout(self)
        layout.addWidget(self.menu, 1)
        layout.addLayout(right, 3)
        self.fields = []
        self.menu.currentRowChanged.connect(self.select)
        self.menu.setCurrentRow(0)

    def select(self, index):
        while self.form.rowCount():
            self.form.removeRow(0)
        self.fields = []
        for label, default in CALCULATORS[index].fields:
            if isinstance(default, tuple):
                widget = KeyComboBox()
                for value in default:
                    widget.addItem(value, value)
            else:
                widget = QtWidgets.QLineEdit(default)
                widget.returnPressed.connect(self.calculate)
            self.form.addRow(tr(label), widget)
            self.fields.append(widget)
        self.calculate()

    def calculate(self):
        try:
            values = [w.currentData() if isinstance(w, QtWidgets.QComboBox) else w.text().strip() for w in self.fields]
            if any(not v for v in values):
                raise ValueError(tr("Bitte alle Felder ausfüllen."))
            output = CALCULATORS[self.menu.currentRow()].calculate(values)
        except (ValueError, KeyError, OverflowError, ZeroDivisionError) as error:
            self.result.setPlainText(tr("Eingabefehler: {error}").format(error=tr(str(error))))
        else:
            self.result.setPlainText("\n".join(output))
