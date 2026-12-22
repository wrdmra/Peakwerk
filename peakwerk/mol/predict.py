"""Eigenschaften aus der Struktur vorhersagen (M3): Gruppenbeiträge nach Joback und Reid für Siede- und Schmelzpunkt,
kritische Daten, Verdampfungsenthalpie und Bildungsgrößen; dazu Crippen-logP/-Molrefraktion, TPSA und H-Brücken (RDKit);
Aggregatzustand bei 25 °C. RDKit wird erst in predict() geladen (Startzeit).

Quelle der Gruppentabelle: Joback K. G., Reid R. C., Chem. Eng. Commun. 57 (1987) 233–243; Tabelle und Formeln mit der
Wiedergabe in Poling/Prausnitz/O'Connell, The Properties of Gases and Liquids (5. Aufl., Tab. 2-2/C-1) und der
Tabelle der englischen Wikipedia („Joback method“, Abruf 20.12.2026) abgeglichen; Rechenbeispiele siehe Tests."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field

# Siedepunkt-Verfahren, das als „tb“ übernommen wird: "joback" oder "stein_brown" (Entscheidung nach der Validierung)
# Validierung 20.12.2026 (226 Stoffe, PubChem-Messwerte): Stein-Brown MAE 16,8 K, Joback 17,7 K (docs/VALIDIERUNG.md)
BOILING_METHOD = "stein_brown"
# mittlerer absoluter Fehler aus derselben Validierung (K); Band des Aggregatzustands = BAND_FACTOR · MAE
MAE_TB = 17.0
MAE_TM = 30.0
BAND_FACTOR = 2.0
T_ROOM_C = 25.0

# Spalten: Tc, Pc, Vc, Tb, Tm, Hform, Gform, Hvap; None = in der Tabelle „n. a.“
_COLS = ("tc", "pc", "vc", "tb", "tm", "hf", "gf", "hvap")
GROUPS: dict[str, tuple] = {
    # Kettengruppen
    "-CH3": (0.0141, -0.0012, 65, 23.58, -5.10, -76.45, -43.96, 2.373),
    "-CH2-": (0.0189, 0.0000, 56, 22.88, 11.27, -20.64, 8.42, 2.226),
    ">CH-": (0.0164, 0.0020, 41, 21.74, 12.64, 29.89, 58.36, 1.691),
    ">C<": (0.0067, 0.0043, 27, 18.25, 46.43, 82.23, 116.02, 0.636),
    "=CH2": (0.0113, -0.0028, 56, 18.18, -4.32, -9.630, 3.77, 1.724),
    "=CH-": (0.0129, -0.0006, 46, 24.96, 8.73, 37.97, 48.53, 2.205),
    "=C<": (0.0117, 0.0011, 38, 24.14, 11.14, 83.99, 92.36, 2.138),
    "=C=": (0.0026, 0.0028, 36, 26.15, 17.78, 142.14, 136.70, 2.661),
    "≡CH": (0.0027, -0.0008, 46, 9.20, -11.18, 79.30, 77.71, 1.155),
    "≡C-": (0.0020, 0.0016, 37, 27.38, 64.32, 115.51, 109.82, 3.302),
    # Ringgruppen (aromatisch wie nichtaromatisch)
    "-CH2- (Ring)": (0.0100, 0.0025, 48, 27.15, 7.75, -26.80, -3.68, 2.398),
    ">CH- (Ring)": (0.0122, 0.0004, 38, 21.78, 19.88, 8.67, 40.99, 1.942),
    ">C< (Ring)": (0.0042, 0.0061, 27, 21.32, 60.15, 79.72, 87.88, 0.644),
    "=CH- (Ring)": (0.0082, 0.0011, 41, 26.73, 8.13, 2.09, 11.30, 2.544),
    "=C< (Ring)": (0.0143, 0.0008, 32, 31.01, 37.02, 46.43, 54.05, 3.059),
    # Halogene
    "-F": (0.0111, -0.0057, 27, -0.03, -15.78, -251.92, -247.19, -0.670),
    "-Cl": (0.0105, -0.0049, 58, 38.13, 13.55, -71.55, -64.31, 4.532),
    "-Br": (0.0133, 0.0057, 71, 66.86, 43.43, -29.48, -38.06, 6.582),
    "-I": (0.0068, -0.0034, 97, 93.84, 41.69, 21.06, 5.74, 9.520),
    # Sauerstoff
    "-OH (Alkohol)": (0.0741, 0.0112, 28, 92.88, 44.45, -208.04, -189.20, 16.826),
    "-OH (Phenol)": (0.0240, 0.0184, -25, 76.34, 82.83, -221.65, -197.37, 12.499),
    "-O- (Kette)": (0.0168, 0.0015, 18, 22.42, 22.23, -132.22, -105.00, 2.410),
    "-O- (Ring)": (0.0098, 0.0048, 13, 31.22, 23.05, -138.16, -98.22, 4.682),
    ">C=O (Kette)": (0.0380, 0.0031, 62, 76.75, 61.20, -133.22, -120.50, 8.972),
    ">C=O (Ring)": (0.0284, 0.0028, 55, 94.97, 75.97, -164.50, -126.27, 6.645),
    "O=CH- (Aldehyd)": (0.0379, 0.0030, 82, 72.24, 36.90, -162.03, -143.48, 9.093),
    "-COOH (Säure)": (0.0791, 0.0077, 89, 169.09, 155.50, -426.72, -387.87, 19.537),
    "-COO- (Ester)": (0.0481, 0.0005, 82, 81.10, 53.60, -337.92, -301.95, 9.633),
    "=O (sonstige)": (0.0143, 0.0101, 36, -10.50, 2.08, -247.61, -250.83, 5.909),
    # Stickstoff
    "-NH2": (0.0243, 0.0109, 38, 73.23, 66.89, -22.02, 14.07, 10.788),
    ">NH (Kette)": (0.0295, 0.0077, 35, 50.17, 52.66, 53.47, 89.39, 6.436),
    ">NH (Ring)": (0.0130, 0.0114, 29, 52.82, 101.51, 31.65, 75.61, 6.930),
    ">N- (Kette)": (0.0169, 0.0074, 9, 11.74, 48.84, 123.34, 163.16, 1.896),
    "-N= (Kette)": (0.0255, -0.0099, None, 74.60, None, 23.61, None, None),
    "-N= (Ring)": (0.0085, 0.0076, 34, 57.55, 68.40, 55.52, 79.93, 6.528),
    "=NH": (None, None, None, 83.08, 68.91, 93.70, 119.66, 12.169),
    "-CN": (0.0496, -0.0101, 91, 125.66, 59.89, 88.43, 89.22, 12.851),
    "-NO2": (0.0437, 0.0064, 91, 152.54, 127.24, -66.57, -16.83, 16.738),
    # Schwefel
    "-SH": (0.0031, 0.0084, 63, 63.56, 20.09, -17.33, -22.99, 6.884),
    "-S- (Kette)": (0.0119, 0.0049, 54, 68.78, 34.40, 41.87, 33.12, 6.817),
    "-S- (Ring)": (0.0019, 0.0051, 38, 52.10, 79.93, 39.10, 27.76, 5.984),
}

# (Gruppe, SMARTS), Reihenfolge = Vorrang. Jedes Muster enthält nur die Atome der Gruppe; ein Atom gehört genau einer Gruppe.
_NO_CO = "!$([#6]=[O,S])"  # sp2-Kohlenstoff mit C=O/C=S gehört nicht zu den =C-Gruppen
_NOT_HET = "!$([#7]~[!#6])"  # Stickstoff nur an Kohlenstoff
_PATTERNS: list[tuple[str, str]] = [
    ("-NO2", "[#7X3+](=[OX1])[OX1-]"),
    ("-NO2", "[#7X3+0](=[OX1])=[OX1]"),
    ("-CN", "[CX2+0]#[NX1+0]"),
    ("-COOH (Säure)", "[CX3H0+0](=[OX1])[OX2H1]"),
    ("-COO- (Ester)", "[CX3H0+0](=[OX1])[OX2H0+0;$(O([#6])[#6])]"),
    ("O=CH- (Aldehyd)", "[CX3H1+0]=[OX1]"),
    (">C=O (Ring)", "[#6X3H0+0;R]=[OX1]"),
    (">C=O (Kette)", "[#6X3H0+0;!R]=[OX1]"),
    ("=O (sonstige)", "[OX1+0;$(O=*)]"),
    ("-OH (Phenol)", "[OX2H1+0;$(O[c])]"),
    ("-OH (Alkohol)", "[OX2H1+0;$(O[#6]);!$(O[c])]"),
    ("-O- (Ring)", "[#8X2H0+0;R;$([#8]([#6])[#6])]"),
    ("-O- (Kette)", "[OX2H0+0;!R;$(O([#6])[#6])]"),
    ("-F", "[F;X1+0;$(F[#6])]"),
    ("-Cl", "[Cl;X1+0;$(Cl[#6])]"),
    ("-Br", "[Br;X1+0;$(Br[#6])]"),
    ("-I", "[I;X1+0;$(I[#6])]"),
    ("-NH2", f"[#7X3H2+0;{_NOT_HET}]"),
    (">NH (Ring)", f"[#7X3H1+0;R;{_NOT_HET}]"),
    (">NH (Kette)", f"[#7X3H1+0;!R;{_NOT_HET}]"),
    (">N- (Kette)", f"[#7X3H0+0;!R;{_NOT_HET}]"),
    ("=NH", "[#7X2H1+0;!R;!$([#7]~[!#6;!#7])]"),
    ("-N= (Ring)", "[#7X2H0+0;R;!$([#7]~[!#6;!#7])]"),
    ("-N= (Kette)", "[#7X2H0+0;!R;!$([#7]~[!#6;!#7])]"),
    ("-SH", "[#16X2H1+0;$([#16][#6])]"),
    ("-S- (Ring)", "[#16X2H0+0;R;$([#16]([#6])[#6])]"),
    ("-S- (Kette)", "[#16X2H0+0;!R;$([#16]([#6])[#6])]"),
    ("-CH3", "[CX4H3+0]"),
    ("-CH2- (Ring)", "[CX4H2+0;R]"),
    ("-CH2-", "[CX4H2+0;!R]"),
    (">CH- (Ring)", "[CX4H1+0;R]"),
    (">CH-", "[CX4H1+0;!R]"),
    (">C< (Ring)", "[CX4H0+0;R]"),
    (">C<", "[CX4H0+0;!R]"),
    ("=CH2", f"[CX3H2+0;{_NO_CO}]"),
    ("=CH- (Ring)", f"[#6X3H1+0;R;{_NO_CO}]"),
    ("=CH-", f"[#6X3H1+0;!R;{_NO_CO}]"),
    ("=C< (Ring)", f"[#6X3H0+0;R;{_NO_CO}]"),
    ("=C<", f"[#6X3H0+0;!R;{_NO_CO}]"),
    ("=C=", "[CX2H0+0;$(C(=*)=*)]"),
    ("≡CH", "[CX2H1+0]"),
    ("≡C-", "[CX2H0+0;$(C#*)]"),
]
_NONMETALS = {1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 32, 33, 34, 35, 36, 52, 53, 54, 85}
_compiled = None


def stein_brown(tb: float) -> float:
    """Korrektur des Siedepunkts nach Stein und Brown (1994), K. Shortcut: im Original für deren eigenes Gruppenschema
    angepasst, hier auf die Joback-Summe angewendet; Güte nach Validierung entscheiden (BOILING_METHOD)."""
    if tb <= 700:
        return tb - 94.84 + 0.5577 * tb - 0.0007705 * tb * tb
    return tb + 282.7 - 0.5209 * tb


@dataclass
class Prediction:
    ok: bool  # Gruppenwerte im Gültigkeitsbereich (alle Atome zugeordnet, ein Fragment, keine Metalle/Polymere)
    reasons: list[str] = field(default_factory=list)  # Gründe, warum ok falsch ist (und Hinweise zu fehlenden Werten)
    groups: dict[str, int] = field(default_factory=dict)
    unassigned: list[str] = field(default_factory=list)  # z. B. „P 5“ (Element, Atomnummer ab 1)
    tb_joback: float | None = None  # K
    tb_stein_brown: float | None = None  # K
    tb: float | None = None  # K, nach BOILING_METHOD
    tm: float | None = None  # K
    tc: float | None = None  # K
    pc: float | None = None  # bar
    vc: float | None = None  # cm³/mol
    hvap: float | None = None  # kJ/mol bei Tb
    hf: float | None = None  # kJ/mol, ideales Gas, 298 K
    gf: float | None = None  # kJ/mol
    tb_c: float | None = None  # °C
    tm_c: float | None = None  # °C
    zustand: str = "unsicher"  # bei 25 °C/1 bar aus der Vorhersage
    logp: float | None = None
    mr: float | None = None
    tpsa: float | None = None
    hbd: int | None = None
    hba: int | None = None
    boiling_method: str = ""

    def to_dict(self) -> dict:
        return asdict(self)


def _patterns():
    global _compiled
    if _compiled is None:
        from rdkit import Chem

        _compiled = [(g, Chem.MolFromSmarts(s)) for g, s in _PATTERNS]
        assert all(p is not None for _, p in _compiled)
    return _compiled


def assign_groups(mol) -> tuple[dict[str, int], list[int]]:
    """Joback-Gruppen eines RDKit-Moleküls: ({Gruppe: Anzahl}, Indizes der Schweratome ohne Gruppe, ab 0)."""
    claimed: set[int] = set()
    counts: dict[str, int] = {}
    for name, patt in _patterns():
        for match in mol.GetSubstructMatches(patt):
            if claimed.intersection(match):
                continue
            claimed.update(match)
            counts[name] = counts.get(name, 0) + 1
    rest = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in claimed and a.GetAtomicNum() > 1]
    return counts, rest


def _sum(counts: dict[str, int], col: str) -> float | None:
    i = _COLS.index(col)
    total = 0.0
    for g, n in counts.items():
        v = GROUPS[g][i]
        if v is None:
            return None
        total += n * v
    return total


def band(mae: float) -> float:
    """Halbbreite des Unsicherheitsbands (K) für einen Mittelwertfehler."""
    return BAND_FACTOR * mae


def state(tm_c: float | None, tb_c: float | None, tm_band: float | None = None, tb_band: float | None = None) -> str:
    """Aggregatzustand bei 25 °C/1 bar: „fest“, „flüssig“, „gasförmig“ oder „unsicher“.

    tm_c/tb_c in °C. Das Band ist die Halbbreite in K; None oder 0 = gemessener Wert (genau). Liegt 25 °C im Band
    (oder fehlt ein nötiger Wert), ist das Ergebnis „unsicher“."""
    tm_b, tb_b = tm_band or 0.0, tb_band or 0.0
    if tm_c is not None and tm_c - tm_b > T_ROOM_C:
        return "fest"
    if tb_c is not None and tb_c + tb_b < T_ROOM_C:
        return "gasförmig"
    if tm_c is not None and tb_c is not None and tm_c + tm_b < T_ROOM_C < tb_c - tb_b:
        return "flüssig"
    return "unsicher"


def predict(m) -> Prediction:
    """Vorhersage für ein core.Molecule (Gruppenbeiträge und RDKit-Kennwerte)."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    from . import core

    mol = core.mol(m)
    if mol is None:
        raise ValueError("Molekül nicht lesbar.")
    reasons: list[str] = []
    if len(Chem.GetMolFrags(mol)) > 1:
        reasons.append("Salz oder mehrere Fragmente")
    atomic = {a.GetAtomicNum() for a in mol.GetAtoms()}
    if 0 in atomic:
        reasons.append("Polymer oder Platzhalter (Sternatom)")
    metals = sorted({Chem.GetPeriodicTable().GetElementSymbol(z) for z in atomic if z > 0 and z not in _NONMETALS})
    if metals:
        reasons.append("Metall: " + ", ".join(metals))
    groups, rest = assign_groups(mol)
    unassigned = [f"{mol.GetAtomWithIdx(i).GetSymbol()} {i + 1}" for i in rest]
    if unassigned:
        reasons.append("Atome ohne Gruppenbeitrag: " + ", ".join(unassigned))

    logp, mr = rdMolDescriptors.CalcCrippenDescriptors(mol)
    p = Prediction(ok=not reasons, reasons=reasons, groups=groups, unassigned=unassigned,
                   logp=round(logp, 3), mr=round(mr, 3), tpsa=round(rdMolDescriptors.CalcTPSA(mol), 2),
                   hbd=rdMolDescriptors.CalcNumHBD(mol), hba=rdMolDescriptors.CalcNumHBA(mol),
                   boiling_method=BOILING_METHOD)
    if not p.ok:
        return p

    def val(col, const, nd):
        s = _sum(groups, col)
        if s is None:
            p.reasons.append(f"{col.upper()} nicht berechenbar (Gruppe ohne Tabellenwert)")
            return None
        return round(const + s, nd)

    p.tb_joback = val("tb", 198.2, 2)
    p.tm = val("tm", 122.5, 2)
    p.vc = val("vc", 17.5, 1)
    p.hf = val("hf", 68.29, 2)
    p.gf = val("gf", 53.88, 2)
    p.hvap = val("hvap", 15.30, 3)
    if p.tb_joback is not None:
        p.tb_stein_brown = round(stein_brown(p.tb_joback), 2)
        p.tb = p.tb_stein_brown if BOILING_METHOD == "stein_brown" else p.tb_joback
        p.tb_c = round(p.tb - 273.15, 2)
        tc_sum = _sum(groups, "tc")  # Tc braucht den Joback-Siedepunkt (so angepasst)
        if tc_sum is not None:
            p.tc = round(p.tb_joback / (0.584 + 0.965 * tc_sum - tc_sum**2), 2)
    pc_sum = _sum(groups, "pc")
    if pc_sum is not None:
        n_atoms = Chem.AddHs(mol).GetNumAtoms()
        p.pc = round((0.113 + 0.0032 * n_atoms - pc_sum) ** -2, 3)
    if p.tm is not None:
        p.tm_c = round(p.tm - 273.15, 2)
    if p.tm is not None and p.tb is not None and p.tm >= p.tb:
        # viele OH-/COOH-Gruppen (Epicatechin, Citronensäure): die lineare Summe läuft davon, auch Tb, Tc … sind wertlos
        return Prediction(ok=False, reasons=["berechneter Schmelzpunkt über dem Siedepunkt"], groups=groups,
                          logp=p.logp, mr=p.mr, tpsa=p.tpsa, hbd=p.hbd, hba=p.hba, boiling_method=BOILING_METHOD)
    p.zustand = state(p.tm_c, p.tb_c, band(MAE_TM), band(MAE_TB))
    return p
