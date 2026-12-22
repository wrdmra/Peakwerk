"""Functional groups from 1H and 13C peak lists, without 2D spectra.

A 1H multiplet gives the number of protons (integral), the number of neighbouring
protons (n+1 rule) and coupling constants; two multiplets with the same J are
neighbours. Combined with the 13C shifts (and DEPT, when given) this identifies the
common building blocks: ethyl, isopropyl, tert-butyl, methyl types, aldehyde, acid,
n-alkyl chains, CH2-CH2 bridges, AB/ABX systems of diastereotopic CH2, the
substitution pattern of a benzene ring (from the ortho couplings of each proton),
pyridine, furan, thiophene and pyrrole/indole rings and the geometry of a double bond. The
connection between the blocks stays open; that needs HMBC (``ailsa case``).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from ailsa.case.model import dbe, parse_formula

NEIGHBOURS = {"s": 0, "d": 1, "t": 2, "q": 3, "p": 4, "quint": 4, "sext": 5, "sept": 6, "hept": 6}
MULT_H = {"C": 0, "CH": 1, "CH2": 2, "CH3": 3}
# sorted ortho-neighbour counts of the ring protons -> benzene substitution pattern
BENZENE = {
    (1, 1, 2, 2, 2): "monosubstituted benzene (C6H5)",
    (1, 1, 2, 2): "1,2-disubstituted (ortho) benzene",
    (0, 1, 1, 2): "1,3-disubstituted (meta) benzene",
    (1, 1, 1, 1): "1,4-disubstituted (para) benzene (AA'BB')",
    (1, 1, 2): "1,2,3-trisubstituted benzene",
    (0, 1, 1): "1,2,4-trisubstituted benzene",
    (0, 0, 0): "1,3,5-trisubstituted benzene",
    (1, 1): "1,2,3,4-tetrasubstituted benzene (or two ortho H of a larger ring)",
    (0, 0): "1,2,4,5- or 1,2,3,5-tetrasubstituted benzene",
}


@dataclass
class HPeak:
    shift: float
    n: float | None = None  # integral in protons
    mult: str = ""  # s, d, t, q, dd, m, br s, ...
    j: list[float] = field(default_factory=list)

    @property
    def broad(self) -> bool:
        return self.mult.replace(" ", "").startswith(("br", "bs"))

    def about(self, n: float) -> bool:
        return self.n is not None and abs(self.n - n) <= 0.25 * n + 0.15

    def label(self) -> str:
        n = f" {self.n:g}H" if self.n is not None else ""
        j = f" J={'/'.join(f'{x:g}' for x in self.j)}" if self.j else ""
        return f"{self.shift:.2f}{n} {self.mult}{j}".strip()


@dataclass
class CPeak:
    shift: float
    h: int | None = None  # from DEPT; None when unknown
    allowed: tuple[int, ...] | None = None  # H counts left open by DEPT/APT (e.g. CH or CH3)

    def label(self) -> str:
        mult = {0: "C", 1: "CH", 2: "CH2", 3: "CH3"}.get(self.h, "") if self.h is not None else ""
        return f"{self.shift:.1f}{' ' + mult if mult else ''}"


@dataclass
class Group:
    name: str
    confidence: str  # certain | likely | possible
    evidence: list[str]
    h: list[int] = field(default_factory=list)
    c: list[int] = field(default_factory=list)
    dbe: int = 0  # rings plus pi bonds the group accounts for
    # Constraints for a structure search, set only for "certain" groups:
    # 13C peak index -> (hydrogens, carbons the line stands for)
    pins: dict[int, tuple[int, int]] = field(default_factory=dict)
    # bonds between 13C peak indices, or to a heteroatom named "O:<key>" (same key, same atom)
    bonds: list[tuple[int | str, int | str]] = field(default_factory=list)

    def to_dict(self, hs: list[HPeak], cs: list[CPeak]) -> dict[str, object]:
        return {
            "group": self.name,
            "confidence": self.confidence,
            "evidence": self.evidence,
            "h1": [hs[i].label() for i in self.h],
            "c13": [cs[i].label() for i in self.c],
            "dbe": self.dbe,
        }


def parse_h1(text: str) -> list[HPeak]:
    """``ppm[:protons][:mult][:J/J]`` per peak, peaks separated by commas.

    Example: ``"7.98:2:d:8.6, 4.36:2:q:7.1, 1.38:3:t:7.1"``.
    """
    peaks = []
    for token in (t.strip() for t in text.split(",")):
        if not token:
            continue
        parts = [p.strip() for p in token.split(":")]
        try:
            peak = HPeak(shift=float(parts[0]))
            if len(parts) > 1 and parts[1]:
                peak.n = float(parts[1])
            if len(parts) > 2:
                peak.mult = parts[2].lower()
            if len(parts) > 3 and parts[3]:
                peak.j = [float(x) for x in parts[3].split("/") if x]
        except ValueError as err:
            raise ValueError(f"cannot read 1H peak {token!r}; use ppm:protons:mult:J/J") from err
        peaks.append(peak)
    return peaks


def parse_c13(text: str) -> list[CPeak]:
    """``ppm[:C|CH|CH2|CH3]`` per peak, peaks separated by commas."""
    peaks = []
    for token in (t.strip() for t in text.split(",")):
        if not token:
            continue
        shift, _, mult = token.partition(":")
        mult = mult.strip().upper()
        if mult and mult not in MULT_H:
            raise ValueError(f"cannot read 13C peak {token!r}; multiplicity C, CH, CH2 or CH3")
        try:
            peaks.append(CPeak(shift=float(shift), h=MULT_H[mult] if mult else None))
        except ValueError as err:
            raise ValueError(f"cannot read 13C peak {token!r}") from err
    return peaks


def coupled_pairs(hs: list[HPeak], tol: float = 0.4) -> list[tuple[int, int, float]]:
    """Pairs of multiplets that share a coupling constant (J >= 2 Hz)."""
    pairs = []
    for a in range(len(hs)):
        for b in range(a + 1, len(hs)):
            shared = [
                x for x in hs[a].j if x >= 2 and any(abs(x - y) <= tol + 1e-9 for y in hs[b].j)
            ]
            if shared:
                pairs.append((a, b, max(shared)))
    return pairs


class _Finder:
    def __init__(self, hs: list[HPeak], cs: list[CPeak], counts: dict[str, int]) -> None:
        self.hs, self.cs, self.counts = hs, cs, counts
        self.pairs = coupled_pairs(hs)
        self.groups: list[Group] = []

    # --------------------------------------------------------------- helpers
    def carbon(self, lo: float, hi: float, h: int | None = None) -> int | None:
        """The 13C peak in [lo, hi] compatible with ``h`` protons.

        Peaks no other group uses come first (a line can still stand for two
        equivalent carbons), then the one nearest the middle of the range.
        """
        used = {c for g in self.groups for c in g.c}
        fits = [
            i
            for i, c in enumerate(self.cs)
            if lo <= c.shift <= hi and (h is None or c.h is None or c.h == h)
        ]
        mid = (lo + hi) / 2
        return min(fits, key=lambda i: (i in used, abs(self.cs[i].shift - mid)), default=None)

    def partner(
        self, i: int, mult: str, n: float, lo: float, hi: float
    ) -> tuple[int, float] | None:
        for a, b, j in self.pairs:
            k = b if a == i else a if b == i else None
            if k is None:
                continue
            p = self.hs[k]
            if p.mult.startswith(mult) and p.about(n) and lo <= p.shift <= hi:
                return k, j
        return None

    def add(
        self,
        name: str,
        ev: list[str],
        h: list[int],
        c: list[int | None],
        strong: bool,
        dbe: int = 0,
    ) -> None:
        found = [x for x in c if x is not None]
        conf = (
            "certain"
            if strong and len(found) == len(c)
            else "likely"
            if strong or found
            else "possible"
        )
        self.groups.append(Group(name, conf, ev, h, found, dbe))

    def carbonyl(self, lo: float, hi: float) -> int | None:
        return self.carbon(lo, hi, 0)

    def constrain(
        self,
        pins: list[tuple[int | None, int, int]],
        bonds: list[tuple[int | str | None, int | str | None]] = (),  # type: ignore[assignment]
    ) -> None:
        """Pins (peak, hydrogens, carbons) and bonds for the last group, if it is certain.

        ``"O"`` in a bond stands for one oxygen of this group (the same one each time).
        """
        g = self.groups[-1]
        if g.confidence != "certain":
            return
        flat = [x for b in bonds for x in b] + [i for i, _, _ in pins]
        if any(x is None for x in flat):
            return
        key = f"O:{len(self.groups)}"
        g.pins = {i: (h, n) for i, h, n in pins if i is not None}
        g.bonds = [
            (key if a == "O" else a, key if b == "O" else b)  # type: ignore[misc]
            for a, b in bonds
        ]

    # ----------------------------------------------------------------- rules
    def alkyl(self) -> None:
        for i, p in enumerate(self.hs):
            if p.mult == "t" and p.about(3) and 0.7 <= p.shift <= 1.6:
                q = self.partner(i, "q", 2, 1.9, 4.6)
                if q:
                    k, j = q
                    s = self.hs[k].shift
                    if s >= 3.9:
                        ester = self.carbonyl(160, 180)
                        name = (
                            "ethyl ester (CO-O-CH2CH3)"
                            if ester is not None
                            else "ethoxy (O-CH2CH3)"
                        )
                        c = [self.carbon(58, 67, 2)] + ([ester] if ester is not None else [])
                    elif s >= 3.0 and (
                        self.carbon(35, 50, 2) is not None or self.carbon(20, 37, 2) is None
                    ):
                        name, c = "N-ethyl or ethyl ether (X-CH2CH3)", [self.carbon(35, 50, 2)]
                    else:
                        name, c = (
                            "ethyl on C (C-CH2CH3; aryl, C=O or alkyl)",
                            [self.carbon(20, 37, 2)],
                        )
                    ch2 = c[0]
                    ch3 = self.carbon(7, 17, 3)
                    c.append(ch3)
                    self.add(
                        name,
                        [f"t 3H / q 2H share J={j:g} Hz"],
                        [i, k],
                        c,
                        strong=True,
                        dbe=int("ester" in name),
                    )
                    bonds: list[tuple[int | str | None, int | str | None]] = [(ch2, ch3)]
                    if s >= 3.9:
                        bonds.append((ch2, "O"))
                        if len(c) == 3:
                            bonds.append((c[1], "O"))
                    self.constrain([(ch2, 2, 1), (ch3, 3, 1)], bonds)
            if p.mult == "d" and p.about(6) and 0.8 <= p.shift <= 1.5:
                sep = self.partner(i, "sept", 1, 1.7, 5.3) or self.partner(i, "m", 1, 1.7, 5.3)
                if sep:
                    k, j = sep
                    s = self.hs[k].shift
                    ester = None
                    if s >= 4.7:
                        ester = self.carbonyl(160, 180)
                        kind = (
                            "ester (CO-O-CH(CH3)2)" if ester is not None else "ether (O-CH(CH3)2)"
                        )
                        name, c = f"isopropyl {kind}", [self.carbon(66, 72, 1)]
                        c += [ester] if ester is not None else []
                    else:
                        name, c = "isopropyl on C (C-CH(CH3)2)", [self.carbon(24, 36, 1)]
                    ch, me = c[0], self.carbon(18, 24, 3)
                    c.append(me)
                    self.add(
                        name,
                        [f"d 6H / {self.hs[k].mult} 1H share J={j:g} Hz"],
                        [i, k],
                        c,
                        True,
                        dbe=int(ester is not None),
                    )
                    bonds = [(ch, me)]
                    if s >= 4.7:
                        bonds.append((ch, "O"))
                        if ester is not None:
                            bonds.append((ester, "O"))
                    self.constrain([(ch, 1, 1), (me, 3, 2)], bonds)
                elif not self.partner(i, "", 1, 0, 9):
                    methine = [
                        k
                        for k, x in enumerate(self.hs)
                        if x.about(1)
                        and x.mult.startswith(("m", "n", "sept"))
                        and 1.5 <= x.shift <= 2.3
                    ]
                    if methine:
                        methylene = [
                            k
                            for k, x in enumerate(self.hs)
                            if x.about(2) and x.mult in ("d", "m") and 1.0 <= x.shift <= 2.8
                        ]
                        ev = ["d 6H at 0.8-1.0 with a 1H multiplet at 1.5-2.3"]
                        me, mid = self.carbon(22, 23, 3), self.carbon(24, 31, 1)
                        self.add(
                            "isobutyl (CH2-CH(CH3)2)",
                            ev,
                            [i, methine[0], *methylene[:1]],
                            [me, mid],
                            strong=bool(methylene),
                        )
                        self.constrain([(me, 3, 2), (mid, 1, 1)], [(mid, me)])
                    else:
                        self.add(
                            "gem-dimethyl next to CH (CH(CH3)2), partner not resolved",
                            ["d 6H"],
                            [i],
                            [self.carbon(18, 24, 3)],
                            strong=False,
                        )
            if p.mult == "s" and p.about(9) and 0.8 <= p.shift <= 1.6:
                oxy = self.carbon(78, 84, 0)
                if oxy is not None:
                    boc = self.carbonyl(152, 157)
                    name = (
                        "Boc (O-C(CH3)3 on carbamate)"
                        if boc is not None
                        else "tert-butoxy (O-C(CH3)3)"
                    )
                    c = [self.carbon(27, 29.5, 3), oxy]
                else:
                    name, c = (
                        "tert-butyl (C(CH3)3)",
                        [self.carbon(28, 32.5, 3), self.carbon(30, 36, 0)],
                    )
                self.add(name, ["s 9H"], [i], c, strong=True)
                tb_bonds: list[tuple[int | str | None, int | str | None]] = [(c[1], c[0])]
                if oxy is not None:
                    tb_bonds.append((oxy, "O"))
                self.constrain([(c[0], 3, 3), (c[1], 0, 1)], tb_bonds)
            if p.mult == "s" and p.about(6) and 0.8 <= p.shift <= 1.8:
                self.add(
                    "gem-dimethyl on a quaternary carbon (C(CH3)2)",
                    ["s 6H"],
                    [i],
                    [self.carbon(18, 32, 3)],
                    strong=False,
                )
        # after ethyl/isopropyl, so a methyl doublet of those is not taken twice
        for i, p in enumerate(self.hs):
            if p.mult == "d" and p.about(3) and 0.8 <= p.shift <= 1.8:
                q = self.partner(i, "q", 1, 1.5, 6.0) or self.partner(i, "m", 1, 1.5, 6.0)
                if q:
                    k, j = q
                    s = self.hs[k].shift
                    oxy, alk = self.carbon(60, 82, 1), self.carbon(25, 50, 1)
                    # the 13C shift decides O against C; Ar-CH(CH3)-C=O also has H near 3.7
                    if s >= 3.4 and (oxy is not None or alk is None):
                        name, c = "CH3-CH-O (e.g. CH(OH)CH3, CH(OR)CH3)", [oxy]
                    elif s >= 3.4:
                        name, c = "CH3-CH between aryl and C=O or N (e.g. Ar-CH(CH3)-COOH)", [alk]
                    else:
                        name, c = "CH3-CH on C (e.g. Ar-CH(CH3)-, CH(CH3)-C=O)", [alk]
                    me = self.carbon(10, 27, 3)
                    c.append(me)
                    self.add(
                        name, [f"d 3H / {self.hs[k].mult} 1H share J={j:g} Hz"], [i, k], c, True
                    )
                    self.constrain([(c[0], 1, 1), (me, 3, 1)], [(c[0], me)])

    def methyl_singlets(self) -> None:
        aromatic = self.carbon(110, 160) is not None
        for i, p in enumerate(self.hs):
            if p.mult != "s" or not p.about(3):
                continue
            s = p.shift
            if 3.55 <= s <= 3.95 and self.carbon(50.5, 53.5, 3) is not None:
                me, co = self.carbon(50.5, 53.5, 3), self.carbonyl(165, 178)
                self.add(
                    "methyl ester (CO-OCH3)",
                    ["s 3H at 3.6-3.9, 13C 51-53"],
                    [i],
                    [me, co],
                    strong=True,
                    dbe=1,
                )
                self.constrain([(me, 3, 1)], [(me, "O"), (co, "O")])
            elif 3.7 <= s <= 4.05 and aromatic and self.carbon(54.5, 57, 3) is not None:
                me = self.carbon(54.5, 57, 3)
                self.add(
                    "aryl methyl ether (Ar-OCH3)",
                    ["s 3H at 3.7-4.0, 13C 55-56"],
                    [i],
                    [me, self.carbon(150, 165, 0)],
                    strong=True,
                )
                self.constrain([(me, 3, 1)], [(me, "O")])
            elif 3.2 <= s <= 3.5 and self.carbon(56, 60, 3) is not None:
                me = self.carbon(56, 60, 3)
                self.add(
                    "alkyl methyl ether (C-OCH3)",
                    ["s 3H at 3.2-3.5, 13C 56-60"],
                    [i],
                    [me],
                    strong=True,
                )
                self.constrain([(me, 3, 1)], [(me, "O")])
            elif 1.95 <= s <= 2.2 and self.carbonyl(168, 172.5) is not None:
                n = self.counts.get("N", 0)
                name = "acetyl on O or N (OAc / NHAc)" if n else "acetate (O-CO-CH3)"
                me, co = self.carbon(20, 24.5, 3), self.carbonyl(168, 172.5)
                self.add(
                    name,
                    ["s 3H at 2.0-2.2, C=O 168-172"],
                    [i],
                    [me, co],
                    strong=True,
                    dbe=1,
                )
                self.constrain([(me, 3, 1)], [(me, co)])
            elif 2.05 <= s <= 2.8 and self.carbonyl(185, 212) is not None:
                me, co = self.carbon(25, 32, 3), self.carbonyl(185, 212)
                self.add(
                    "methyl ketone (CO-CH3)",
                    ["s 3H at 2.1-2.7, C=O 185-212 (conjugated from 185)"],
                    [i],
                    [me, co],
                    strong=True,
                    dbe=1,
                )
                self.constrain([(me, 3, 1)], [(me, co)])
            elif 2.2 <= s <= 2.5 and aromatic:
                self.add(
                    "aryl methyl (Ar-CH3)",
                    ["s 3H at 2.2-2.5 with aromatic carbons"],
                    [i],
                    [self.carbon(19, 22.5, 3)],
                    strong=False,
                )
            elif 2.7 <= s <= 3.2 and self.counts.get("N"):
                self.add(
                    "N-methyl (N-CH3)",
                    ["s 3H at 2.7-3.2, N in formula"],
                    [i],
                    [self.carbon(25, 45, 3)],
                    strong=False,
                )
            elif 1.5 <= s <= 2.0:
                self.add(
                    "methyl on C=C or quaternary C (vinyl/allyl CH3)",
                    ["s 3H at 1.5-2.0"],
                    [i],
                    [self.carbon(15, 27, 3)],
                    strong=False,
                )

    def carbonyl_protons(self) -> None:
        for i, p in enumerate(self.hs):
            if 9.3 <= p.shift <= 10.6 and (p.n is None or p.about(1)) and not p.broad:
                c = self.carbon(188, 206, 1)
                self.add(
                    "aldehyde (CHO)", ["1H at 9.3-10.6"], [i], [c], strong=c is not None, dbe=1
                )
                self.constrain([(c, 1, 1)])
            elif 10.0 <= p.shift <= 13.8 and (p.broad or p.mult in ("s", "")):
                c = self.carbonyl(168, 185)
                if c is not None and c in {x for g in self.groups for x in g.c}:
                    c = None  # that C=O is an ester's: an OH H-bonded to it (salicylate)
                aryl_o = self.carbon(155, 164.5, 0)
                if not p.broad and 10.0 <= p.shift <= 12.5 and aryl_o is not None:
                    c = None  # sharp, with an aryl C-O carbon: a chelated phenol OH
                name = (
                    "carboxylic acid (COOH)"
                    if c is not None
                    else "acidic OH/NH (COOH, phenol H-bonded, NH)"
                )
                self.add(
                    name,
                    ["exchangeable 1H at 10-13.8"],
                    [i],
                    [c],
                    strong=c is not None,
                    dbe=int(c is not None),
                )
            elif p.broad and p.shift < 10.0 and (self.counts.get("O") or self.counts.get("N")):
                kind = "OH or NH" if self.counts.get("N") else "OH"
                where = " (phenol or amide NH range)" if p.shift >= 4.5 else ""
                self.add(f"{kind}{where}", ["broad 1H, O/N in formula"], [i], [], strong=False)

    # ------------------------------------------------------- aromatic rings
    def ring_protons(self) -> list[int]:
        """Aromatic 1H peaks not yet in a group (6.0-9.4 ppm, not broad)."""
        used = {i for g in self.groups for i in g.h}
        return [
            i
            for i, p in enumerate(self.hs)
            if 6.0 <= p.shift <= 9.4 and not p.broad and i not in used
        ]

    def components(self, peaks: list[int]) -> list[list[int]]:
        """Groups of ``peaks`` linked by shared couplings (aromatic J from 1.2 Hz)."""
        link = {i: {i} for i in peaks}
        for x in peaks:
            for y in peaks:
                if x < y and any(
                    a >= 1.2 and any(abs(a - b) <= 0.3 for b in self.hs[y].j) for a in self.hs[x].j
                ):
                    merged = link[x] | link[y]
                    for k in merged:
                        link[k] = merged
        seen: list[set[int]] = []
        for i in peaks:
            if link[i] not in seen:
                seen.append(link[i])
        return [sorted(c) for c in seen]

    def heteroaromatic(self) -> None:
        """Pyridine, furan, thiophene and pyrrole/indole rings from shifts and J."""
        n, o, s = (self.counts.get(e, 0) for e in ("N", "O", "S"))
        ring = self.ring_protons()
        comps = self.components(ring)

        def comp_of(i: int) -> list[int]:
            return next(c for c in comps if i in c)

        def has_j(p: HPeak, lo: float, hi: float) -> bool:
            return any(lo <= x <= hi for x in p.j)

        def h_total(peaks: list[int]) -> int:
            return round(sum(self.hs[i].n or 1 for i in peaks))

        # pyridine: alpha-H 8.3-9.3 with J(2,3) 4-6 Hz or only small J, 13C CH 145-155
        alpha = [
            i
            for i in ring
            if 8.3 <= self.hs[i].shift <= 9.3
            and (has_j(self.hs[i], 4.0, 6.0) or all(x <= 2.5 for x in self.hs[i].j))
        ]
        if not any(has_j(self.hs[i], 4.0, 6.0) for i in alpha):
            # a lone singlet at 8.3-9.3 is as likely CH=N or an aldimine as a pyridine
            alpha = [i for i in alpha if self.hs[i].j]
        c_alpha = self.carbon(145, 155, 1)
        if n and alpha and c_alpha is not None:
            peaks = sorted({k for i in alpha for k in comp_of(i)})
            if len(alpha) == 2 and any(not self.hs[i].j for i in alpha):
                peaks = sorted(set(peaks) | set(comp_of(alpha[0])) | set(comp_of(alpha[1])))
            k = h_total(peaks)
            where = ""
            if k == 4:
                if any(self.hs[i].about(2) for i in alpha):
                    where = "4-substituted "
                elif len(alpha) >= 2:
                    where = "3-substituted "
                else:
                    where = "2-substituted "
            ev = [
                f"{self.hs[i].label()} next to N, 13C {self.cs[c_alpha].shift:.1f} CH"
                for i in alpha[:2]
            ]
            if 2 <= k <= 4:
                self.add(
                    f"{where}pyridine ring",
                    ev + [f"{k} ring H"],
                    peaks,
                    [c_alpha],
                    strong=bool(where),
                    dbe=4,
                )
        ring = self.ring_protons()
        comps = self.components(ring)
        # furan: beta-H 6.2-6.6 (J 3.0-3.7 or <= 2), alpha-H 7.2-7.7 (J <= 2), 13C CH 138-148
        if o:
            beta = [
                i
                for i in ring
                if 6.15 <= self.hs[i].shift <= 6.65 and all(x <= 3.8 for x in self.hs[i].j)
            ]
            alpha_f = [
                i
                for i in ring
                if 7.15 <= self.hs[i].shift <= 7.75 and all(x <= 2.2 for x in self.hs[i].j)
            ]
            c_f = self.carbon(138, 148, 1)
            if beta and alpha_f and c_f is not None:
                peaks = sorted({k for i in beta + alpha_f for k in comp_of(i)})
                if h_total(peaks) <= 3:
                    self.add(
                        "furan ring",
                        [
                            f"alpha-H {self.hs[alpha_f[0]].shift:.2f}, "
                            f"beta-H {self.hs[beta[0]].shift:.2f}, small J only",
                            f"13C {self.cs[c_f].shift:.1f} CH",
                        ],
                        peaks,
                        [c_f],
                        strong=True,
                        dbe=3,
                    )
        ring = self.ring_protons()
        comps = self.components(ring)
        # thiophene: ring H 6.8-7.8 with J(4,5) 4.8-5.6 or J(3,4) 3.3-3.9
        if s:
            th = [
                i
                for i in ring
                if 6.8 <= self.hs[i].shift <= 7.8
                and (has_j(self.hs[i], 4.8, 5.6) or has_j(self.hs[i], 3.3, 3.9))
                and not has_j(self.hs[i], 6.0, 9.6)
            ]
            if th:
                peaks = sorted({k for i in th for k in comp_of(i)})
                if h_total(peaks) <= 3:
                    j = sorted({x for i in th for x in self.hs[i].j if x >= 3.3})
                    self.add(
                        "thiophene ring",
                        [f"ring J={'/'.join(f'{x:g}' for x in j)} Hz (benzene: 7-9 Hz)"],
                        peaks,
                        [],
                        strong=len(th) >= 2,
                        dbe=3,
                    )
        ring = self.ring_protons()
        # pyrrole/indole: NH 7.5-11.8 and ring CH at 6.0-6.9 with J 2-3.6 Hz
        if n:
            nh = [i for i, p in enumerate(self.hs) if p.broad and 7.5 <= p.shift <= 11.8]
            ch = [
                i
                for i in ring
                if 6.0 <= self.hs[i].shift <= 7.4 and all(x <= 3.6 for x in self.hs[i].j)
            ]
            if nh and any(self.hs[i].shift <= 6.9 for i in ch):
                self.add(
                    "pyrrole or indole ring (NH)",
                    [
                        f"NH {self.hs[nh[0]].shift:.2f} br, "
                        f"ring CH {self.hs[ch[0]].shift:.2f}, J <= 3.6 Hz"
                    ],
                    nh[:1] + ch,
                    [],
                    strong=False,
                    dbe=3,
                )

    def ortho(self, p: HPeak) -> int | None:
        """Ortho neighbours of an aromatic proton (couplings of 6-9.6 Hz), if known."""
        mult = p.mult.replace(" ", "")
        if mult == "s":
            return 0
        weight = {"d": 1, "t": 2, "q": 3}
        if not mult or any(x not in weight for x in mult):
            return None
        if len(mult) == len(p.j):
            return sum(weight[m] for m, j in zip(mult, p.j, strict=True) if 6.0 <= j <= 9.6)
        if len(mult) == 1 and len(p.j) == 1:
            return weight[mult] if 6.0 <= p.j[0] <= 9.6 else 0
        return None

    def aromatic(self) -> None:
        ring = self.ring_protons()
        if not ring or any(self.hs[i].n is None for i in ring):
            return
        sp2_c = [c for c in self.cs if 110 <= c.shift <= 160]
        if len(sp2_c) < 3:
            return  # olefinic only
        # coupled ring protons form one ring; isolated singlets may share one, and so
        # may multiplets reported without J
        comps = self.components(ring)
        pools: dict[str, list[int]] = {"s": [], "m": []}
        for c in list(comps):
            p = self.hs[c[0]]
            kind = "s" if self.ortho(p) == 0 else "m" if not p.j else ""
            if len(c) == 1 and kind:
                comps.remove(c)
                if kind == "s" and p.shift > 8.3 and self.counts.get("N"):
                    continue  # CH=N or a heteroaromatic H, not a benzene H
                pools[kind].append(c[0])
        comps += [x for x in pools.values() if x]
        # at most 5 ring H are one benzene ring, even when its ortho couplings differ a
        # little (7.4 against 7.9 Hz) or overlapping multiplets hide a coupling
        whole = [i for c in comps for i in c]
        if len(comps) > 1 and round(sum(self.hs[i].n or 0 for i in whole)) <= 5:
            comps = [whole]
        for comp in comps:
            total = round(sum(self.hs[i].n or 0 for i in comp))
            orth: list[int | None] = []
            for i in comp:
                orth += [self.ortho(self.hs[i])] * max(1, round(self.hs[i].n or 1))
            ev = [f"{total} ring H, {len(sp2_c)} sp2 13C lines"]
            known = sorted(x for x in orth if x is not None)
            name = BENZENE.get(tuple(known)) if len(known) == len(orth) else None
            if sum(known) % 2:
                name = None  # each ortho pair counts twice: an odd sum means overlap
            if name and len(orth) == total:
                ev.append("ortho neighbours per H (J 6-9.6 Hz): " + ",".join(map(str, known)))
                self.add(name, ev, comp, [], strong=True, dbe=4)
            elif total == 5 and len(comp) <= 4:
                self.add("monosubstituted benzene (C6H5)", ev, comp, [], strong=False, dbe=4)
            elif total == 4:
                self.add("ortho- or meta-disubstituted benzene", ev, comp, [], False, dbe=4)
            elif total == 3:
                self.add(
                    "trisubstituted benzene (or a heteroaromatic ring)",
                    ev,
                    comp,
                    [],
                    strong=False,
                    dbe=4,
                )
        # a five-membered heteroaromatic ring fused to an ortho-disubstituted benzene
        ortho_ring = any(g.name.startswith("1,2-disubstituted") for g in self.groups)
        for g in self.groups:
            if ortho_ring and g.dbe == 3 and g.name.split()[0] in ("furan", "thiophene", "pyrrole"):
                g.name = "benzo-fused " + g.name + " (benzofuran/benzothiophene/indole)"
                g.dbe = 2

    # --------------------------------------------------------- spin systems
    def spin_systems(self) -> None:
        """Chains and CH2 systems: n-propyl/butyl, X-CH2-CH2-Y, AB/ABX, (CH2)n."""
        used = {i for g in self.groups for i in g.h}

        def free(i: int) -> bool:
            return i not in used and i not in {k for g in self.groups for k in g.h}

        def end(x: float) -> str:
            if x >= 3.9:
                return "O (ester/aryl ether)"
            if x >= 3.3:
                return "O or N"
            if x >= 2.4:
                return "aryl, C=O, N or S"
            return "C"

        for i, p in enumerate(self.hs):
            # CH3-CH2-CH2-: methyl triplet whose partner is a 2H sextet/multiplet
            if free(i) and p.mult == "t" and p.about(3) and 0.75 <= p.shift <= 1.1:
                nxt = None
                for m in ("sext", "h", "m", "tq", "qt", "dt"):
                    nxt = nxt or self.partner(i, m, 2, 1.1, 1.9)
                if not nxt:
                    continue
                k, j = nxt
                third = [
                    (x, jj)
                    for a, b, jj in self.pairs
                    for x in (a, b)
                    if k in (a, b) and x not in (i, k) and self.hs[x].about(2)
                ]
                if third:
                    x = third[0][0]
                    tail = self.hs[x]
                    name = (
                        "n-propyl (CH3-CH2-CH2-X)"
                        if tail.mult == "t"
                        else "n-butyl or longer chain (CH3-CH2-CH2-CH2-)"
                    )
                    ev = [
                        f"t 3H / {self.hs[k].mult} 2H J={j:g} Hz, then 2H {tail.label()}",
                        f"X at {tail.shift:.2f} ppm: {end(tail.shift)}",
                    ]
                    me = self.carbon(10, 14.5, 3)
                    self.add(name, ev, [i, k, x], [me], strong=True)
                else:
                    me = self.carbon(10, 14.5, 3)
                    self.add(
                        "n-alkyl chain (CH3-CH2-CH2-...)",
                        [f"t 3H / {self.hs[k].mult} 2H J={j:g} Hz"],
                        [i, k],
                        [me],
                        strong=True,
                    )
                self.constrain([(me, 3, 1)])
        for a, b, j in self.pairs:
            pa, pb = self.hs[a], self.hs[b]
            if not (free(a) and free(b)):
                continue
            # X-CH2-CH2-Y: two 2H triplets sharing a vicinal J
            if (
                pa.mult == "t"
                and pb.mult == "t"
                and pa.about(2)
                and pb.about(2)
                and 5.0 <= j <= 8.0
                and 1.0 <= min(pa.shift, pb.shift)
                and max(pa.shift, pb.shift) <= 4.8
            ):
                hi, lo = (pa, pb) if pa.shift > pb.shift else (pb, pa)
                self.add(
                    "X-CH2-CH2-Y (isolated ethylene bridge)",
                    [
                        f"two 2H t, J={j:g} Hz",
                        f"{hi.shift:.2f}: {end(hi.shift)}; {lo.shift:.2f}: {end(lo.shift)}",
                    ],
                    [a, b],
                    [],
                    strong=True,
                )
            # AB(X): two 1H signals of one CH2 sharing a geminal J of 10-18 Hz
            elif (
                pa.about(1)
                and pb.about(1)
                and 10.0 <= j <= 18.5
                and max(pa.shift, pb.shift) <= 5.3
                and abs(pa.shift - pb.shift) <= 1.2
                and pa.mult.startswith("d")
                and pb.mult.startswith("d")
            ):
                rest_a = [x for x in pa.j if abs(x - j) > 0.3]
                rest_b = [x for x in pb.j if abs(x - j) > 0.3]
                x_partner = [
                    k
                    for k, q in enumerate(self.hs)
                    if k not in (a, b)
                    and rest_a
                    and rest_b
                    and any(abs(x - y) <= 0.4 for x in rest_a for y in q.j)
                    and any(abs(x - y) <= 0.4 for x in rest_b for y in q.j)
                ]
                if x_partner:
                    self.add(
                        "ABX: diastereotopic CH2 next to a CH (stereocentre or ring)",
                        [
                            f"2 x 1H, J_gem={j:g} Hz, both coupled to "
                            f"{self.hs[x_partner[0]].label()}"
                        ],
                        [a, b, x_partner[0]],
                        [],
                        strong=True,
                    )
                else:
                    self.add(
                        "AB system: diastereotopic CH2 (ring or next to a stereocentre)",
                        [f"2 x 1H d, J_gem={j:g} Hz"],
                        [a, b],
                        [],
                        strong=True,
                    )
        for i, p in enumerate(self.hs):
            if free(i) and p.n is not None and p.n >= 5.5 and 1.15 <= p.shift <= 1.45:
                self.add(
                    f"(CH2)n chain, about {round(p.n / 2)} CH2",
                    [f"{p.label()}: large CH2 envelope"],
                    [i],
                    [],
                    strong=False,
                )

    def alkenes(self) -> None:
        for a, b, j in self.pairs:
            pa, pb = self.hs[a], self.hs[b]
            if not (4.5 <= pa.shift <= 7.8 and 4.5 <= pb.shift <= 7.8):
                continue
            conj = self.carbonyl(164, 200) is not None and max(pa.shift, pb.shift) >= 6.6
            tail = " conjugated with C=O" if conj else ""
            if 14.5 <= j <= 18.5:
                self.add(f"trans (E) CH=CH{tail}", [f"J={j:g} Hz"], [a, b], [], strong=True, dbe=1)
            elif 9.0 <= j <= 12.8 and not (pa.shift > 6.9 and pb.shift > 6.9):
                self.add(
                    f"cis (Z) CH=CH or ring C=C{tail}",
                    [f"J={j:g} Hz"],
                    [a, b],
                    [],
                    strong=False,
                    dbe=1,
                )
        for i, p in enumerate(self.hs):
            big = [x for x in p.j if 15 <= x <= 18.5]
            small = [x for x in p.j if 9.5 <= x <= 12]
            if p.mult == "dd" and big and small and 5.5 <= p.shift <= 7.0:
                ends = [
                    k
                    for k, x in enumerate(self.hs)
                    if k != i
                    and 3.8 <= x.shift <= 6.8
                    and any(abs(y - z) <= 0.4 for y in x.j for z in (big[0], small[0]))
                ]
                # =CH2 on 76 acryloyl groups at 129 ppm (esters 131), else at 111-122 ppm
                acryl = self.carbonyl(160, 200) is not None and any(
                    self.hs[k].shift >= 6.2 for k in ends
                )
                ch2 = self.carbon(*((127, 135, 2) if acryl else (109, 123, 2)))
                self.add(
                    "vinyl group (CH=CH2): X proton of the ABX system",
                    [f"dd J={big[0]:g}/{small[0]:g}"],
                    [i, *ends],
                    [ch2],
                    strong=len(ends) == 2,
                    dbe=1,
                )
                self.constrain([(ch2, 2, 1)])
                break

    def carbon_only(self) -> None:
        """Groups that 13C shows by itself, where no proton evidence was used."""
        used = {c for g in self.groups for c in g.c}
        n, o, s = (self.counts.get(e, 0) for e in ("N", "O", "S"))
        for i, c in enumerate(self.cs):
            if i in used:
                continue
            x, h = c.shift, c.h
            if 185 <= x <= 225 and h in (0, None) and o:
                self.add("ketone C=O", [f"13C {x:.1f}"], [], [i], strong=h == 0, dbe=1)
            elif 165 <= x < 185 and h in (0, None) and o:
                kind = "ester, acid or lactone C=O" + (" (or amide)" if n else "")
                if x >= 172 and any(145 <= y.shift < 165 for y in self.cs):
                    kind += ", or C=O of a pyranone, flavone or quinone ring"
                self.add(kind, [f"13C {x:.1f}"], [], [i], strong=False, dbe=1)
            elif 150 <= x < 160 and h in (0, None) and n and o:
                self.add(
                    "carbamate, urea or carbonate C=O (or O/N-bearing aromatic C)",
                    [f"13C {x:.1f}"],
                    [],
                    [i],
                    strong=False,
                )
            elif 115 <= x <= 122 and h in (0, None) and n:
                self.add(
                    "nitrile C≡N possible", [f"13C {x:.1f}, N in formula"], [], [i], strong=False
                )
            elif 90 <= x <= 110 and h == 1 and o >= 2:
                self.add("acetal O-CH-O", [f"13C {x:.1f} CH"], [], [i], strong=False)
            elif 60 <= x < 90 and h in (1, 2) and o:
                kind = "CH-O (secondary alcohol/ether/ester)" if h == 1 else "CH2-O"
                self.add(kind, [f"13C {x:.1f}"], [], [i], strong=False)
            elif 65 <= x <= 90 and h == 0 and not o:
                self.add("alkyne carbon possible", [f"13C {x:.1f} C, no O"], [], [i], strong=False)
            if s and 25 <= x <= 45 and h == 2:
                self.add(
                    "CH2-S possible", [f"13C {x:.1f} CH2, S in formula"], [], [i], strong=False
                )


def find(hs: list[HPeak], cs: list[CPeak], counts: dict[str, int]) -> list[Group]:
    """All groups the rules find, in rule order."""
    finder = _Finder(hs, cs, counts)
    finder.alkyl()
    finder.methyl_singlets()
    finder.carbonyl_protons()
    finder.alkenes()
    finder.spin_systems()
    finder.heteroaromatic()
    finder.aromatic()
    finder.carbon_only()
    return finder.groups


def analyse(hs: list[HPeak], cs: list[CPeak], formula: str | None) -> dict[str, object]:
    """Groups, hydrogen budget and unsaturation for the given peaks."""
    counts = parse_formula(formula) if formula else {}
    finder = _Finder(hs, cs, counts)
    finder.groups = find(hs, cs, counts)
    finder.pairs = coupled_pairs(hs)
    result: dict[str, object] = {
        "groups": [g.to_dict(hs, cs) for g in finder.groups],
        "coupled_pairs": [
            {"a": hs[a].label(), "b": hs[b].label(), "J": j} for a, b, j in finder.pairs
        ],
    }
    seen = sum(p.n for p in hs if p.n is not None)
    budget: dict[str, object] = {"h1_integral_sum": round(seen, 2)}
    if counts:
        budget["formula_h"] = counts.get("H", 0)
        budget["dbe"] = dbe(counts)
        # a vinyl X proton and its trans/cis pair describe the same C=C
        seen_pi = sum(g.dbe for g in finder.groups if not g.name.startswith("vinyl"))
        budget["dbe_from_groups"] = seen_pi
        budget["dbe_left"] = dbe(counts) - seen_pi  # rings or pi bonds not yet found
        missing = counts.get("H", 0) - seen
        if all(p.n is not None for p in hs) and hs:
            budget["h_not_in_1h"] = round(missing, 2)
            if missing >= 0.7:
                budget["note"] = "protons missing from the 1H list: exchanged OH/NH or overlap"
            elif missing <= -0.7:
                budget["note"] = (
                    "more 1H integral than the formula has: impurity, solvent or integrals off"
                )
        if cs and counts.get("C"):
            budget["c13_lines"] = len(cs)
            budget["formula_c"] = counts["C"]
            if len(cs) < counts["C"]:
                budget["symmetry"] = f"{counts['C'] - len(cs)} carbons equivalent or overlapping"
        if all(c.h is not None for c in cs) and cs:
            ch = sum(c.h or 0 for c in cs)
            budget["h_on_carbon_from_dept"] = ch
    result["budget"] = budget
    used = {i for g in finder.groups for i in g.h}
    result["unexplained_h1"] = [p.label() for i, p in enumerate(hs) if i not in used]
    return result
