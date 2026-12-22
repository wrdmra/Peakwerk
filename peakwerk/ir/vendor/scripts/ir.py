#!/usr/bin/env python3
"""IR-Analyse: Spektren einlesen (JCAMP-DX, CSV), Peaks finden, funktionelle Gruppen zuordnen,
mit Referenzen vergleichen und in einer lokalen NIST-Bibliothek suchen. Nur Standardbibliothek."""
import argparse, html, json, math, os, re, subprocess, sys, time, urllib.error, urllib.parse, urllib.request

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
BANDS = os.path.join(ROOT, "data", "bands.json")
COMPOUNDS = os.path.join(ROOT, "data", "compounds.tsv")
OPEN_LIBRARY = os.path.join(ROOT, "data", "open_library.json")
NIST = "https://webbook.nist.gov/cgi/cbook.cgi"
# Bereiche, die bei fehlenden Peaks Ausschlusshinweise liefern
ABSENCE = [("C=O", 1650, 1850), ("O-H/N-H", 3200, 3600), ("C≡N/C≡C", 2100, 2300)]
# Vergleichsraster; CO2 (Atmosphäre) wird ausgeblendet, weil es in Messspektren als Artefakt auftaucht
GRID_LO, GRID_HI, GRID_STEP = 450, 3996, 4
CO2 = (2280, 2400)


# ---------------------------------------------------------------- Einlesen

def load(path, ytype="auto", baseline=False, atr=False):
    """Gibt (x in cm-1 aufsteigend, y als Absorbanz normiert 0..1, meta) zurück."""
    with open(path, encoding="utf-8-sig", errors="replace") as source:
        contents = source.read()
    return parse(contents, ytype, baseline, atr)


def parse(txt, ytype="auto", baseline=False, atr=False):
    if "##" in txt[:500]:
        xs, ys, trans = _jcamp(txt)
    else:
        xs, ys, trans = _csv(txt)
    if ytype != "auto":
        trans = ytype == "trans"
    xs, ys = _prep(xs, ys, trans, baseline, atr)
    return xs, ys, meta(txt)


def _csv(txt):
    """Zwei Spalten (Wellenzahl, Intensität). Trenner , ; Tab Leerzeichen; bei ; oder Tab ist ',' das
    Dezimalkomma (deutsches Excel). Kopfzeile mit Transmission/%T bzw. Absorb… legt die Y-Art fest."""
    xs, ys, head = [], [], []
    for ln in txt.splitlines():
        ln = ln.replace('"', "").strip().rstrip(",;")  # manche Hersteller-Exporte enden jede Zeile mit Trenner
        if ";" in ln or "\t" in ln or re.fullmatch(r"\d+(,\d+)?\s+-?\d+,\d+", ln):
            ln = ln.replace(",", ".")
        p = [v for v in re.split(r"[;\t ]+|,(?=\s*[-\d.])", ln) if v]
        try:
            x, y = float(p[0]), float(p[1])
        except (ValueError, IndexError):
            if not xs:
                head.append(ln.upper())  # Kopfzeilen merken, nicht als Daten lesen
            continue
        if x > 0 and math.isfinite(x) and math.isfinite(y):
            xs.append(x); ys.append(y)
    if len(xs) < 20:
        sys.exit("Zu wenige Datenpunkte (erwartet: zwei Spalten Wellenzahl und Intensität)")
    if max(xs) < 30:  # Mikrometer
        xs = [1e4 / x for x in xs]
    for ln in reversed(head):  # Spaltenkopf zuerst; "trans-…" im Titel ist keine Einheit
        trans = bool(re.search(r"TRANSMI|%\s*T\b|\bT\s*[\[(]?\s*%", ln))
        if trans != bool(re.search(r"ABSORB|ABSORP|EXTINK|\bABS\b", ln)):
            return xs, ys, trans
    return xs, ys, _is_trans(ys)


def _is_trans(ys):
    # shortcut: ohne Einheit geraten; Transmissionsspektren liegen meist nahe der Oberkante. Sonst --ytype setzen.
    lo, hi = min(ys), max(ys)
    s = sorted(ys)
    return (s[len(s) // 2] - lo) > 0.5 * (hi - lo)


def _header(txt):
    return {m.group(1).strip().upper().replace(" ", ""): m.group(2).split("$$")[0].strip()
            for m in re.finditer(r"##([^=\n]+)=([^\n]*)", txt)}


def _block(txt):
    """Bei Mehrblock-JCAMP (z. B. NIST-Flüssigkeitsdaten als optische Konstanten: dispersion index +
    absorption index) den Block mit der Absorption wählen; sonst den ersten mit Daten."""
    blocks = [b for b in re.split(r"(?=##TITLE=)", txt) if "##XYDATA" in b or "##XYPOINTS" in b]
    if len(blocks) <= 1:
        return txt
    def yu(b): return _header(b).get("YUNITS", "").upper()
    return next((b for b in blocks if "ABSORB" in yu(b)),
                next((b for b in blocks if not any(k in yu(b) for k in ("DISPERSION", "REFRACT"))), blocks[0]))


def coverage(xs):
    """Abgedeckter Anteil des mittleren IR (600-4000 cm-1) in cm-1."""
    return max(0.0, min(xs[-1], 4000) - max(xs[0], 600))


def _jcamp(txt):
    txt = _block(txt)
    h = _header(txt)
    def num(key, default=None):
        return float(h.get(key, default).replace(",", "."))
    xf, yf = num("XFACTOR", "1"), num("YFACTOR", "1")
    m = re.search(r"##(?:XYPOINTS=|XYDATA=\s*\(XY\.\.XY\))[^\n]*\n(.*?)(?=##)", txt, re.S)
    if m:
        nums = [float(v) for v in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", re.sub(r"\$\$[^\n]*", "", m.group(1)))]
        xs, ys = [v * xf for v in nums[0::2]], [v * yf for v in nums[1::2]]
    else:
        m = re.search(r"##XYDATA=[^\n]*\n(.*?)(?=##)", txt, re.S)
        if not m or "FIRSTX" not in h or "LASTX" not in h:
            sys.exit("JCAMP ohne lesbare ##XYDATA/##XYPOINTS bzw. ohne FIRSTX/LASTX")
        ys, dif = [], False
        lines = [ln for ln in re.sub(r"\$\$[^\n]*", "", m.group(1)).splitlines() if ln.strip()]
        packed = any(re.search(r"[@%A-DF-Za-df-s]", ln) for ln in lines)  # E/e allein kann auch ein Exponent sein
        for ln in lines:
            vals, end_dif = _asdf(ln, packed)
            if dif and vals:
                vals = vals[1:]  # Y-Check: bei DIF-Zeilenende wiederholt die nächste Zeile den letzten Wert
            ys += vals
            dif = end_dif
        ys = [y * yf for y in ys]
        if len(ys) < 20:
            sys.exit("Zu wenige Datenpunkte")
        n = int(num("NPOINTS", str(len(ys))))
        if len(ys) != n:
            print(f"Warnung: {len(ys)} Datenpunkte gelesen, NPOINTS={n}", file=sys.stderr)
        fx, lx = num("FIRSTX"), num("LASTX")
        xs = [fx + (lx - fx) * i / (len(ys) - 1) for i in range(len(ys))]
    xu = h.get("XUNITS", "").upper()
    if "MICRO" in xu or "NANO" in xu:
        ys = [y for x, y in zip(xs, ys) if x > 0]
        xs = [x for x in xs if x > 0]
    if "MICRO" in xu:
        xs = [1e4 / x for x in xs]
    elif "NANO" in xu:
        xs = [1e7 / x for x in xs]
    yu = h.get("YUNITS", "").upper().replace(" ", "")
    if "ABSORPTIONINDEX" in yu:  # optische Konstante k: Absorption ~ Wellenzahl · k
        ys = [x * y for x, y in zip(xs, ys)]
    if not yu or "ARBITRARY" in yu:
        return xs, ys, _is_trans(ys)
    return xs, ys, yu == "T" or any(k in yu for k in ("TRANS", "%T", "REFLECT"))


_SQZ = {"@": "0", **{c: str(i + 1) for i, c in enumerate("ABCDEFGHI")}, **{c: str(-i - 1) for i, c in enumerate("abcdefghi")}}
_DIF = {"%": "0", **{c: str(i + 1) for i, c in enumerate("JKLMNOPQR")}, **{c: str(-i - 1) for i, c in enumerate("jklmnopqr")}}
_DUP = {**{c: str(i + 1) for i, c in enumerate("STUVWXYZ")}, "s": "9"}


def _asdf(line, packed=False):
    """Eine (X++(Y..Y))-Zeile in AFFN oder ASDF (SQZ/DIF/DUP). Gibt (Y-Werte, endet_mit_DIF) zurück.
    packed: Datei ist komprimiert, E/e sind dann die Ziffern ±5 und kein Exponent."""
    if not packed and re.fullmatch(r"[\d.\s,+\-eE]*", line):  # reines AFFN, auch mit Exponent
        nums = [float(v) for v in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", line)]
        return nums[1:], False
    toks, cur = [], None
    for ch in line:
        if ch.isdigit() or ch == ".":
            cur = cur or ["A", ""]
            cur[1] += ch
            continue
        if cur:
            toks.append(cur)
            cur = None
        for kind, table in (("S", _SQZ), ("D", _DIF), ("U", _DUP)):
            if ch in table:
                cur = [kind, table[ch]]
        if ch in "+-":
            cur = ["A", ch]
    if cur:
        toks.append(cur)
    ys, last = [], ("S", 0.0)
    for kind, s in toks[1:]:  # erstes Token ist X
        if kind in "AS":
            ys.append(float(s)); last = ("S", 0.0)
        elif kind == "D":
            ys.append(ys[-1] + float(s)); last = ("D", float(s))
        else:
            for _ in range(int(s) - 1):
                ys.append(ys[-1] + last[1])  # DUP wiederholt den letzten Wert bzw. die letzte Differenz
    return ys, last[0] == "D"


def _prep(xs, ys, transmittance, baseline=False, atr=False):
    if len(xs) < 20:
        sys.exit("Zu wenige Datenpunkte")
    if min(ys) == max(ys):
        sys.exit("Konstantes Spektrum: kein auswertbares Signal")
    pts = sorted(zip(xs, ys))
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    if transmittance:
        t = max(ys)
        ys = [-math.log10(max(y, 1e-4 * t) / t) for y in ys]  # T -> A
    if baseline:
        ys = [y - b for y, b in zip(ys, _rubberband(xs, ys))]
    if atr:
        # shortcut: einfache ATR-Korrektur (Eindringtiefe ~ Wellenlänge); ohne Brechungsindex-Dispersion.
        # Erst Untergrund abziehen, sonst wird aus einem konstanten Versatz eine Schräge.
        lo = min(ys)
        ys = [(y - lo) * x / 1000 for x, y in zip(xs, ys)]
    lo, hi = min(ys), max(ys)
    if hi == lo:
        sys.exit("Nach der Korrektur kein auswertbares Signal")
    return xs, [(y - lo) / (hi - lo) for y in ys]


def _rubberband(xs, ys):
    """Untere konvexe Hülle als Basislinie (für schräge/gekrümmte ATR- und KBr-Grundlinien)."""
    hull = []
    for p in zip(xs, ys):
        while len(hull) >= 2 and (hull[-1][0] - hull[-2][0]) * (p[1] - hull[-2][1]) - \
                (hull[-1][1] - hull[-2][1]) * (p[0] - hull[-2][0]) <= 0:
            hull.pop()
        hull.append(p)
    out, j = [], 0
    for x in xs:
        while j < len(hull) - 2 and hull[j + 1][0] < x:
            j += 1
        (x0, y0), (x1, y1) = hull[j], hull[j + 1]
        out.append(y0 + (y1 - y0) * (x - x0) / ((x1 - x0) or 1))
    return out


TILT_MAX = 0.05  # im Störtest trennt das schräge von normalen Spektren; Korrektur ohne Not kostet dort keine Genauigkeit


def tilt(xs, ys):
    """Mittlere Höhe der Grundlinie (Rubberband) eines auf 0..1 normierten Spektrums; ~0 bei flacher Grundlinie."""
    return sum(_rubberband(xs, ys)) / len(xs)


def bridge_co2(xs, ys):
    """Bande des Luft-CO2 (~2350 cm-1) linear überbrücken: das Gruppenmodell kennt sie nicht und meldet sonst O-H/N-H, CH3 …"""
    band = [i for i, x in enumerate(xs) if 2285 <= x <= 2400]
    if len(band) < 3:
        return ys
    a, b = band[0], band[-1]
    line = [ys[a] + (ys[b] - ys[a]) * (xs[i] - xs[a]) / (xs[b] - xs[a]) for i in band]
    over = [(ys[i] - v, xs[i]) for i, v in zip(band, line)]
    if max(over)[0] < 0.03 or not 2325 <= max(over)[1] <= 2375:
        return ys
    out = ys[:a] + line + ys[b + 1:]
    lo, hi = min(out), max(out)
    return [(y - lo) / ((hi - lo) or 1) for y in out]


def fg_input(xs, ys):
    """Aufbereitung fürs Gruppenmodell, gleich bei Training und Auswertung: schräge Grundlinie und Luft-CO2 entfernen."""
    if tilt(xs, ys) > TILT_MAX:
        xs, ys = _prep(xs, ys, False, baseline=True)
    return xs, bridge_co2(xs, ys)


def meta(txt):
    h = _header(txt) if "##" in txt[:500] else {}
    return {"TITLE": h.get("TITLE", ""), "STATE": h.get("STATE", ""), "MOLFORM": h.get("MOLFORM", ""),
            "CAS": h.get("CASREGISTRYNO", "")}


def is_gas(state):
    return any(w in state.upper() for w in ("GAS", "VAPOR"))


# ---------------------------------------------------------------- Summenformel

def formula(f):
    """'C4H8O2' / 'C 4 H 8 O 2' / '(CH3)2CO' / 'C5H5N·HCl' -> {'C': 4, 'H': 8, 'O': 2} usw."""
    out = {}
    f = (f or "").translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉[]·*", "0123456789().."))
    f = re.sub(r"(?<![\d])0(?=\d)", "O", f).replace(" ", "")  # NIST-Tippfehler: "C4 H8 02" (Null statt O)
    for part in f.split("."):
        lead = re.match(r"\d*", part).group()  # Vorfaktor: "….2H2O"
        part = f"({part[len(lead):]}){lead}"
        while "(" in part:
            new = re.sub(r"\(([^()]*)\)(\d*)", lambda m: "".join(
                f"{el}{int(n or 1) * int(m.group(2) or 1)}" for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", m.group(1))), part)
            if new == part:
                break
            part = new
        for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", part):
            out[el] = out.get(el, 0) + int(n or 1)
    return out


ELEMENTS = set("H D C N O F Cl Br I S P Si B Se Te As Sb Bi Ge Sn Pb Li Na K Rb Cs Be Mg Ca Sr Ba Al Ga In Tl Zn Cd Hg "
               "Cu Ag Au Ni Pd Pt Co Rh Ir Fe Ru Os Mn Tc Re Cr Mo W V Nb Ta Ti Zr Hf Sc Y La Ce Nd Sm Eu Gd Yb U Th".split())


def check_formula(f):
    """Eingegebene Summenformel prüfen: eine unlesbare Formel würde sonst still alle Gruppen ausschließen."""
    counts = formula(f)
    if not counts or set(counts) - ELEMENTS or re.search(r"[^A-Za-z0-9₀-₉()\[\]·*.+\s-]|(?<![A-Z])[a-z]", f):
        sys.exit(f"Ungültige Summenformel: {f} (Beispiel: C4H8O2, Groß-/Kleinschreibung beachten)")
    return counts


def dbe(f):
    """Doppelbindungsäquivalente; Halogene wie H, N/P/B +1/2, O/S zählen nicht."""
    c = formula(f)
    x = sum(c.get(e, 0) for e in ("H", "D", "F", "Cl", "Br", "I", "Na", "K", "Li"))
    n = c.get("N", 0) + c.get("P", 0) + c.get("B", 0)
    return c.get("C", 0) + c.get("Si", 0) - x / 2 + n / 2 + 1


# ---------------------------------------------------------------- Peaks und Zuordnung

def _even(xs, ys, step=2):
    """Lineare Interpolation auf gleichen Punktabstand (cm-1)."""
    out, j = [], 0
    grid = [xs[0] + step * i for i in range(int((xs[-1] - xs[0]) / step) + 1)]
    for x in grid:
        while j < len(xs) - 2 and xs[j + 1] < x:
            j += 1
        out.append(ys[j] + (ys[j + 1] - ys[j]) * (x - xs[j]) / ((xs[j + 1] - xs[j]) or 1))
    return grid, out


def peaks(xs, ys, min_prom=0.05, win_cm=20):
    if xs[-1] - xs[0] > 1.5 * (len(xs) - 1) * min(b - a for a, b in zip(xs, xs[1:])):
        xs, ys = _even(xs, ys)  # µm-Raster: Fenster in Punkten wären sonst bei 700 cm-1 viel schmaler als bei 3000
    n = len(xs)
    step = (xs[-1] - xs[0]) / (n - 1)
    w = max(1, int(win_cm / step))
    sm = [sum(ys[max(0, i - 1):i + 2]) / len(ys[max(0, i - 1):i + 2]) for i in range(n)]
    out = []
    for i in range(w, n - w):
        if sm[i] != max(sm[i - w:i + w + 1]) or sm[i] <= sm[i - 1] and sm[i] <= sm[i + 1]:
            continue
        # Prominenz: Höhe über dem höheren der beiden Tal-Minima in ±8·win
        L, R = max(0, i - 8 * w), min(n, i + 8 * w + 1)
        prom = sm[i] - max(min(sm[L:i]), min(sm[i + 1:R]))
        if prom < min_prom:
            continue
        # Halbwertsbreite; an einem Tal stoppen, damit Schultern auf breiten Banden nicht "breit" werden
        half = sm[i] - prom / 2
        a = i
        while a > 0 and sm[a] > half and sm[a - 1] <= sm[a]:
            a -= 1
        b = i
        while b < n - 1 and sm[b] > half and sm[b + 1] <= sm[b]:
            b += 1
        fwhm = abs(xs[b] - xs[a])
        p = {"cm-1": round(xs[i]), "rel_int": round(sm[i], 2), "prominence": round(prom, 2),
             "fwhm": round(fwhm), "shape": "broad" if fwhm > 100 else "sharp"}
        # flache Spitzen (Sättigung, Rundung) liefern sonst dieselbe Bande mehrfach
        if out and p["cm-1"] - out[-1]["cm-1"] < win_cm:
            if p["prominence"] > out[-1]["prominence"]:
                out[-1] = p
            continue
        out.append(p)
    return out


def _allowed(band, counts):
    """Jedes 'req'-Element muss in der Summenformel vorkommen; 'O2' = mindestens 2 O, 'Cl|Br' = eines davon."""
    if counts is None:
        return True
    def ok(tok):
        el, n = re.fullmatch(r"([A-Z][a-z]?)(\d*)", tok).groups()
        return counts.get(el, 0) >= int(n or 1)
    return all(any(ok(t) for t in r.split("|")) for r in band.get("req", []))


def _present(pk, spec):
    """spec = [lo, hi] oder [lo, hi, flags]; flags: b = breite Bande, s = stark (rel. Intensität ≥ 0.3),
    w = auch schwache Peaks zählen (pk ist dann die empfindliche Liste)."""
    lo, hi, flags = (list(spec) + [""])[:3]
    return any(lo <= q["cm-1"] <= hi and ("b" not in flags or q["shape"] == "broad")
               and ("s" not in flags or q["rel_int"] >= 0.3) for q in pk)


def assign(pk, bands, counts=None, gas=False, weak=None):
    """Kandidaten je Peak, sortiert nach Plausibilität (Partnerbanden, Ausschlüsse, Intensität, Lage).
    weak: empfindlichere Peakliste für Partner mit Flag w (z. B. schwaches Aldehyd-Fermi-Dublett) –
    nur gezielt, weil sie im Rauschen überall etwas findet."""
    weak = weak or pk
    for p in pk:
        cands = []
        for b in bands:
            hi = b["hi"] + (b.get("gas", 0) if gas else 0)
            if not (b["lo"] <= p["cm-1"] <= hi and b["shape"] in ("any", p["shape"]) and _allowed(b, counts)):
                continue
            score, partner = 0.0, None
            partners = b.get("gas_partner") if gas and "gas_partner" in b else b.get("partner")
            if partners:
                partner = all(_present(weak if "w" in (sp[2:] or [""])[0] else pk, sp) for sp in partners)
            if b.get("excl") and any(_present(weak if "w" in (sp[2:] or [""])[0] else pk, sp) for sp in b["excl"]):
                partner = False  # Widerspruch: eine Bande ist da, die es bei dieser Gruppe nicht gäbe
            if partner is not None:
                score += 1 if partner else -1
            if b["int"] == "s" and p["rel_int"] < 0.1:
                score -= 0.5
            elif b["int"] == "w" and p["rel_int"] > 0.5:
                score -= 1.5  # starke Bande ist keine Ober-/Kombinationsbande o. ä.
            if counts is None and any(re.match(r"(S|P|Si|B|F|Cl|Br|I)\d*$", t) for r in b.get("req", [])
                                      for t in r.split("|")):
                score -= 0.4  # ohne Summenformel: seltene Heteroatome hinter C/H/N/O-Gruppen einordnen
            # Nähe zur Bandenmitte als Gleichstandsauflöser (max. +0.3)
            score += 0.3 * max(0.0, 1 - abs(p["cm-1"] - (b["lo"] + hi) / 2) / ((hi - b["lo"]) / 2 or 1))
            cands.append({"group": b["group"], "note": b.get("note", ""), "partner": partner, "score": round(score, 2)})
        p["candidates"] = sorted(cands, key=lambda c: -c["score"])
    return pk


def absence(pk, xs):
    return [f"keine Peaks bei {lo}-{hi} cm-1 → {name} unwahrscheinlich"
            for name, lo, hi in ABSENCE
            if xs[0] <= lo and hi <= xs[-1]
            and not any(lo - p["fwhm"] / 2 <= p["cm-1"] <= hi + p["fwhm"] / 2 for p in pk)]  # breite Banden ragen hinein


def notes(state, counts, groups=None):
    """Hinweise zu Probenpräparation und zu Elementen, die IR (und das Gruppenmodell) schlecht erfasst."""
    st, out = (state or "").upper(), []
    if "SPLIT" in st and "MULL" in st:
        out.append("Split-Mull: meist Fluorolube oberhalb ~1360 cm-1 und Nujol darunter – Einbettmittel-Banden "
                   "(Nujol 2850-2960, 1460, 1377, 720; Fluorolube 1100-1300, < 1000) nicht der Probe zuordnen")
    elif "MULL" in st or "NUJOL" in st:
        out.append("Nujol-Mull: Banden bei 2850-2960, ~1460, ~1377 und ~720 cm-1 stammen (teilweise) vom Öl")
    if "KBR" in st:
        out.append("KBr-Pressling: breite Bande ~3400 und ~1640 cm-1 kann Feuchtigkeit sein")
    if groups and counts:  # Atombilanz: Heteroatom laut Formel, aber keine passende Gruppe erkannt
        p = {g["group"]: g["p"] for g in groups}
        if counts.get("N") and not any(v >= 0.3 for g, v in p.items() if any(
                k in g for k in ("Amin", "Amid", "Nitril", "Nitro", "Heteroaromat", "Imin", "Isocyanat"))):
            out.append("N laut Summenformel, aber keine N-Gruppe erkannt: Amin (auch als Ammoniumsalz: breites "
                       "Kontinuum 2400-3200, ~1500-1600), Heteroaromat, Amid oder N-Oxid gezielt prüfen")
    if counts:
        weak = [f"{el} ({n})" for el, n in (("Cl", "C-Cl"), ("Br", "C-Br"), ("I", "C-I"), ("F", "C-F"),
                                             ("S", "S-H/C-S")) if counts.get(el)]
        if weak:
            out.append(f"Summenformel enthält {', '.join(weak)}: diese Banden liegen meist unter 800 cm-1 bzw. sind "
                       "schwach; C-Cl/C-Br/C-I werden daher aus der Summenformel abgeleitet (außer Gegenion eines Aminsalzes "
                       "oder Sulfonylchlorid), ihre Lage im Molekül nur aus Fingerprint-Details, MS oder NMR")
    return out


def analyze(path, min_prom=0.05, formula_=None, model_path=None, baseline=None, **pre):
    """baseline: True/False erzwingt bzw. verbietet die Grundlinienkorrektur, None korrigiert bei schräger Grundlinie."""
    auto = baseline is None and tilt(*load(path, ytype=pre.get("ytype", "auto"))[:2]) > TILT_MAX
    xs, ys, m = load(path, baseline=bool(baseline or auto), **pre)
    f = formula_
    if f:
        check_formula(f)
    # MOLFORM der Datei bewusst nicht nutzen: Blindproben sollen nichts verraten
    gas = is_gas(m["STATE"])
    pk = assign(peaks(xs, ys, min_prom), _bands(), formula(f) if f else None, gas, peaks(xs, ys, min(min_prom, 0.02)))
    res = {"title": m["TITLE"], "state": m["STATE"], "range_cm-1": [round(xs[0]), round(xs[-1])],
           "groups": fg_predict(xs, ys, gas, None, f, model_path),
           "peaks": pk, "absent": absence(pk, xs)}
    rerank(pk, res["groups"])
    label_evidence(res["groups"], pk)
    res["notes"] = notes(m["STATE"], formula(f) if f else None, res["groups"])
    if pre.get("atr") and not model_path:
        res["notes"].append("--atr verschlechtert die Gruppenerkennung: das Modell ist auf ATR-Rohdaten trainiert, ohne --atr auswerten")
    if auto:
        res["notes"].append("Schräge Grundlinie erkannt und automatisch korrigiert (abschalten: --no-baseline)")
    if model_path:
        res["model"] = os.path.basename(model_path)
        res["notes"].append(f"Gruppenmodell: {res['model']}. Modellwerte sind keine gesicherte Identifizierung.")
    p = {g["group"]: g["p"] for g in res["groups"]}  # Ausschluss nicht melden, wenn das Gesamtspektrum dagegen spricht
    res["absent"] = [a for a in res["absent"] if not ("O-H/N-H" in a and p.get("O-H oder N-H", 0) >= 0.5
                                                      or "C=O" in a and p.get("Aldehyd/Keton/Ester/Säure (C=O)", 0) >= 0.5
                                                      or "C≡N" in a and max(p.get(g, 0) for g in FG_REGIONS[2][3]) >= 0.5)]
    if f:
        res["formula"], res["DBE"] = f, dbe(f)
    return res


# ---------------------------------------------------------------- Vergleich und Bibliothek

def to_grid(xs, ys):
    """Lineare Interpolation aufs Vergleichsraster; None außerhalb des Messbereichs."""
    out, j = [], 0
    for k in range(GRID_LO, GRID_HI + 1, GRID_STEP):
        if k < xs[0] or k > xs[-1]:
            out.append(None)
            continue
        while xs[j + 1] < k:
            j += 1
        x0, x1 = xs[j], xs[j + 1]
        out.append(ys[j] + (ys[j + 1] - ys[j]) * (k - x0) / ((x1 - x0) or 1))
    return out


FG_WIN, FG_STRIDE = 4, 2  # Gruppenmodell: 16-cm-1-Fenster im 8-cm-1-Abstand (im Vergleich mit 24/48 cm-1 am besten)
FG_MODEL = os.environ.get("IR_FG_MODEL") or os.path.join(ROOT, "data", "fg_model.json")  # Umgebungsvariable: für Tests


def fg_windows():
    n = (GRID_HI - GRID_LO) // GRID_STEP + 1
    return [(i, min(i + FG_WIN, n)) for i in range(0, n - FG_STRIDE, FG_STRIDE)]


# Bandentabellen-Eintrag -> Gruppe des Modells (Stichwort im Bandennamen, Groß-/Kleinschreibung beachtet)
FG_KEYS = {"Alkohol (O-H)": ["Alkohol"], "Phenol (O-H)": ["Phenol"], "Carbonsäure": ["Carbonsäure"],
           "Ester/Lacton": ["Ester", "ester", "Lacton"], "Keton": ["Keton", "Chinon"], "Aldehyd": ["Aldehyd"],
           "Amid": ["Amid", "Imid", "Lactam"], "Amin primär (NH2)": ["Amin primär", "NH2 Amin", "N-H Wagging", "aliphatisches Amin", "aromatisches Amin"],
           "Amin sekundär (NH)": ["Amin sekundär", "aliphatisches Amin", "aromatisches Amin"],
           "Amin tertiär": ["aliphatisches Amin", "aromatisches Amin"],
           "Nitril": ["Nitril"], "Nitro": ["Nitro"], "Alken (C=C)": ["Alken", "Vinyl ("], "Alkin (C≡C)": ["Alkin", "≡C-H Biegung"],
           "Benzolring": ["Aromat "], "Heteroaromat": ["Heteroaromat", "Furan", "Thiophen", "Pyridin", "Pyrrol"],
           "Ether aliphatisch": ["Ether (aliphatisch)"], "Aryl-Ether": ["Aryl-Alkyl-Ether"], "Anhydrid": ["Anhydrid"],
           "Säurehalogenid": ["Säurehalogenid"], "Isocyanat/Isothiocyanat": ["Isocyanat", "Isothiocyanat"],
           "Thiol (S-H)": ["Thiol"], "Sulfonyl (SO2)": ["SO2"], "Sulfoxid": ["Sulfoxid"], "Carbonat": ["Carbonat"],
           "Imin/Oxim (C=N)": ["Imin", "Oxim"], "C-F": ["C-F"], "C-Cl": ["C-Cl", "Ar-Cl"], "C-Br": ["C-Br"], "C-I": ["C-I"], "Ammoniumsalz (Amin·HX)": ["Ammonium", "Aminsalz"],
           "Epoxid": ["Epoxid"], "CH3": ["CH3"],
           "Aldehyd/Keton/Ester/Säure (C=O)": [" C=O "], "O-H oder N-H": ["O-H ", "N-H "]}
FG_REGIONS = [  # Diagnoseregion, Bandenpräfix, Gruppen, deren Hauptbande dort liegt
    (1650, 1850, "C=O", ["Ester/Lacton", "Keton", "Aldehyd", "Carbonsäure", "Amid", "Anhydrid", "Säurehalogenid"]),
    (3100, 3650, "O-H/N-H", ["Alkohol (O-H)", "Phenol (O-H)", "Amid", "Amin primär (NH2)", "Amin sekundär (NH)"]),
    (2100, 2300, "Dreifachbindung", ["Nitril", "Alkin (C≡C)", "Isocyanat/Isothiocyanat"])]
FG_UMBRELLA = {"Aldehyd/Keton/Ester/Säure (C=O)", "O-H oder N-H"}  # Sammelgruppen: Beleg ja, Umsortieren nein


FG_AMBIGUOUS = {"=C-H Aromat/Alken", "C=N Imin/Oxim/Heteroaromat", "C-H Biegung CH2/CH3"}


def band_fg(name):
    """Gruppen des Modells, für die dieser Bandentabellen-Eintrag spricht (leer bei mehrdeutigen Einträgen)."""
    if name in FG_AMBIGUOUS:
        return []
    return [g for g, keys in FG_KEYS.items() if any(k in " " + name for k in keys)]


def label_evidence(groups, pk):
    """Belegbanden je Gruppe: Peaks aus den stärksten Modellmerkmalen (bzw. starke Peaks bei p ≥ 0,5), deren
    Zuordnung nach dem Umsortieren zur Gruppe passt – mit dem passenden Bandennamen."""
    sure = {x for g in groups if g["p"] >= 0.5 for x in g["hits"]}
    for g in groups:
        ev, hits = {}, set(g["hits"]) | (sure if g["group"] in FG_UMBRELLA else set())
        for q in pk:
            ok = [c for k, c in enumerate(q["candidates"])
                  if g["group"] in band_fg(c["group"]) and (k == 0 or c["score"] > 0)]
            if g["group"] in FG_UMBRELLA:  # Sammelgruppe: die wahrscheinlichste Einzelgruppe nennen
                ok.sort(key=lambda c: -c.get("fg_p", 0))
            name = ok[0]["group"] if ok else None
            if name and (q["cm-1"] in hits or q["rel_int"] >= 0.3 and g["p"] >= 0.5):
                ev[q["cm-1"]] = name
        g["evidence"] = [{"cm-1": k, "band": v} for k, v in sorted(ev.items(), reverse=True)]
    for g in groups:
        del g["hits"]
    return groups


def rerank(pk, groups, weight=5.0):
    """Peak-Kandidaten mit der Gruppenwahrscheinlichkeit des Gesamtspektrums gewichten (fg_p, Score ±weight/2)."""
    prob = {g["group"]: g["p"] for g in groups}
    for q in pk:
        for c in q["candidates"]:
            ps = [prob[g] for g in band_fg(c["group"]) if g in prob and g not in FG_UMBRELLA]
            if ps and BAND_INT.get(c["group"]) == "w" and q["rel_int"] > 0.5:
                ps = []  # starke Bande: kein Bonus für Ober-/Kombinationsbanden u. ä.
            if ps:
                c["fg_p"] = max(ps)
                c["score"] = round(c["score"] + weight * (max(ps) - 0.5), 2)
            elif prob:
                c["score"] = round(c["score"] - weight / 4, 2)  # seltene Gruppe ohne Modell: nur nachrangig
        q["candidates"].sort(key=lambda c: -c["score"])
    # Gruppe laut Gesamtspektrum sicher, aber ihre Bande liegt außerhalb der Tabellenbereiche:
    # der stärksten Bande der Diagnoseregion als Kandidat mit "Lage atypisch" anbieten
    for lo, hi, label, groups in FG_REGIONS:
        reg = [q for q in pk if lo <= q["cm-1"] <= hi and q["rel_int"] >= 0.2]
        if not reg:
            continue
        q = max(reg, key=lambda q: q["rel_int"])
        for g in groups:
            if prob.get(g, 0) >= 0.7 and not any(g in band_fg(c["group"]) for c in q["candidates"]):
                q["candidates"].append({"group": f"{label} {g} (Lage atypisch)", "note": "laut Gesamtspektrum vorhanden",
                                        "partner": None, "fg_p": prob[g],
                                        "score": round(weight * (prob[g] - 0.5) - 0.5, 2)})
        q["candidates"].sort(key=lambda c: -c["score"])
    return pk


def _bands():
    with open(BANDS, encoding="utf-8") as source:
        return json.load(source)


BAND_INT = {b["group"]: b["int"] for b in _bands()}


def fg_features(xs, ys, gas=False, pk=None):
    """Merkmale fürs Gruppenmodell: (1) Maximum der normierten Absorbanz je Fenster (außerhalb des Messbereichs 0),
    (2) je Bandentabellen-Eintrag die beste Zuordnungsbewertung (Partner/Ausschlüsse eingerechnet; 0 = kein Peak),
    (3) Gasphasen-Flag. pk: bereits ohne Summenformel zugeordnete Peaks (sonst hier berechnet)."""
    g = [v or 0.0 for v in to_grid(xs, ys)]
    if pk is None:
        pk = assign(peaks(xs, ys), _bands(), None, gas, peaks(xs, ys, 0.02))
    best = {}
    for q in pk:
        for c in q["candidates"]:
            v = min(1.0, max(0.05, (c["score"] + 1.5) / 3)) * min(1.0, 0.3 + q["rel_int"])
            best[c["group"]] = max(best.get(c["group"], 0.0), v)
    return ([max(g[a:b]) for a, b in fg_windows()] + [best.get(b["group"], 0.0) for b in _bands()]
            + [1.0 if gas else 0.0])


def _fg_net(net, f):
    """Ein Netz: ReLU-Schicht, logistische Ausgabe je Gruppe. Liefert Logits und eine Funktion, die für Gruppe g
    Gradient mal Eingabe je Merkmal berechnet (Beitrag zur Entscheidung)."""
    nz = [(i, v) for i, v in enumerate(f) if v]
    a = [b + sum(net["W1"][i][h] * v for i, v in nz) for h, b in enumerate(net["b1"])]
    on = [h for h in range(len(a)) if a[h] > 0]
    z = [b + sum(net["W2"][h][g] * a[h] for h in on) for g, b in enumerate(net["b2"])]

    def contrib(g):
        out = [0.0] * len(f)
        for i, v in nz:
            out[i] = v * sum(net["W1"][i][h] * net["W2"][h][g] for h in on)
        return out
    return z, contrib


def fg_formula_rule(ps, counts):
    """C-Cl/C-Br/C-I aus der Summenformel: In 7100 NIST-Verbindungen mit Cl/Br/I hatten ~99 % eine C-X-Bindung,
    außer das Halogen ist Gegenion eines Aminsalzes oder (Cl) Teil eines Sulfonylchlorids. Das IR allein erkennt
    C-Br kaum (Banden < 700 cm-1). C-F ist ausgenommen: die Gruppe meint aliphatisches C-F, Aryl-F ist häufig."""
    out = {}
    for x in ("Cl", "Br", "I"):
        g = "C-" + x
        if not counts or not counts.get(x) or g not in ps:
            continue
        p = 0.97
        if counts.get("N"):
            p *= 1 - ps.get("Ammoniumsalz (Amin·HX)", 0) * (1 if counts[x] == 1 else 0.5)
        if x == "Cl" and counts.get("S") and counts[x] == 1 and not counts.get("N"):
            # Sulfonylchlorid oder Sulfon/Sulfonat mit C-Cl: aus dem IR nicht sicher zu trennen → nur halb abschwächen
            p *= 1 - 0.5 * ps.get("Sulfonyl (SO2)", 0)
        out[g] = p
    return out


# Mindestbedarf (O, N, DBE) je Gruppe. Teilen sich zwei Gruppen Atome (Epoxid/Ether, Anhydrid/Ester, Benzo-Heteroaromat),
# zählt der gemeinsame Teil nur einmal; ein Aminsalz HX senkt die DBE der Formel um 1.
FG_NEED = {"Ammoniumsalz (Amin·HX)": (0, 1, -1), "Alkohol (O-H)": (1, 0, 0), "Phenol (O-H)": (1, 0, 0),
           "Carbonsäure": (2, 0, 1), "Ester/Lacton": (2, 0, 1), "Keton": (1, 0, 1), "Aldehyd": (1, 0, 1), "Amid": (1, 1, 1),
           "Amin primär (NH2)": (0, 1, 0), "Amin sekundär (NH)": (0, 1, 0), "Amin tertiär": (0, 1, 0), "Nitril": (0, 1, 2),
           "Nitro": (2, 1, 1), "Alken (C=C)": (0, 0, 1), "Alkin (C≡C)": (0, 0, 2), "Benzolring": (0, 0, 4),
           "Heteroaromat": (0, 0, 2), "Ether aliphatisch": (1, 0, 0), "Aryl-Ether": (1, 0, 0), "Anhydrid": (1, 0, 1),
           "Säurehalogenid": (1, 0, 1), "Isocyanat/Isothiocyanat": (0, 1, 2), "Sulfonyl (SO2)": (2, 0, 0), "Sulfoxid": (1, 0, 0),
           "Carbonat": (3, 0, 1), "Imin/Oxim (C=N)": (0, 1, 1), "Epoxid": (0, 0, 1)}
FG_S = ("Thiol (S-H)", "Sulfonyl (SO2)", "Sulfoxid")
# Gewicht für "Element steht in der Formel, aber keine erkannte Gruppe enthält es". Anteil im NIST-Trainingsteil
# O 0,086, N 0,085, S 0,059, F 0,033; mal 3, weil große Moleküle öfter Unerklärtes enthalten (auf Chemotion-Validierung gewählt).
FG_UNEXPLAINED = {"O": 0.26, "N": 0.26, "S": 0.18, "F": 0.10}
FG_PARENT = {"Aldehyd/Keton/Ester/Säure (C=O)": ("Carbonsäure", "Ester/Lacton", "Keton", "Aldehyd", "Amid", "Anhydrid",
                                                "Säurehalogenid", "Carbonat"),
             "O-H oder N-H": ("Alkohol (O-H)", "Phenol (O-H)", "Carbonsäure", "Amin primär (NH2)", "Amin sekundär (NH)")}


def fg_formula_bayes(ps, f, req):
    """Modellwerte mit der Summenformel verrechnen (Bayes): über alle Gruppenkombinationen summieren, dabei solche
    abwerten, die mehr O, N oder DBE brauchen, als die Formel hat, oder die O/N/S/F der Formel unerklärt lassen."""
    c, over = formula(f), 0.02
    ps = {g: p if _allowed({"req": req.get(g, [])}, c) else 0.0 for g, p in ps.items()}
    have = (c.get("O", 0), c.get("N", 0), dbe(f))
    todo = [g for g in FG_NEED if ps.get(g, 0) > 1e-4]

    def weight(forced=None):
        states = {(0, 0, 0, bool(forced in FG_S)): 1.0}  # (O, N, DBE, S erklärt) -> Gewicht
        for g in todo + [g for g in FG_S[:1] if ps.get(g, 0) > 1e-4]:
            p, need, new = 1.0 if g == forced else min(ps[g], 0.9995), FG_NEED.get(g, (0, 0, 0)), {}
            for k, w in states.items():
                if p < 1:
                    new[k] = new.get(k, 0) + w * (1 - p)
                k = (*(min(a + b, h + 1) for a, b, h in zip(k, need, have)), k[3] or g in FG_S)
                new[k] = new.get(k, 0) + w * p
            states = new
        total = 0.0
        for k, w in states.items():
            for a, h in zip(k, have):
                if a > h:
                    w *= over
            for el, seen in (("O", k[0] or forced == "Epoxid"), ("N", k[1]), ("S", k[3])):
                if c.get(el) and not seen:
                    w *= FG_UNEXPLAINED[el]
            total += w
        return total
    z = weight()
    out = dict(ps)
    for g in todo + [g for g in FG_S[:1] if ps.get(g, 0) > 1e-4]:
        out[g] = min(1.0, ps[g] * weight(g) / z)
    if c.get("F") and "C-F" in ps:
        out["C-F"] = ps["C-F"] / (ps["C-F"] + (1 - ps["C-F"]) * FG_UNEXPLAINED["F"])
    return out


def fg_combine(ps, f, req):
    """Endgültige Gruppenwerte aus Modell und (falls bekannt) Summenformel. Liefert (Werte, aus der Formel abgeleitete)."""
    rule = {}
    if f:
        ps = fg_formula_bayes(ps, f, req)
        rule = fg_formula_rule(ps, formula(f))
        ps.update({g: max(ps[g], p) for g, p in rule.items()})
    for parent, children in FG_PARENT.items():  # ein Ester ist auch ein C=O: Sammelgruppe nie unter der Einzelgruppe
        if parent in ps:
            ps = {**ps, parent: max(ps[parent], *(ps.get(g, 0) for g in children))}
    return ps, rule


def fg_predict(xs, ys, gas, pk, formula_=None, model_path=None):
    """Wahrscheinlichkeit je funktioneller Gruppe (gelerntes Modell aus NIST-Spektren bekannter Struktur)
    mit den Peaks, die am stärksten dafür sprechen. pk: Peaks mit Zuordnung (ohne Summenformel);
    formula_: Summenformel – Gruppen ohne nötige Elemente entfallen, die übrigen werden damit verrechnet."""
    counts = formula(formula_) if formula_ else None
    if model_path and not os.path.isfile(model_path):
        sys.exit(f"Gruppenmodell fehlt: {model_path}")
    if not os.path.exists(model_path or FG_MODEL):
        return []
    with open(model_path or FG_MODEL, encoding="utf-8") as source:
        model = json.load(source)
    ys = bridge_co2(xs, ys)
    if pk is None:
        pk = assign(peaks(xs, ys), _bands(), None, gas, peaks(xs, ys, 0.02))  # wie im Training: ohne Formel
    f, win, bands = fg_features(xs, ys, gas, pk), fg_windows(), [b["group"] for b in _bands()]
    if model_path and len(f) != model["features"][-1]:
        sys.exit("Das gewählte Gruppenmodell passt nicht zur Bandentabelle.")
    if len(f) != model["features"][-1]:
        return []  # Modell passt nicht zur Bandentabelle: neu trainieren (tools/fg_train.py)
    runs = [_fg_net(net, f) for net in model["nets"]]
    ps = {g: sum(1 / (1 + math.exp(-max(-30, min(30, z[j])))) for z, _ in runs) / len(runs)
          for j, g in enumerate(model["groups"])}
    ps, rule = fg_combine(ps, formula_, model["req"])
    out = []
    for j, g in enumerate(model["groups"]):
        if g in rule:
            hit = sorted({q["cm-1"] for q in pk if any(g in band_fg(c["group"]) for c in q["candidates"])})
            out.append({"group": g, "p": round(ps[g], 2), "hits": hit, "source": "Summenformel",
                        "test_precision": model["metrics"][g]["precision"], "test_recall": model["metrics"][g]["recall"]})
            continue
        if not _allowed({"req": model["req"][g]}, counts) or model["metrics"][g]["recall"] < 0.2 and not counts:
            continue  # fehlende Elemente / aus dem Spektrum allein kaum erkannt (z. B. Thiol): nur Bandentabelle
        p = ps[g]
        if p < 0.3:  # Belege nur für mögliche Gruppen berechnen (spart Zeit)
            out.append({"group": g, "p": round(p, 2), "hits": [], "test_precision": model["metrics"][g]["precision"],
                        "test_recall": model["metrics"][g]["recall"]})
            continue
        cs = [c(j) for _, c in runs]
        contrib = [sum(c[i] for c in cs) / len(cs) for i in range(len(f))]
        hit = set()  # Peaks in den Merkmalen, die am stärksten für die Gruppe sprechen
        for i in sorted(range(len(contrib)), key=lambda i: -contrib[i])[:8]:
            if contrib[i] < 0.3:
                break
            if i < len(win):
                lo, hi = GRID_LO + win[i][0] * GRID_STEP, GRID_LO + (win[i][1] - 1) * GRID_STEP
                hit |= {q["cm-1"] for q in pk if lo <= q["cm-1"] <= hi}
            elif i < len(win) + len(bands):
                hit |= {q["cm-1"] for q in pk if any(c["group"] == bands[i - len(win)] for c in q["candidates"])}
        mt = model["metrics"][g]
        out.append({"group": g, "p": round(p, 2), "hits": sorted(hit),
                    "test_precision": mt["precision"], "test_recall": mt["recall"]})
    return sorted(out, key=lambda r: -r["p"])


def similarity(a, b):
    """Pearson-Korrelation zweier Rastervektoren über den gemeinsamen Bereich (ohne CO2-Region)."""
    pairs = [(u, v) for k, (u, v) in zip(range(GRID_LO, GRID_HI + 1, GRID_STEP), zip(a, b))
             if u is not None and v is not None and not CO2[0] <= k <= CO2[1]]
    if len(pairs) < 50:
        return 0.0
    n = len(pairs)
    ma, mb = sum(u for u, _ in pairs) / n, sum(v for _, v in pairs) / n
    cov = sum((u - ma) * (v - mb) for u, v in pairs)
    va, vb = sum((u - ma) ** 2 for u, _ in pairs), sum((v - mb) ** 2 for _, v in pairs)
    return cov / math.sqrt(va * vb) if va and vb else 0.0


def match_peaks(pa, pb, tol=15):
    """Peaks von a, die in b (±tol) vorkommen, und die übrigen beider Seiten."""
    used, pairs = set(), []
    for p in pa:
        best = min((q for q in pb if id(q) not in used and abs(q["cm-1"] - p["cm-1"]) <= tol),
                   key=lambda q: abs(q["cm-1"] - p["cm-1"]), default=None)
        if best:
            used.add(id(best))
            pairs.append((p["cm-1"], best["cm-1"]))
    ma = {a for a, _ in pairs}
    return pairs, [p["cm-1"] for p in pa if p["cm-1"] not in ma], [q["cm-1"] for q in pb if id(q) not in used]


def phase(state):
    """Grobe Phase aus dem JCAMP-STATE: Gas, Lösung, Flüssigkeit, Feststoff oder ''."""
    u = state.upper()
    for name, keys in (("Gas", ("GAS", "VAPOR")), ("Lösung", ("SOLUTION", " IN CCL4", " IN CS2", " IN CHCL3")),
                       ("Feststoff", ("SOLID", "KBR", "MULL", "NUJOL", "PELLET", "CRYSTAL")),
                       ("Flüssigkeit", ("LIQUID", "NEAT", "FILM"))):
        if any(k in u for k in keys):
            return name
    return ""


def _compare(xa, ya, ma, xb, yb, mb, min_prom=0.05):
    pa, pb = peaks(xa, ya, min_prom), peaks(xb, yb, min_prom)
    pairs, only_a, only_b = match_peaks(pa, pb)
    fa, fb = phase(ma["STATE"]), phase(mb["STATE"])
    warn = f"Zustände verschieden ({fa} vs. {fb}): Banden können verschoben sein" if fa and fb and fa != fb else ""
    return {"state_a": ma["STATE"], "state_b": mb["STATE"],
            "similarity": round(similarity(fingerprint(to_grid(xa, ya)), fingerprint(to_grid(xb, yb))), 3),
            "matched": pairs, "only_a": only_a, "only_b": only_b, "warning": warn}


def is_id(s):
    return bool(re.fullmatch(r"\d+-\d\d-\d|[A-Z]\d{5,}", s))


def compare(a, b, min_prom=0.05, out=None, **pre):
    """a = Probe (Vorverarbeitung pre), b = Referenzdatei oder CAS-Nummer (dann alle NIST-Spektren der Substanz)."""
    xa, ya, ma = load(a, **pre)
    if os.path.exists(b) or not is_id(b):
        xb, yb, mb = load(b)
        return {"a": ma["TITLE"] or a, "b": mb["TITLE"] or b, **_compare(xa, ya, ma, xb, yb, mb, min_prom)}
    spectra, texts, skipped = [], {}, []
    for i in range(10):
        try:
            d = _nist_ir(b, i)
        except RuntimeError:
            if not spectra:
                raise
            skipped.append(f"Index {i}: NIST-Fehlerseite")
            break
        if d is None:
            break
        try:
            xb, yb, mb = parse(d) if d else (None, None, None)
        except (SystemExit, ValueError, IndexError, ZeroDivisionError):
            mb = None
        if mb is None:
            skipped.append(f"Index {i}: {'nur Bild, keine Daten' if not d else 'nicht lesbar'}")
            continue
        r = _compare(xa, ya, ma, xb, yb, mb, min_prom)
        spectra.append({"index": i, "title": mb["TITLE"], **r})
        texts[i] = d
    if not spectra:
        sys.exit(f"Kein auswertbares IR-Spektrum für {b} bei NIST" + (f" ({'; '.join(skipped)})" if skipped else ""))
    # wie bei search: Korrelation + 0,5 · Peak-Überlappung – r allein bevorzugt oft glatte Gasspektren
    best = max(spectra, key=lambda r: r["similarity"]
               + 0.5 * len(r["matched"]) / max(len(r["matched"]) + len(r["only_a"]) + len(r["only_b"]), 1))
    if out:
        open(out, "w", encoding="utf-8").write(texts[best["index"]])
    return {"a": ma["TITLE"] or a, "b": b, "best_index": best["index"], "spectra": spectra, "skipped": skipped,
            "saved": out}


def library_path():
    # bewusst ohne CLAUDE_PLUGIN_DATA: das ist nur für Hooks gesetzt, nicht für Bash – sonst gäbe es zwei Caches
    return os.environ.get("IR_LIBRARY") or os.path.join(os.path.expanduser("~"), ".cache", "ir-plugin", "library.json")


def library_load(path=None, with_open=False):
    path = path or library_path()
    if not os.path.exists(path):
        return {}
    with open(path, encoding="utf-8") as source:
        lib = json.load(source)
    if with_open:  # nur auf Wunsch: mehr Stoffe, aber schlechtere Rangfolge und ohne kalibrierte Einstufung
        with open(OPEN_LIBRARY, encoding="utf-8") as source:
            for key, entry in json.load(source).items():
                if key not in lib:
                    lib[key] = entry
                else:  # gleicher Stoff im NIST-Cache: als weitere Messung anhängen
                    extra = [entry, *entry.get("measurements", [])]
                    lib[key] = {**lib[key], "measurements": [*lib[key].get("measurements", []), *extra]}
    return lib


def compounds():
    out = []
    for ln in open(COMPOUNDS, encoding="utf-8"):
        if ln.strip() and not ln.startswith("#"):
            name, cas, f = ln.rstrip("\n").split("\t")
            out.append((name, cas, f))
    return out


def library_build(path=None, only=None, workers=3):
    """Lädt alle Verbindungen aus compounds.tsv (bzw. only) von NIST und speichert sie kompakt. Fortsetzbar."""
    from concurrent.futures import ThreadPoolExecutor
    path = path or library_path()
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    lib, bad = library_load(path), []
    todo = [c for c in compounds() if (not only or c[1] in only) and c[1] not in lib]

    def get(c):
        try:
            return c, best_spectrum(c[1])
        except RuntimeError as e:
            return c, e
    with ThreadPoolExecutor(workers) as pool:  # wenige parallele Abrufe: schneller, aber schonend für NIST
        results = pool.map(get, todo)
        for k, ((name, cas, f), txt) in enumerate(results):
            _add(lib, bad, name, cas, f, txt, path)
            if k % 20 == 0:
                _save(lib, path)
                print(f"{k + 1}/{len(todo)} …", file=sys.stderr)
    _save(lib, path)
    return lib, bad


def _save(lib, path):
    with open(path + ".tmp", "w", encoding="utf-8") as out:  # erst fertig schreiben: ein Abbruch darf den Cache nicht zerstören
        json.dump(lib, out, ensure_ascii=False)
    os.replace(path + ".tmp", path)


def _add(lib, bad, name, cas, f, txt, path):
    if isinstance(txt, Exception) or not txt:
        bad.append(f"{name} ({cas}): {txt or 'kein IR-Spektrum bei NIST'}")
        return
    m = meta(txt)
    if m["MOLFORM"] and formula(m["MOLFORM"]) != formula(f):
        bad.append(f"{name} ({cas}): Formel passt nicht – NIST {m['MOLFORM']} ({m['TITLE']}) statt {f}")
        return
    try:
        xs, ys, _ = parse(txt)
    except SystemExit as exc:
        bad.append(f"{name} ({cas}): {exc}")
        return
    lib[cas] = {"name": name, "formula": f, "nist_title": m["TITLE"], "state": m["STATE"],
                "y": [None if v is None else round(v, 3) for v in to_grid(xs, ys)],
                "peaks": [p["cm-1"] for p in peaks(xs, ys)]}


def fingerprint(g):
    """Vergleichsform eines Rastervektors: leicht geglättet (±8 cm-1) und wurzeltransformiert, damit
    gesättigte Banden nicht dominieren und kleine Verschiebungen weniger zählen (im Blindtest am besten)."""
    out = []
    for i, v in enumerate(g):
        w = [x for x in g[max(0, i - 2):i + 3] if x is not None]
        out.append(None if v is None else math.sqrt(max(sum(w) / len(w), 0)))
    return out


def jaccard(pa, pb):
    pairs, _, _ = match_peaks([{"cm-1": c} for c in pa], [{"cm-1": c} for c in pb])
    return len(pairs) / max(len(pa) + len(pb) - len(pairs), 1)


def search(path, top=10, formula_=None, lib=None, peak_focus=False, **pre):
    """Vergleiche jede Messung, behalte pro CAS den besten Treffer für Rang und Abstand."""
    lib = lib if lib is not None else library_load()
    if not lib:
        sys.exit(f"Bibliothek leer ({library_path()}): zuerst `ir.py library build` ausführen")
    xs, ys, m = load(path, **pre)
    fp, pk = fingerprint(to_grid(xs, ys)), [p["cm-1"] for p in peaks(xs, ys)]
    # Fingerprint-Bereich separat bewerten, insbesondere bei unterschiedlichen Messverfahren.
    region = slice((650 - GRID_LO) // GRID_STEP, (1800 - GRID_LO) // GRID_STEP + 1)
    want = check_formula(formula_) if formula_ else None
    hits = []
    for cas, e in lib.items():
        if want and formula(e["formula"]) != want:
            continue
        best = None
        for ref in (e, *e.get("measurements", [])):
            other = fingerprint(ref["y"])
            r, j = similarity(fp, other), jaccard(pk, ref["peaks"])
            score = r + 0.5 * j
            if peak_focus:
                local = similarity(fp[region], other[region])
                score = local + 1.5 * j
            if best is None or score > best[0]:
                hit = {"name": e["name"], "cas": cas, "formula": e["formula"], "state": ref["state"],
                       "score": round(score, 3), "similarity": round(r, 3), "peak_jaccard": round(j, 2)}
                if peak_focus:
                    hit["fingerprint_similarity"] = round(local, 3)
                if "inchikey" in e:
                    hit.update(reference_id=cas, inchikey=e["inchikey"], smiles=e["smiles"])
                    if not re.fullmatch(r"\d+-\d\d-\d", cas):
                        hit["cas"] = None
                if ref.get("source"):
                    hit["source"] = ref["source"]
                best = score, hit
        hits.append(best[1])
    hits.sort(key=lambda h: -h["score"])
    margin = round(hits[0]["score"] - hits[1]["score"], 3) if len(hits) > 1 else None
    # Schwellen aus dem NIST-Blindtest (gleiche Phase, 188 Proben, 487 Referenzen):
    # eindeutig: 81/81 richtig, bei fehlender Substanz 1 % Fehlalarm; wahrscheinlich: 98 % richtig, 9 % Fehlalarm
    top_score = hits[0]["score"] if hits else 0
    if not hits:
        verdict = "keine Referenz mit dieser Summenformel"
    elif margin is None:
        verdict = "nur eine Referenz – " + ("kein überzeugender Treffer" if top_score < 0.8 and not peak_focus
                                            else "Eindeutigkeit nicht beurteilbar")
    elif peak_focus or any(e.get("measurements") or e.get("source") for e in lib.values()):
        verdict = "experimentelle Rangfolge – Sicherheit für diese Suche nicht kalibriert"
    elif top_score >= 1.0 and margin >= 0.2:
        verdict = "eindeutig"
    elif top_score >= 1.0 and margin >= 0.1:
        verdict = "wahrscheinlich (falls die Substanz überhaupt in der Bibliothek ist)"
    elif top_score < 0.8:
        verdict = "kein überzeugender Treffer – Substanz vermutlich nicht in der Bibliothek"
    else:
        verdict = "unsicher – vordere Kandidaten mit compare/Summenformel prüfen"
    return {"query": m["TITLE"] or path, "state": m["STATE"], "library_size": len(lib),
            "margin": margin, "verdict": verdict, "hits": hits[:top]}


# ---------------------------------------------------------------- NIST

def _get(url, tries=3):
    # NIST lehnt den Standard-User-Agent von urllib mit 403 ab
    req = urllib.request.Request(url, headers={"User-Agent": "ir-plugin/0.2"})
    err = None
    for k in range(tries):
        try:
            return urllib.request.urlopen(req, timeout=30).read().decode("utf-8", "replace")
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except OSError as e:
            err = e
        time.sleep(2 ** k)
    raise RuntimeError(f"NIST nicht erreichbar ({err})")


def nist_id(cas):
    """'141-78-6' -> 'C141786'; NIST-IDs (C…, R…, U…) bleiben unverändert."""
    return "C" + cas.replace("-", "") if re.fullmatch(r"\d+-\d\d-\d", cas) else cas


def cas_of(nid):
    d = nid[1:] if nid.startswith("C") and nid[1:].isdigit() else None
    return f"{d[:-3]}-{d[-3:-1]}-{d[-1]}" if d else nid


def _nist_ir(cas, i, tries=4):
    """JCAMP-Text; None nur, wenn NIST ausdrücklich kein Spektrum hat. Fehlerseiten (z. B. "error code: 504"
    mit Status 200) werden wiederholt und enden in RuntimeError."""
    for k in range(tries):
        data = _get(f"{NIST}?JCAMP={nist_id(cas)}&Index={i}&Type=IR")
        if data is None or "Spectrum not found" in data:
            return None
        if "##XYDATA" in data or "##XYPOINTS" in data:
            return data
        if "##TITLE" in data and "##END" in data:
            return ""  # gültiger Eintrag ohne Daten (nur eingescanntes Bild bei NIST)
        time.sleep(2 + 2 * k)
    raise RuntimeError(f"NIST liefert für {cas} nur Fehlerseiten")


def best_spectrum(cas, index=None):
    """Ohne index: erstes Spektrum aus kondensierter Phase (Laborspektren), sonst das erste vorhandene."""
    found = []
    for i in [index] if index is not None else range(8):
        try:
            d = _nist_ir(cas, i)
        except RuntimeError:
            if not found:
                raise
            break  # bereits Geladenes behalten
        if d is None:
            break
        if not d:
            continue
        if index is None:
            try:
                usable = coverage(parse(d)[0]) >= 2000  # Fern-IR-/Teilspektren taugen nicht als Referenz
            except (SystemExit, ValueError, IndexError, ZeroDivisionError):
                usable = False
            if not usable:
                continue
        found.append(d)
        if index is not None or not is_gas(meta(d)["STATE"]):
            break
    return next((x for x in found if not is_gas(meta(x)["STATE"])), found[0] if found else None)


def fetch(cas, out, index=None):
    try:
        d = best_spectrum(cas, index)
    except RuntimeError as e:
        sys.exit(f"{e}; später erneut versuchen")
    if not d:
        sys.exit(f"Kein IR-Spektrum für {cas}{'' if index is None else f' (Index {index})'} bei NIST")
    open(out, "w", encoding="utf-8").write(d)
    m = meta(d)
    print(f"{out}  [{m['TITLE']} | {m['STATE'] or 'Zustand unbekannt'} | {m['MOLFORM']}]")


def _species(page):
    return [{"name": html.unescape(n), "cas": cas_of(i)}
            for i, n in re.findall(r'<li><a href="/cgi/cbook\.cgi\?ID=([A-Z]\d+)&amp;Units=SI[^"]*">([^<]+)</a>', page)]


def isomers(f):
    """Alle Verbindungen dieser Summenformel, für die NIST IR-Spektren hat."""
    page = _get(f"{NIST}?Formula={urllib.parse.quote(f)}&NoIon=on&Units=SI&cIR=on") or ""
    m = re.search(r"CAS Registry Number:</strong> ([\d-]+)", page)
    if m:  # genau ein Treffer: NIST zeigt direkt die Stoffseite
        t = re.search(r"<title>([^<]*)", page)
        return [{"name": html.unescape(t.group(1)) if t else f, "cas": m.group(1)}]
    return _species(page)


def cas_lookup(name):
    page = _get(f"{NIST}?Name={urllib.parse.quote(name)}&Units=SI") or ""
    m = re.search(r"CAS Registry Number:</strong> ([\d-]+)", page)
    if m:
        t = re.search(r"<title>([^<]*)", page)
        return [{"name": html.unescape(t.group(1)) if t else name, "cas": m.group(1)}]
    return _species(page)


# ---------------------------------------------------------------- Plot

def plot_svg(path, out, min_prom=0.05, **pre):
    """Spektrum als SVG (4000 → 400 cm-1, Absorbanz nach oben), Peaks beschriftet."""
    xs, ys, m = load(path, **pre)
    W, H, L, T = 1000, 420, 50, 30
    lo, hi = max(400, xs[0]), min(4000, xs[-1])
    def px(x): return L + (hi - x) / (hi - lo) * (W - L - 20)
    def py(y): return T + y * (H - T - 50)
    pts = " ".join(f"{px(x):.1f},{py(y):.1f}" for x, y in zip(xs, ys) if lo <= x <= hi)
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="sans-serif" font-size="11">',
         '<rect width="100%" height="100%" fill="white"/>',
         f'<text x="{L}" y="18" font-size="13">{html.escape(m["TITLE"] or os.path.basename(path))}'
         f'{" – " + html.escape(m["STATE"][:60]) if m["STATE"] else ""}</text>',
         f'<polyline fill="none" stroke="#1f5fa8" stroke-width="1" points="{pts}"/>',
         f'<line x1="{L}" y1="{H - 50}" x2="{W - 20}" y2="{H - 50}" stroke="black"/>']
    for t in range(int(math.ceil(lo / 500) * 500), int(hi) + 1, 500):
        s.append(f'<line x1="{px(t):.1f}" y1="{H - 50}" x2="{px(t):.1f}" y2="{H - 45}" stroke="black"/>'
                 f'<text x="{px(t):.1f}" y="{H - 32}" text-anchor="middle">{t}</text>')
    s.append(f'<text x="{(W + L) / 2}" y="{H - 12}" text-anchor="middle">Wellenzahl / cm⁻¹</text>')
    for p in peaks(xs, ys, min_prom):
        if lo <= p["cm-1"] <= hi:
            x, y = px(p["cm-1"]), py(p["rel_int"])
            s.append(f'<text x="{x:.1f}" y="{y + 12:.1f}" font-size="9" text-anchor="middle" fill="#b22">{p["cm-1"]}</text>')
    s.append("</svg>")
    open(out, "w", encoding="utf-8").write("\n".join(s))
    return out


# ---------------------------------------------------------------- CLI

def _print_analysis(res):
    print(f"{res['title'] or '(ohne Titel)'} | Zustand: {res['state'] or 'unbekannt'}"
          + (f" | {res['formula']}, DBE={res['DBE']:g}" if "formula" in res else ""))
    for p in res["peaks"]:
        c = "; ".join(x["group"] + {True: " ✓", False: " (Partner fehlt)", None: ""}[x["partner"]]
                      for x in p["candidates"]) or "–"
        print(f"{p['cm-1']:>5} cm-1  {p['shape']:<5} I={p['rel_int']:.2f}  {c}")
    print(*res["absent"], sep="\n")
    for n in res.get("notes", []):
        print("Hinweis: " + n)
    if res["groups"]:
        print("Funktionelle Gruppen (Gesamtspektrum, Modell; Wahrscheinlichkeit – Belegbanden):")
        for g in res["groups"]:
            if g["p"] >= 0.3:
                ev = ", ".join(f"{e['cm-1']} ({e['band']})" for e in g["evidence"]) or ("– (aus Summenformel)" if g.get("source") else "– (Gesamtmuster)")
                print(f"  {'ja  ' if g['p'] >= 0.7 else 'evtl'} {g['p']:.2f}  {g['group']:<32} {ev}")
        no = [g["group"] for g in res["groups"] if g["p"] < 0.1 and g["group"] != "CH3"]
        if no:
            print("  unwahrscheinlich (<0.10): " + ", ".join(no))


def case_prompt(formula=None):
    """Befehl, mit dem Claude Code im Probenordner startet (läuft dort, daher ".")."""
    return "/ir:case ." + (f" {formula}" if formula else "")


CASE_MODEL = "sonnet"  # Modell der Terminal-Sitzung (Alias für die aktuelle Sonnet-Version); Agenten erben es


def terminal_argv(folder, prompt, platform=sys.platform, has_wt=False):
    """argv, das ein neues Terminal im Probenordner öffnet und Claude Code direkt mit /ir:case startet.
    shortcut: nur Windows und macOS; unter Linux gibt es kein einheitliches Terminal → Schritte ausgeben."""
    if platform == "win32":
        inner = ["cmd", "/k", "claude", "--model", CASE_MODEL, prompt]
        # ohne wt: Startordner nur über Popen(cwd=…); ein Pfad im cmd-Befehl würde bei "&" (z. B. "R&D") zerbrechen
        return ["wt", "-d", folder, *inner] if has_wt else ["cmd", "/c", "start", "", *inner]
    if platform == "darwin":
        import shlex
        sh = f"cd {shlex.quote(folder)} && claude --model {CASE_MODEL} {shlex.quote(prompt)}"
        return ["osascript", "-e", 'tell application "Terminal" to do script "%s"' % sh.replace("\\", "\\\\").replace('"', '\\"'),
                "-e", 'tell application "Terminal" to activate']
    return None


def open_terminal(folder, formula=None):
    """Terminal mit Claude Code + /ir:case öffnen; sonst die Schritte zum Abtippen ausgeben."""
    import shutil, subprocess
    if formula and not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", formula):  # geht in eine cmd-Zeile: nur Formelzeichen
        sys.exit(f"Ungültige Summenformel: {formula}")
    folder, prompt = os.path.abspath(folder), case_prompt(formula)
    if not os.path.isdir(folder):
        sys.exit(f"Ordner nicht gefunden: {folder}")
    argv = terminal_argv(folder, prompt, has_wt=bool(shutil.which("wt")))
    if argv:
        try:
            subprocess.Popen(argv, cwd=folder)
            print(f"GEÖFFNET: Claude Code in einem neuen Terminal in {folder}, startet mit: {prompt}")
            return True
        except OSError as e:
            print(f"Terminal ließ sich nicht öffnen ({e}).")
    print("Bitte in einem Terminal ausführen:")
    print(f'  cd "{folder}"')
    print(f'  claude --model {CASE_MODEL} "{prompt}"')
    return False


def _pre(args):
    return {"ytype": args.ytype, "baseline": args.baseline, "atr": args.atr}


def halogen_hint(out):
    """Einordnung des Halogen-Scores nach Messbereich; Zahlen aus den Prüfsätzen (v4/Ergebnisse.md, ROADMAP)."""
    low = out["coverage_cm-1"][0]
    if low > 650:
        lines = [f"Messung beginnt erst bei {low:.0f} cm-1: die C-Br/C-I-Banden sind nicht erfasst, der Score ist ohne Aussagekraft."]
    elif low > 500:
        lines = [f"Messung beginnt bei {low:.0f} cm-1: die C-Br/C-I-Hauptbanden sind nur teilweise erfasst, die Trefferquote sinkt (NIST-Test C-Br: ca. 30 % statt 42 %)."]
    else:
        lines = [f"Messbereich ab {low:.0f} cm-1 deckt die C-Br/C-I-Banden ab."]
    for bond, r in out["results"].items():
        if r["hint"]:
            lines.append(f"{bond}: konservativer Hinweis (Prüfsatz: ca. 60 % der Meldungen echt, ca. 25 % der Fälle erkannt).")
        elif r["exploratory"]:
            lines.append(f"{bond}: explorativer Verdacht (Prüfsatz: nur etwa jede zweite Meldung echt). Mit Summenformel gegenprüfen.")
        else:
            lines.append(f"{bond}: kein Hinweis. Das schließt das Halogen nicht aus (Trefferquote im Test unter 50 %).")
    return "\n".join(lines)


def utf8_output():
    """Umgeleitete Ausgabe ist unter Windows sonst cp1252 und bricht bei ≡, ✓ oder cm⁻¹ ab."""
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--baseline", action="store_true", help="Rubberband-Basislinienkorrektur")
    pre.add_argument("--atr", action="store_true", help="ATR-Korrektur (Bandenintensität ~ 1/Wellenzahl ausgleichen); für search/compare, nicht für analyze: das Gruppenmodell erwartet ATR-Rohdaten")
    pre.add_argument("--ytype", choices=["auto", "abs", "trans"], default="auto", help="Y-Achse erzwingen (CSV)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("analyze", parents=[pre], help="Peaks finden und zuordnen")
    a.add_argument("file"); a.add_argument("--min-prom", type=float, default=0.05)
    a.add_argument("--formula", help="Summenformel: filtert Gruppen nach Elementen, berechnet DBE")
    a.add_argument("--no-baseline", action="store_true", help="automatische Grundlinienkorrektur bei schräger Grundlinie abschalten")
    a.add_argument("--json", action="store_true")
    a.add_argument("--model", help="Alternatives Gruppenmodell (JSON)")
    a.add_argument("--atr-model", action="store_true", help="Lokales ATR-Modell auf unkorrigierter Messung")
    a.add_argument("--atr-model-v2", action="store_true", help="Wie --atr-model, aber mit zusätzlichen Chemotion-Spektren trainiert (modell-gruppen.json)")
    c = sub.add_parser("compare", parents=[pre], help="Probe (a) mit Referenz (b) vergleichen")
    c.add_argument("a"); c.add_argument("b", help="Referenzdatei oder CAS-Nummer (vergleicht mit allen NIST-Spektren)")
    c.add_argument("-o", default=None, help="bei CAS: bestes NIST-Spektrum hierhin speichern")
    c.add_argument("--json", action="store_true")
    s = sub.add_parser("search", parents=[pre], help="in der lokalen Bibliothek suchen"); s.add_argument("file")
    s.add_argument("--top", type=int, default=10); s.add_argument("--formula"); s.add_argument("--json", action="store_true")
    source = s.add_mutually_exclusive_group()
    source.add_argument("--library", help="Alternative lokale JSON-Bibliothek")
    source.add_argument("--open", action="store_true", help="zusätzlich data/open_library.json durchsuchen (mehr Stoffe, Einstufung nicht kalibriert)")
    source.add_argument("--extended", action="store_true", help="Erweiterte lokale Bibliothek mit Mehrfachmessungen")
    s.add_argument("--peak-focus", action="store_true", help="Fingerprint-Bereich und Peakübereinstimmung stärker gewichten")
    lb = sub.add_parser("library", help="Referenzbibliothek verwalten")
    lb.add_argument("action", choices=["build", "info"]); lb.add_argument("--path")
    f = sub.add_parser("fetch", help="NIST-Spektrum laden"); f.add_argument("cas"); f.add_argument("-o", default=None)
    f.add_argument("--index", type=int, default=None, help="bestimmtes NIST-Spektrum statt Auto-Auswahl")
    i = sub.add_parser("isomers", help="NIST-Verbindungen mit IR-Spektrum zu einer Summenformel"); i.add_argument("formula")
    n = sub.add_parser("cas", help="CAS-Nummer per Name bei NIST suchen"); n.add_argument("name")
    p = sub.add_parser("plot", parents=[pre], help="Spektrum als SVG"); p.add_argument("file"); p.add_argument("-o", default=None)
    t = sub.add_parser("terminal", help="Claude Code in einem neuen Terminal im Probenordner mit /ir:case starten")
    t.add_argument("folder"); t.add_argument("--formula")
    h = sub.add_parser("halogen", help="C-Br/C-I-Score (opt-in, braucht ir-daten-neu und scikit-learn)")
    h.add_argument("file"); h.add_argument("--atr", action="store_true", help="bekanntes ATR-Spektrum: geprüftes br3-Modell für C-Br")
    h.add_argument("--ytype", choices=["auto", "abs", "trans"], default="auto")
    args = ap.parse_args(argv)
    data_root = os.environ.get("IR_DATA_DIR") or os.path.abspath(os.path.join(ROOT, "..", "ir-daten-neu"))
    if args.cmd == "analyze" and (args.atr_model or args.atr_model_v2):
        if args.atr_model and args.atr_model_v2:
            ap.error("--atr-model und --atr-model-v2 schließen sich aus")
        if args.atr or args.model:
            ap.error("--atr-model erwartet die Rohmessung ohne --atr und ohne weiteres --model")
        args.model = os.path.join(data_root, "modell-gruppen.json" if args.atr_model_v2 else "modell-neu.json")
    if args.cmd == "search" and args.extended:
        args.library = os.path.join(data_root, "erweitert.json")

    if args.cmd == "halogen":
        script = os.path.join(data_root, "halogen", "modell", "v4", "predict.py")
        if not os.path.isfile(script):
            sys.exit(f"Halogenmodell fehlt: {script}")
        exes = [os.path.join(data_root, v, *(("Scripts", "python.exe") if os.name == "nt" else ("bin", "python")))
                for v in ("venv-train", "venv")]
        exe = next((e for e in exes if os.path.isfile(e) and not subprocess.run([e, "-c", "import sklearn"], capture_output=True).returncode),
                   sys.executable)
        cmd = [exe, script, args.file, "--ir-repo", ROOT, "--ytype", args.ytype]
        done = subprocess.run(cmd + (["--atr"] if args.atr else []), capture_output=True, text=True, encoding="utf-8",
                              env={**os.environ, "PYTHONUTF8": "1"})
        if done.returncode:
            sys.exit(done.stderr or done.stdout)
        print(halogen_hint(json.loads(done.stdout)) + "\n\n" + done.stdout)
        return

    if args.cmd == "terminal":
        return open_terminal(args.folder, args.formula)

    if args.cmd == "fetch":
        return fetch(args.cas, args.o or f"{args.cas}.jdx", args.index)
    if args.cmd in ("isomers", "cas"):
        try:
            res = isomers(args.formula) if args.cmd == "isomers" else cas_lookup(args.name)
        except RuntimeError as e:
            sys.exit(str(e))
        for r in res:
            print(f"{r['cas']:<14} {r['name']}")
        if not res:
            print("keine Treffer")
        return res
    if args.cmd == "plot":
        print(plot_svg(args.file, args.o or os.path.splitext(args.file)[0] + ".svg", **_pre(args)))
        return
    if args.cmd == "library":
        if args.action == "info":
            lib = library_load(args.path)
            print(f"{library_path() if not args.path else args.path}: {len(lib)} Spektren "
                  f"(Liste: {len(compounds())} Verbindungen)")
            return lib
        lib, bad = library_build(args.path)
        print(f"{len(lib)} Spektren in {args.path or library_path()}")
        print(*bad, sep="\n")
        return lib
    if args.cmd == "analyze":
        if args.baseline and args.no_baseline:
            ap.error("--baseline und --no-baseline schließen sich aus")
        baseline = True if args.baseline else False if args.no_baseline or args.atr_model or args.atr_model_v2 else None  # ATR-Modelle: auf Rohdaten trainiert
        res = analyze(args.file, args.min_prom, args.formula, model_path=args.model, **{**_pre(args), "baseline": baseline})
    elif args.cmd == "compare":
        try:
            res = compare(args.a, args.b, out=args.o, **_pre(args))
        except RuntimeError as e:
            sys.exit(str(e))
    else:
        if args.library and not os.path.isfile(args.library):
            sys.exit(f"Bibliothek fehlt: {args.library}")
        res = search(args.file, args.top, args.formula, lib=library_load(args.library, with_open=args.open),
                     peak_focus=args.peak_focus, **_pre(args))
    if getattr(args, "json", False):
        print(json.dumps(res, ensure_ascii=False, indent=1))
    elif args.cmd == "analyze":
        _print_analysis(res)
    elif args.cmd == "compare" and "spectra" in res:
        print(f"{res['a']}  ↔  alle NIST-Spektren von {res['b']}")
        for r in res["spectra"]:
            print(f"  {'*' if r['index'] == res['best_index'] else ' '} Index {r['index']}: r={r['similarity']:.3f}  "
                  f"Peaks {len(r['matched'])}/{len(r['matched']) + len(r['only_a'])}  {r['title']} | {r['state_b'][:60]}")
        for x in res["skipped"]:
            print(f"    übersprungen: {x}")
        bs = next(r for r in res["spectra"] if r["index"] == res["best_index"])
        if bs["warning"]:
            print(f"  {bs['warning']}")
        print(f"  bestes Spektrum – nur in Probe: {bs['only_a']}\n  bestes Spektrum – nur in Referenz: {bs['only_b']}")
        if res["saved"]:
            print(f"bestes Spektrum (Index {res['best_index']}) gespeichert: {res['saved']}")
    elif args.cmd == "compare":
        print(f"{res['a']}  ↔  {res['b']}\nÄhnlichkeit r = {res['similarity']}  {res['warning']}")
        print(f"gemeinsame Peaks ({len(res['matched'])}): " + ", ".join(f"{x}/{y}" for x, y in res["matched"]))
        print(f"nur in A: {res['only_a']}\nnur in B: {res['only_b']}")
    else:
        print(f"{res['query']} | {res['state'] or 'Zustand unbekannt'} | Bibliothek: {res['library_size']} Verbindungen")
        gap = f" (Abstand Platz 1–2: {res['margin']:.2f})" if res["margin"] is not None else ""
        print(f"Einschätzung: {res['verdict']}{gap}")
        for h in res["hits"]:
            print(f"  Score {h['score']:.2f}  (r={h['similarity']:.2f}, Peaks {h['peak_jaccard']:.2f})  {h['name']} ({h['cas'] or h['reference_id']}, {h['formula']})"
                  + ("  [Gas]" if is_gas(h["state"]) else "")
                  + (f"  [{h['source']}]" if h.get("source") else ""))
    return res


if __name__ == "__main__":
    utf8_output()
    main()
