"""M2-Abnahme: 30 Stoffe mit bekanntem Schmelz- und Siedepunkt live bei PubChem abfragen und mit den Literaturwerten
vergleichen (Tabelle). Aufruf: ``python tools/m2_abnahme.py [Zwischenspeicher-Ordner]``."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from fetch_props import collect  # noqa: E402

# Name: (Tm, Tb) in °C laut gängigen Tabellenwerken (Lehrbuch/CRC, gerundet); None = kein Normalsiedepunkt
REF = {
    "water": (0, 100), "ethanol": (-114, 78), "methanol": (-98, 65), "acetone": (-95, 56), "benzene": (5.5, 80),
    "toluene": (-95, 111), "benzoic acid": (122, 249), "naphthalene": (80, 218), "phenol": (41, 182),
    "aniline": (-6, 184), "acetic acid": (16.6, 118), "chloroform": (-63, 61), "diethyl ether": (-116, 34.6),
    "cyclohexane": (6.5, 81), "glycerol": (18, 290), "acetanilide": (114, 304), "nitrobenzene": (6, 211),
    "hexane": (-95, 69), "dichloromethane": (-97, 40), "dimethyl sulfoxide": (18.5, 189),
    "tetrahydrofuran": (-108, 66), "ethyl acetate": (-84, 77), "pyridine": (-42, 115), "benzaldehyde": (-26, 179),
    "anisole": (-37, 154), "biphenyl": (69, 255), "anthracene": (216, 340), "acetophenone": (20, 202),
    "benzophenone": (48, 305), "1-butanol": (-90, 118),
}
TOL = 5.0


def main(cache: Path | None) -> None:
    rows = collect(list(REF), cache)
    print(f"{'Stoff':22}{'Tm lit':>8}{'Tm PC':>8}{'n':>3}{'Tb lit':>8}{'Tb PC':>8}{'n':>3}  Urteil")
    n_tm = n_tb = n_ok = 0
    for key, r in zip(REF, rows):
        tm, tb = REF[key]
        bad = []
        for lit, pc, nm in ((tm, r["tm_c"], "Tm"), (tb, r["tb_c"], "Tb")):
            if pc == "":
                bad.append(f"{nm} fehlt")
            elif abs(pc - lit) > TOL:
                bad.append(f"{nm} {pc - lit:+.1f}")
        n_tm += r["tm_c"] != ""
        n_tb += r["tb_c"] != ""
        n_ok += not bad
        print(f"{key:22}{tm:>8}{r['tm_c']:>8}{r['tm_n']:>3}{tb:>8}{r['tb_c']:>8}{r['tb_n']:>3}  {', '.join(bad) or 'ok'}")
    print(f"\n{len(REF)} Stoffe: Tm {n_tm}, Tb {n_tb}, beides innerhalb ±{TOL:g} °C: {n_ok}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else None)
