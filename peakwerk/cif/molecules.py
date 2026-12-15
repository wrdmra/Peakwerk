"""Moleküle einer Kristallstruktur mit einem Strukturkandidaten vergleichen (Roadmap 1.12.0).

Verglichen werden Summenformel ohne H und Konnektivität der Schweratome; Bindungsordnungen und H-Lagen sind im
Kristall oft unsicher (reitende oder fehlende H). Weitere Komponenten gelten als Solvat oder Gegenion.
Die Identität in Lösung bleibt eine eigene fachliche Beurteilung."""
from __future__ import annotations

from . import core

# Schweratomformel → Lösungsmittel (ohne H, Hill-Reihenfolge)
SOLVENTS = {"O": "Wasser", "CO": "Methanol", "C2O": "Ethanol", "C3O": "Aceton oder Propanol",
            "C4O": "THF oder Diethylether", "C2N": "Acetonitril", "CCl3": "Chloroform", "CCl2": "Dichlormethan",
            "C6": "Benzol oder Hexan", "C7": "Toluol oder Heptan", "C5": "Pentan", "C2OS": "DMSO",
            "C3NO": "DMF", "C5N": "Pyridin", "C4O2": "Dioxan oder Ethylacetat"}


def _hill(els) -> str:
    n: dict[str, int] = {}
    for e in els:
        n[e] = n.get(e, 0) + 1
    order = (["C"] + sorted(k for k in n if k != "C")) if "C" in n else sorted(n)
    return "".join(f"{k}{n[k] if n[k] > 1 else ''}" for k in order)


def components(s: core.Structure) -> list[tuple[list[str], list[list[int]], int]]:
    """Verschiedene Moleküle der Struktur (Symmetriekopien nur einmal) als (Elemente, Nachbarlisten, Zahl der
    H-Atome), Schweratome ohne H, größtes zuerst."""
    out, seen = [], set()
    for group in core._components(len(s.elements), s.bonds):
        heavy = [i for i in group if s.elements[i] != "H"]
        if not heavy:
            continue
        local = {i: k for k, i in enumerate(heavy)}
        nbrs = [[] for _ in heavy]
        for i, j in s.bonds:
            if i in local and j in local:
                nbrs[local[i]].append(local[j])
                nbrs[local[j]].append(local[i])
        els = [s.elements[i] for i in heavy]
        key = signature([(els, nbrs)])[0]
        if key not in seen:
            seen.add(key)
            out.append((els, nbrs, len(group) - len(heavy)))
    return sorted(out, key=lambda g: -len(g[0]))


def signature(graphs) -> list[tuple]:
    """Weisfeiler-Lehman-Verfeinerung gemeinsam über alle Graphen; gleiche Signatur = gleiche Konnektivität.
    shortcut: WL trennt einige regelmäßige Graphen nicht (z. B. zwei getrennte Ringe gegen einen großen),
    für organische Moleküle mit Heteroatomen ausreichend; bei Bedarf echte Isomorphie (VF2) nachrüsten."""
    graphs = [g[:2] for g in graphs]
    nodes = [(g, i) for g, (els, _) in enumerate(graphs) for i in range(len(els))]
    cls = {n: (graphs[n[0]][0][n[1]], len(graphs[n[0]][1][n[1]])) for n in nodes}
    for _ in range(max((len(e) for e, _ in graphs), default=0)):
        new = {(g, i): (cls[(g, i)], tuple(sorted(cls[(g, j)] for j in graphs[g][1][i]))) for g, i in nodes}
        ids = {k: n for n, k in enumerate(sorted(set(new.values()), key=repr))}
        new = {n: ids[v] for n, v in new.items()}
        if len(set(new.values())) == len(set(cls.values())):
            break
        cls = new
    return [tuple(sorted((graphs[g][0][i], cls[(g, i)]) for i in range(len(graphs[g][0])))) for g in range(len(graphs))]


def candidate_graph(mol) -> tuple[list[str], list[list[int]], int]:
    heavy = [i for i, a in enumerate(mol.atoms) if a.el != "H"]
    local = {i: k for k, i in enumerate(heavy)}
    return ([mol.atoms[i].el for i in heavy],
            [[local[j] for j, _ in mol.atoms[i].nbrs if j in local] for i in heavy],
            sum(a.h for a in mol.atoms) + len(mol.atoms) - len(heavy))


def compare(mol, crystal: list[tuple[list[str], list[list[int]], int]]) -> list[tuple[str, str]]:
    """Befunde (Status, Text) für einen Kandidaten gegen die Moleküle der Kristallstruktur."""
    if not crystal:
        return [("offen", "Kristallstruktur ohne auswertbare Moleküle")]
    cand = candidate_graph(mol)
    main, *rest = crystal
    out = []
    f_cand, f_main = _hill(cand[0]), _hill(main[0])
    match = next((k for k, g in enumerate(crystal) if _hill(g[0]) == f_cand), None)
    if match is None:
        out.append(("widerspricht", f"Schweratome {f_cand}, im Kristall {' + '.join(_hill(g[0]) for g in crystal)}"))
    else:
        a, b = signature([cand, crystal[match]])
        same = a == b
        out.append(("passt" if same else "widerspricht",
                    f"Schweratome {f_cand} " + ("und Konnektivität wie im Kristall" if same
                                                 else "wie im Kristall, aber andere Konnektivität")))
        nh = crystal[match][2]
        if same and nh:
            out.append(("passt" if nh == cand[2] else "widerspricht",
                        f"{cand[2]} H im Kandidaten, {nh} H im Kristallmolekül"))
        elif same:
            out.append(("offen", "Kristallmolekül ohne H-Atome: H-Zahl nicht geprüft"))
        if match:
            out.append(("offen", f"Kandidat entspricht nicht dem größten Molekül {f_main} im Kristall"))
    for k, (els, *_) in enumerate(crystal):
        if k == (match or 0):  # ohne Treffer ist das größte Molekül die Bezugsgröße, kein Zusatz
            continue
        f = _hill(els)
        kind = (f"Solvat? ({SOLVENTS[f]})" if f in SOLVENTS else
                "Salz oder Gegenion?" if len(els) == 1 or any(e not in ("C", "N", "O", "S", "P") for e in els) else
                "weitere Komponente")
        out.append(("offen", f"Kristall enthält zusätzlich {f}: {kind}"))
    out.append(("offen", "Bindungsordnungen nicht verglichen; Identität in Lösung eigens beurteilen"))
    return out
