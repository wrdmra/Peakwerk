"""Auswertung speichern und laden (JSON, Endung .aprog): Verarbeitung, Referenz, Peaks, Integrale,
Multipletts, Literaturtext, 2D-Schwellen und -Peaks, IR-Einstellungen. Die Spektren selbst werden
beim Laden wieder aus den Bruker-Ordnern gelesen."""

from __future__ import annotations

import json
from dataclasses import asdict
from pathlib import Path

from .nmr import core, core2d, relax
from .nmr import literature as lit
from .nmr.view import Dataset
from .nmr.view2d import Dataset2D

VERSION = 1


def to_dict(window, base: Path) -> dict:
    nmr = []
    for d in window.views[0].sets:
        if isinstance(d, Dataset2D):
            s = d.spec
            nmr.append({"type": "2d", "path": str(s.path), "from_ser": s.from_ser, "sym": s.sym, "level": d.level,
                        "f1_0": float(s.f1[0]), "f2_0": float(s.f2[0]),
                        "peaks": [[p.f2, p.f1, p.height, p.volume] for p in d.peaks], "regions": d.regions})
        else:
            s = d.spec
            if s.derived:
                continue  # shortcut: berechnete Spektren (Differenz) werden nicht gespeichert, nur neu gebildet
            nmr.append({"type": "1d", "path": str(s.path), "from_fid": s.from_fid, "lb": s.lb, "proc": s.proc, "ph0": s.ph0,
                        "ph1": s.ph1, "baseline": s.baseline, "ppm0": float(s.ppm[0]),
                        "peaks": [[p.ppm, p.height] for p in d.peaks], "integrals": d.integrals,
                        "int_ref": d.int_ref, "mults": [asdict(m) for m in d.mults], "h_user": d.h_user,
                        "calibrated": d.calibrated, "lit_text": d.lit_text, "decon": [asdict(x) for x in d.decon]})
    ir = window.views[1]
    v = window.views[0]
    qnmr = {k: sb.value() for k, sb in v.q.items()} | {"purity": v.q_purity.value()}
    return {"version": VERSION, "nmr": nmr, "current": window.views[0].list.currentRow(), "qnmr": qnmr,
            "smiles": v.smiles.text(),
            "ir": {"path": str(ir.path) if ir.path else None, "formula": ir.formula.text(), "smiles": ir.smiles.text(), "atr": ir.atr.isChecked(),
                   "baseline": ir.base.isChecked(), "trans": ir.trans.isChecked(), "prom": ir.prom.value(),
                   "analysed": ir.res is not None},
            "ms": window.views[2].state(), "uv": window.views[3].state(), "chrom": window.views[4].state(),
            "thermal": window.views[5].state(),
            "xrd": window.views[6].state(),
            "pl": window.views[7].state(),
            "cv": window.views[8].state(),
            "decay": window.views[9].state(),
            "epr": window.views[10].state(),
            "raman": window.views[11].state(),
            "cd": window.views[12].state(),
            "cif": window.views[13].state(),
            "sample": window.sample, "tab": window.tabs.currentIndex(), "base": str(base)}


def save(window, path: Path) -> None:
    path = Path(path)
    path.write_text(json.dumps(to_dict(window, path.parent), indent=1, ensure_ascii=False), encoding="utf-8")


def _find(p: str, old_base: str, new_base: Path) -> Path:
    """Pfad wie gespeichert; sonst relativ zum Speicherort (Ordner samt Auswertung verschoben)."""
    q = Path(p)
    if q.exists():
        return q
    try:
        return new_base / q.relative_to(old_base)
    except ValueError:
        return q


def load(window, path: Path) -> list[str]:
    """Lädt die Auswertung in ``window``; gibt Fehlermeldungen für nicht gefundene Experimente zurück."""
    path = Path(path)
    data = json.loads(path.read_text(encoding="utf-8"))
    old_base = data.get("base", str(path.parent))
    v = window.views[0]
    v.clear()
    errors = []
    for e in data["nmr"]:
        p = _find(e["path"], old_base, path.parent)
        try:
            if e["type"] == "2d":
                s2 = core2d.load(p, from_ser=e["from_ser"])
                if e.get("sym"):
                    s2 = core2d.symmetrize(s2)
                s2.shift(e["f1_0"] - s2.f1[0], e["f2_0"] - s2.f2[0])
                d2 = Dataset2D(s2, level=e["level"], peaks=[core2d.CrossPeak(*x) for x in e["peaks"]],
                               regions=e.get("regions", []))
                v.add(d2)
            else:
                if core.is_nmr_jcamp(p):
                    s = core.read_jcamp(p)
                elif relax.is_relaxation(p):
                    s = relax.load(p)
                else:
                    s = core.load(p, from_fid=e["from_fid"], lb=e.get("lb"), proc=e.get("proc"))
                s.ph0, s.ph1, s.baseline = e["ph0"], e["ph1"], e["baseline"]
                s.update()
                s.ppm = s.ppm + (e["ppm0"] - s.ppm[0])
                d = Dataset(s, peaks=[core.Peak(*x) for x in e["peaks"]], integrals=e["integrals"],
                            int_ref=e["int_ref"], mults=[core.Multiplet(**m) for m in e["mults"]],
                            h_user=e["h_user"], calibrated=e.get("calibrated"), lit_text=e.get("lit_text", ""),
                            decon=[core.Line(**x) for x in e.get("decon", [])])
                if d.lit_text:
                    sigs = lit.parse(d.lit_text)
                    d.match = lit.match(s, sigs) if sigs else None
                v.add(d)
        except Exception as ex:  # fehlende/verschobene Daten: Rest trotzdem laden
            errors.append(f"{p}: {ex}")
    if v.sets:
        v.list.setCurrentRow(min(max(data.get("current", 0), 0), len(v.sets) - 1))
    q = data.get("qnmr") or {}
    for k, sb in v.q.items():
        if k in q:
            sb.setValue(q[k])
    if "purity" in q:
        v.q_purity.setValue(q["purity"])
    v.smiles.setText(data.get("smiles", ""))
    v._struct()
    ir = data.get("ir") or {}
    iv = window.views[1]
    iv.formula.setText(ir.get("formula", ""))
    iv.smiles.setText(ir.get("smiles", ""))
    iv.atr.setChecked(ir.get("atr", False))
    iv.base.setChecked(ir.get("baseline", False))
    iv.trans.setChecked(ir.get("trans", True))
    iv.prom.setValue(ir.get("prom", 0.05))
    if ir.get("path"):
        p = _find(ir["path"], old_base, path.parent)
        if p.exists():
            iv.open_path(p)
            if ir.get("analysed"):
                iv.analyse()
        else:
            errors.append(f"{p}: nicht gefunden")
    ms = data.get("ms") or {}
    mp = _find(ms["path"], old_base, path.parent) if ms.get("path") else None
    if mp and not mp.exists():
        errors.append(f"{mp}: nicht gefunden")
        mp = None
    window.views[2].restore(ms, mp)
    uv = data.get("uv") or {}
    up = _find(uv["path"], old_base, path.parent) if uv.get("path") else None
    if up and not up.exists():
        errors.append(f"{up}: nicht gefunden")
        up = None
    window.views[3].restore(uv, up)
    ch = data.get("chrom") or {}
    cp = _find(ch["path"], old_base, path.parent) if ch.get("path") else None
    if cp and not cp.exists():
        errors.append(f"{cp}: nicht gefunden")
        cp = None
    window.views[4].restore(ch, cp)
    th = data.get("thermal") or {}
    tp = _find(th["path"], old_base, path.parent) if th.get("path") else None
    if tp and not tp.exists():
        errors.append(f"{tp}: nicht gefunden")
        tp = None
    window.views[5].restore(th, tp)
    xr = data.get("xrd") or {}
    xp, xq = (_find(xr[k], old_base, path.parent) if xr.get(k) else None for k in ("path", "ref"))
    for q in (xp, xq):
        if q and not q.exists():
            errors.append(f"{q}: nicht gefunden")
    window.views[6].restore(xr, xp if xp and xp.exists() else None, xq if xq and xq.exists() else None)
    pl = data.get("pl") or {}
    pp, pq, pe = (_find(pl[k], old_base, path.parent) if pl.get(k) else None for k in ("path", "ref", "ex"))
    for q in (pp, pq, pe):
        if q and not q.exists():
            errors.append(f"{q}: nicht gefunden")
    window.views[7].restore(pl, pp if pp and pp.exists() else None, pq if pq and pq.exists() else None,
                             pe if pe and pe.exists() else None)
    cv = data.get("cv") or {}
    vp = _find(cv["path"], old_base, path.parent) if cv.get("path") else None
    if vp and not vp.exists():
        errors.append(f"{vp}: nicht gefunden")
        vp = None
    window.views[8].restore(cv, vp)
    dc = data.get("decay") or {}
    dp, dq = (_find(dc[k], old_base, path.parent) if dc.get(k) else None for k in ("path", "irf"))
    for q in (dp, dq):
        if q and not q.exists():
            errors.append(f"{q}: nicht gefunden")
    window.views[9].restore(dc, dp if dp and dp.exists() else None, dq if dq and dq.exists() else None)
    ep = data.get("epr") or {}
    epp = _find(ep["path"], old_base, path.parent) if ep.get("path") else None
    if epp and not epp.exists():
        errors.append(f"{epp}: nicht gefunden")
        epp = None
    window.views[10].restore(ep, epp)
    ra = data.get("raman") or {}
    rap = _find(ra["path"], old_base, path.parent) if ra.get("path") else None
    if rap and not rap.exists():
        errors.append(f"{rap}: nicht gefunden")
        rap = None
    window.views[11].restore(ra, rap)
    cd = data.get("cd") or {}
    cdp = _find(cd["path"], old_base, path.parent) if cd.get("path") else None
    if cdp and not cdp.exists():
        errors.append(f"{cdp}: nicht gefunden")
        cdp = None
    window.views[12].restore(cd, cdp)
    ci = data.get("cif") or {}
    cip = _find(ci["path"], old_base, path.parent) if ci.get("path") else None
    if cip and not cip.exists():
        errors.append(f"{cip}: nicht gefunden")
        cip = None
    window.views[13].restore(ci, cip)
    window.sample = data.get("sample") or {}
    window.tabs.setCurrentIndex(data.get("tab", 0))
    v.changed = False
    return errors
