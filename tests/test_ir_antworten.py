"""Drei Antworten je IR-Gruppe (ir/status.py) und bekannte Proben (ir/proben.py). Alle Spektren sind erfunden."""

import numpy as np

from peakwerk import crosscheck, fragmente, series
from peakwerk.ir import proben, status, structure

XS = np.arange(400.0, 4001.0, 2.0)


def spectrum(*bands):
    return XS, sum((h * np.exp(-((XS - x) / 12) ** 2) for x, h in bands), np.zeros_like(XS))


def answers(groups, *bands):
    g = [{"group": n, "p": p} for n, p in groups]
    status.apply(g, *spectrum(*bands))
    return {x["group"]: (x["status"], x["why"]) for x in g}


def test_unsicher_blind_und_fehlende_bande():
    a = answers([("Nitril", 0.9), ("Benzolring", 0.3), ("Alkin (C≡C)", 0.1), ("C-Br", 0.02)], (1500, 1.0))
    assert a["Nitril"] == (status.OPEN, status.WHY_NOBAND)
    assert a["Benzolring"] == (status.OPEN, status.WHY_UNSURE)
    assert a["Alkin (C≡C)"] == (status.NO, "")
    assert a["C-Br"] == (status.OPEN, status.WHY_BLIND)
    assert answers([("Nitril", 0.9)], (2230, 0.4), (1500, 1.0))["Nitril"] == (status.YES, "")


def test_starke_carbonylbande_ohne_carbonylgruppe():
    a = answers([("Keton", 0.05), ("Benzolring", 0.9)], (1715, 1.0))
    assert a["Keton"] == (status.OPEN, status.WHY_CO)
    assert answers([("Keton", 0.05), ("Amid", 0.9)], (1715, 1.0))["Keton"] == (status.NO, "")


def test_nicht_entscheidbar_ist_nicht_fehlt():
    g = [{"group": "Nitril", "p": 0.05, "status": status.OPEN, "why": status.WHY_UNSURE}]
    assert structure.compare("CC#N", g)[0]["status"] == "erwartet, nicht entscheidbar"
    assert not any("fehlt" in f.text for f in crosscheck.check(ir_groups=g, smiles="CC#N"))
    co = [{"group": "Keton", "p": 0.3, "status": status.OPEN}]
    assert all(f.status != crosscheck.BAD for f in crosscheck.check(c_ppms=[205.0], ir_groups=co))
    high = [{"group": "Nitril", "p": 0.9, "status": status.OPEN}]
    assert fragmente.build(None, {"groups": high}) == []
    ref = {"name": "a", "files": {}, "status": {}, "results": {"ir": {"groups": [["Nitril", 0.9]], "open": []}}}
    other = {"name": "b", "files": {}, "status": {}, "results": {"ir": {"groups": [], "open": ["Nitril"]}}}
    rows = series.checks({"reference": "a", "samples": [ref, other]}, other)
    assert not any(t.startswith("IR: ") and "Nitril" in t for t in rows)
    other["results"]["ir"]["open"] = []
    assert any("Nitril" in t for t in series.checks({"reference": "a", "samples": [ref, other]}, other))


def test_wahrheit_aus_der_struktur():
    y = proben.truth("CC(=O)O")
    assert y["Carbonsäure"] and y["Aldehyd/Keton/Ester/Säure (C=O)"] and y["CH3"] and not y["Keton"]
    salt = proben.truth("CCN.Cl")
    assert salt["Ammoniumsalz (Amin·HX)"] and not salt["Amin primär (NH2)"]


def test_quoten_und_ordnerimport(tmp_path, monkeypatch):
    mol = ("\n\n\n  3  2  0  0  0  0  0  0  0  0999 V2000\n"
           "    0.0000    0.0000    0.0000 C   0  0\n    1.0000    0.0000    0.0000 C   0  0\n"
           "    2.0000    0.0000    0.0000 N   0  0\n  1  2  1  0\n  2  3  3  0\nM  END\n")
    (tmp_path / "Ölprobe.mol").write_text(mol, encoding="utf-8")
    (tmp_path / "Ölprobe.jdx").write_text("x")
    (tmp_path / "ohne_mol.jdx").write_text("x")
    [(spec, molfile)] = proben.folder_pairs(tmp_path)
    assert spec.name == "Ölprobe.jdx" and proben.smiles_of_molfile(molfile) == "CC#N"

    result = {"groups": [{"group": "Nitril", "p": 0.9, "status": status.YES},
                         {"group": "Benzolring", "p": 0.8, "status": status.YES},
                         {"group": "CH3", "p": 0.3, "status": status.OPEN},
                         {"group": "Keton", "p": 0.0, "status": status.NO}]}
    monkeypatch.setattr(proben, "analyze", lambda _p: result)
    e = proben.entry(spec, "CC#N")
    store = tmp_path / "proben.json"
    proben.save(store, proben.add(proben.add([], e), e))
    entries = proben.load(store)
    assert len(entries) == 1
    rows = {r["group"]: r for r in proben.stats(entries)}
    assert rows["Nitril"]["precision"] == rows["Nitril"]["recall"] == 1.0
    assert rows["Benzolring"]["fp"] == 1 and rows["Benzolring"]["recall"] is None
    assert rows["CH3"]["open"] == 1 and rows["CH3"]["fn"] == 0 and "Keton" not in rows
    old = [dict(entries[0], stand="alt", path=str(tmp_path / "weg.jdx"))]
    monkeypatch.setattr(proben, "analyze", lambda _p: (_ for _ in ()).throw(OSError("weg")))
    assert proben.refresh(old)[1] == 1 and proben.stats(old) == []


def test_fenster(tmp_path, monkeypatch):
    from PySide6 import QtWidgets

    from peakwerk.ir.view import IrView

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    path = tmp_path / "nitril.csv"
    xs, ys = spectrum((2230, 0.5), (1450, 0.6), (2950, 1.0))
    path.write_text("cm-1,Absorbance\n" + "".join(f"{x:g},{y:.5f}\n" for x, y in zip(xs, ys)))
    view = IrView()
    view.lib_path = tmp_path / "ir_bibliothek.json"
    view.open_path(path)
    view.analyse()
    assert all(view.groups.item(r, 2).text() for r in range(view.groups.rowCount()))
    view.smiles.setText("CC#N")
    dialog = view.known_samples()
    dialog.add_current()
    assert dialog.list.rowCount() == 1 and dialog.stats.rowCount()
    dialog.list.selectRow(0)
    dialog.remove()
    assert dialog.list.rowCount() == 0 and proben.load(tmp_path / "ir_proben.json") == []
