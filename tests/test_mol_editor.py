"""Struktureditor: Modell (ohne Qt-Fenster), Zwischenablage und Bedienung per simulierter Maus/Tastatur."""

import pytest
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtTest import QTest

from peakwerk.mol import core, editor
from peakwerk.mol.editor import BOND, Structure

APP = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
Qt = QtCore.Qt


def canon(smiles):
    Chem = core._rdkit()
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def ethanol(s):
    a = s.add_atom("C")
    b = s.add_bonded_atom(a)
    s.add_bonded_atom(b, "O")


def benzol(s):
    return s.add_ring(6, True)


def pyridin(s):
    s.set_element(benzol(s)[0], "N")


def cyclohexanon(s):
    ring = s.add_ring(6)
    o = s.add_bonded_atom(ring[0], "O")
    s.cycle_bond(ring[0], o)


def essigsaeure(s):
    a = s.add_atom("C")
    b = s.add_bonded_atom(a)
    o1 = s.add_bonded_atom(b, "O")
    s.cycle_bond(b, o1)
    s.add_bonded_atom(b, "O")


def acetat(s):
    a = s.add_atom("C")
    b = s.add_bonded_atom(a)
    o1 = s.add_bonded_atom(b, "O")
    s.cycle_bond(b, o1)
    o2 = s.add_bonded_atom(b, "O")
    s.change_charge(o2, -1)


def ammonium(s):
    s.change_charge(s.add_atom("N"), 1)


def acetylen(s):
    a = s.add_atom("C")
    b = s.add_bonded_atom(a)
    s.cycle_bond(a, b)
    s.cycle_bond(a, b)


def naphthalin(s):
    ids = benzol(s)
    s.add_ring(6, True, bond=(ids[0], ids[1]))


def chlorbenzol(s):
    s.add_bonded_atom(benzol(s)[0], "Cl")


@pytest.mark.parametrize("draw,expected", [
    (ethanol, "CCO"), (benzol, "c1ccccc1"), (pyridin, "c1ccncc1"), (cyclohexanon, "O=C1CCCCC1"),
    (essigsaeure, "CC(=O)O"), (acetat, "CC(=O)[O-]"), (ammonium, "[NH4+]"), (acetylen, "C#C"),
    (naphthalin, "c1ccc2ccccc2c1"), (chlorbenzol, "Clc1ccccc1")])
def test_zehn_strukturen(draw, expected):
    s = Structure()
    draw(s)
    assert s.valence_errors() == set()
    assert s.smiles() == canon(expected)
    m = s.molecule()
    assert m.smiles == canon(expected) and m.source == "Editor"


def test_naphthalin_ohne_doppelte_atome():
    s = Structure()
    naphthalin(s)
    assert len(s.atoms) == 10 and len(s.bonds) == 11


def test_valenzfehler_und_ungueltig():
    s = Structure()
    a = s.add_atom("C")
    for _ in range(5):
        s.add_bonded_atom(a)
    assert s.valence_errors() == {a}
    assert s.molecule() is None  # RDKit lehnt fünfbindiges C ab
    assert Structure().molecule() is None


def test_undo_redo():
    s = Structure()
    ethanol(s)
    assert len(s.atoms) == 3
    assert s.undo() and len(s.atoms) == 2
    assert s.undo() and s.undo() and not s.undo() and not s.atoms
    assert s.redo() and len(s.atoms) == 1
    s.add_atom("N")  # neue Änderung verwirft das Wiederholen
    assert not s.redo()
    t = Structure()
    benzol(t)
    t.clear()
    assert t.undo() and len(t.atoms) == 6  # ein Ring = ein Schritt


def test_molfile_rundlauf():
    s = Structure()
    naphthalin(s)
    t = Structure()
    assert t.from_molblock(s.molblock())
    assert t.smiles() == s.smiles()
    u = Structure()
    assert u.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
    xs = [a.x for a in u.atoms.values()]
    assert max(xs) - min(xs) > 2 * BOND  # Koordinaten da und im Bildmaßstab
    assert u.smiles() == canon("CC(=O)Oc1ccccc1C(=O)O")
    u.clean()
    assert u.smiles() == canon("CC(=O)Oc1ccccc1C(=O)O")
    assert "<svg" in u.svg()


def test_set_molecule_und_export(tmp_path):
    ed = editor.StructureEditor()
    ed.set_molecule(core.parse_local("CCN", "smiles"))
    assert ed.molecule().smiles == canon("CCN")
    p = ed.export_molfile(tmp_path / "x.mol")
    assert "M  END" in open(p, encoding="utf-8").read()
    assert open(ed.export_smiles(tmp_path / "x.smi")).read().strip() == canon("CCN")
    ed.export_svg(tmp_path / "x.svg")
    assert (tmp_path / "x.svg").stat().st_size > 100


# ---- Oberfläche ----

def pt(ed, x, y):
    return ed.view.mapFromScene(QtCore.QPointF(x, y))


def click(ed, x, y):
    QTest.mouseClick(ed.view.viewport(), Qt.LeftButton, Qt.NoModifier, pt(ed, x, y))


def drag(ed, x1, y1, x2, y2):
    vp = ed.view.viewport()
    QTest.mousePress(vp, Qt.LeftButton, Qt.NoModifier, pt(ed, x1, y1))
    QTest.mouseMove(vp, pt(ed, (x1 + x2) / 2, (y1 + y2) / 2))
    QTest.mouseMove(vp, pt(ed, x2, y2))
    QTest.mouseRelease(vp, Qt.LeftButton, Qt.NoModifier, pt(ed, x2, y2))


def key(ed, k, mod=Qt.NoModifier):
    QTest.keyClick(ed.view, k, mod)
    if mod != Qt.NoModifier:
        QTest.keyRelease(ed.view, k, Qt.NoModifier)


@pytest.fixture
def ed():
    e = editor.StructureEditor()
    e.show()
    yield e
    QtWidgets.QApplication.clipboard().clear()
    e.close()
    e.deleteLater()
    QtCore.QCoreApplication.sendPostedEvents(None, QtCore.QEvent.Type.DeferredDelete)


def test_gui_atom_setzen_und_element_per_taste(ed):
    ed.set_tool(('atom',))
    click(ed, 0, 0)
    assert [a.element for a in ed.model.atoms.values()] == ["C"]
    key(ed, Qt.Key_N)
    assert ed.element == "N"
    click(ed, 0, 0)  # Klick auf Atom setzt das aktuelle Element
    assert ed.model.atoms[0].element == "N"
    key(ed, Qt.Key_L)
    assert ed.element == "Cl"


def test_gui_bindung_ziehen_und_umschalten(ed):
    ed.set_tool(('atom',))
    click(ed, 0, 0)
    ed.set_tool(('draw',))
    drag(ed, 0, 0, BOND, 0)  # von Atom ziehen: neues Atom mit Bindung
    assert len(ed.model.atoms) == 2 and list(ed.model.bonds.values()) == [1]
    b = ed.model.atoms[1]
    assert abs(b.x - BOND) < 1 and abs(b.y) < 1
    click(ed, BOND / 2, 0)
    assert list(ed.model.bonds.values()) == [2]
    click(ed, BOND / 2, 0)
    click(ed, BOND / 2, 0)
    assert list(ed.model.bonds.values()) == [1]
    drag(ed, 0, 0, BOND, 0)  # zwischen zwei Atomen: vorhandene Bindung umschalten, keine neue
    assert len(ed.model.bonds) == 1
    ed.set_tool(('atom',))
    click(ed, 0, 100)
    ed.set_tool(('draw',))
    drag(ed, 0, 100, 0, 0)  # zwei vorhandene Atome verbinden
    assert len(ed.model.bonds) == 2


def test_gui_ring_rueckgaengig_loeschen(ed):
    ed.set_tool(("ring", 6, True))
    click(ed, 0, 0)
    assert len(ed.model.atoms) == 6 and sorted(ed.model.bonds.values()) == [1, 1, 1, 2, 2, 2]
    click(ed, ed.model.atoms[0].x, ed.model.atoms[0].y)  # Ring an Atom
    assert len(ed.model.atoms) == 11
    key(ed, Qt.Key_Z, Qt.ControlModifier)
    assert len(ed.model.atoms) == 6
    key(ed, Qt.Key_Y, Qt.ControlModifier)
    assert len(ed.model.atoms) == 11
    ed.set_tool(("erase",))
    a = ed.model.atoms[0]
    click(ed, a.x, a.y)
    assert 0 not in ed.model.atoms and len(ed.model.atoms) == 10
    key(ed, Qt.Key_Z, Qt.ControlModifier)
    assert 0 in ed.model.atoms


def test_gui_ladung_und_entf(ed):
    ed.set_tool(('atom',))
    click(ed, 0, 0)
    QTest.mouseMove(ed.view.viewport(), pt(ed, 0, 0))
    key(ed, Qt.Key_Plus)
    assert ed.model.atoms[0].charge == 1 and ed.model.smiles() == "[CH3+]"
    key(ed, Qt.Key_Delete)
    assert not ed.model.atoms


def test_gui_changed_verzoegert(ed):
    ed.set_tool(('atom',))
    got = []
    ed.changed.connect(got.append)
    click(ed, 0, 0)
    ed.set_tool(('draw',))
    drag(ed, 0, 0, BOND, 0)
    click(ed, BOND / 2, 0)
    assert got == []  # noch nicht: erst nach der Ruhepause
    QTest.qWait(editor.DELAY_MS + 250)
    assert len(got) == 1 and got[0].smiles == "C=C"
    key(ed, Qt.Key_Z, Qt.ControlModifier)
    ed.clear()
    QTest.qWait(editor.DELAY_MS + 250)
    assert len(got) == 2 and got[1] is None


def _clip(mime):
    QtWidgets.QApplication.clipboard().setMimeData(mime)


def test_paste_molfile_mime(ed):
    blk = Structure()
    pyridin(blk)
    mime = QtCore.QMimeData()
    mime.setData("chemical/x-mdl-molfile", blk.molblock().encode())
    mime.setText("irrelevant")  # Molfile hat Vorrang vor Text
    _clip(mime)
    assert ed.paste()
    assert ed.model.smiles() == canon("c1ccncc1")


def test_paste_windows_format_text_und_unbrauchbar(ed):
    blk = Structure()
    naphthalin(blk)
    mime = QtCore.QMimeData()
    mime.setData('application/x-qt-windows-mime;value="MDL Molfile"', blk.molblock().encode("latin-1"))
    _clip(mime)
    assert ed.paste() and ed.model.smiles() == canon("c1ccc2ccccc2c1")
    mime = QtCore.QMimeData()
    mime.setText("CC(=O)O")
    _clip(mime)
    assert ed.paste() and ed.model.smiles() == canon("CC(=O)O")
    mime = QtCore.QMimeData()
    mime.setData('application/x-qt-windows-mime;value="ChemDraw Interchange Format"', b"VjCD0100binary")
    _clip(mime)
    n = len(ed.model.atoms)
    assert not ed.paste() and len(ed.model.atoms) == n and ed.status.text()


def test_copy_smiles(ed):
    ed.model.from_smiles("CCO")
    ed.copy_smiles()
    assert QtWidgets.QApplication.clipboard().text() == canon("CCO")


def test_dialog():
    d = editor.EditorDialog(molecule=core.parse_local("c1ccccc1O", "smiles"))
    assert d.molecule().smiles == canon("Oc1ccccc1")


def test_keilbindung_wird_im_modell_gespeichert():
    s = Structure()
    s.add_atom("C", 0, 0)
    s.add_bonded_atom(0, "N", BOND, 0)
    assert s.set_bond_dir(0, 1, "wedge")
    assert s.bond_dirs[(0, 1)] == "wedge"

def test_bond_click_and_group_hotkey(ed):
    click(ed, 0, 0)
    assert ed.model.smiles() == "CC"
    assert ed.model.undo() and not ed.model.atoms
    ed.set_tool(("bond", 2))
    click(ed, 0, 0)
    assert ed.model.smiles() == "C=C"
    ed.clear()
    ed.set_tool(("draw",))
    click(ed, 0, 0)
    a = ed.model.atoms[max(ed.model.atoms)]
    QTest.mouseMove(ed.view.viewport(), pt(ed, a.x, a.y))
    key(ed, Qt.Key_E)
    assert ed.model.smiles() == "CCC"
    assert ed.model.undo() and ed.model.smiles() == "CC"


def test_chain_and_select_all(ed):
    ed.set_tool(("chain",))
    drag(ed, 0, 0, BOND*4, 0)
    assert ed.model.smiles() == "CCCCC"
    key(ed, Qt.Key_A, Qt.ControlModifier)
    assert len(ed._selected) == 5
    key(ed, Qt.Key_Delete)
    assert not ed.model.atoms
    assert ed.model.undo() and ed.model.smiles() == "CCCCC"


def test_stereo_rundlauf():
    s = Structure()
    assert s.from_smiles("N[C@@H](C)C(=O)O")
    assert s.smiles() == canon("N[C@@H](C)C(=O)O")


@pytest.mark.parametrize("hotkey,modifier,expected", [
    (Qt.Key_E, Qt.NoModifier, "CCC"),
    (Qt.Key_2, Qt.NoModifier, "CC(C)=O"),
    (Qt.Key_3, Qt.NoModifier, "Cc1ccccc1"),
    (Qt.Key_6, Qt.NoModifier, "CC1CCCCC1"),
    (Qt.Key_7, Qt.NoModifier, "CC1CCCC1"),
    (Qt.Key_8, Qt.NoModifier, "CC=C"),
    (Qt.Key_9, Qt.NoModifier, "CC(C)C"),
    (Qt.Key_Z, Qt.NoModifier, "CC#C"),
    (Qt.Key_O, Qt.ShiftModifier, "COC"),
    (Qt.Key_N, Qt.ShiftModifier, "C[N+](=O)[O-]"),
    (Qt.Key_F, Qt.ShiftModifier, "CC(F)(F)F"),
])
def test_gui_gruppen_hotkeys(ed, hotkey, modifier, expected):
    click(ed, 0, 0)
    a = ed.model.atoms[1]
    QTest.mouseMove(ed.view.viewport(), pt(ed, a.x, a.y))
    key(ed, hotkey, modifier)
    assert ed.model.smiles() == canon(expected)
    assert ed.model.undo() and ed.model.smiles() == "CC"


def test_gui_hotspot_navigation_auswahl_kopieren(ed):
    ed.set_tool(("atom",))
    click(ed, 0, 0)
    ed.set_tool(("draw",))
    drag(ed, 0, 0, BOND, 0)
    # Ein lokales Mausereignis vermeidet Abhängigkeiten von der globalen Cursorposition im Offscreen-Backend.
    vp = ed.view.viewport()
    pos = pt(ed, 0, 0)
    event = QtGui.QMouseEvent(QtCore.QEvent.Type.MouseMove, QtCore.QPointF(pos),
                              QtCore.QPointF(vp.mapToGlobal(pos)), Qt.NoButton, Qt.NoButton, Qt.NoModifier)
    QtWidgets.QApplication.sendEvent(vp, event)
    assert ed._hover == ("atom", 0)
    key(ed, Qt.Key_Right)
    assert ed._hover == ("bond", (0, 1))
    key(ed, Qt.Key_Right)
    assert ed._hover == ("atom", 1)
    key(ed, Qt.Key_Space)
    assert ed._selected == {0, 1}
    ed.copy_smiles()
    mime = QtWidgets.QApplication.clipboard().mimeData()
    assert mime.text() == "CC"
    assert b"M  END" in bytes(mime.data("chemical/x-mdl-molfile"))


@pytest.mark.parametrize("smiles", ["F/C=C/F", "F/C=C\\F", "CC=CC", "[2H]C([2H])([2H])Cl", "F[B-](F)(F)F", "F[P-](F)(F)(F)(F)F",
                                    "[Na+].[Cl-]", "[BH4-].[Na+]", "[CH3]", "C[C@H](N)C(=O)O", "c1cc[nH]c1", "[NH4+]"])
def test_rundlauf_ohne_verlust(smiles):
    """E/Z (auch „nicht angegeben“), Isotope und Ionen überstehen Laden und Aufräumen ohne falschen Valenzfehler."""
    s = Structure()
    assert s.from_smiles(smiles)
    assert s.smiles() == canon(smiles) and not s.valence_errors()
    s.clean()
    assert s.smiles() == canon(smiles)


def test_aufraeumen_erhaelt_gespiegelt_gezeichnetes_stereozentrum():
    s = Structure()
    s.from_smiles("C[C@H](N)C(=O)O")
    for a in s.atoms.values():  # an der Senkrechten gespiegelt, Keil und Strich getauscht: dasselbe Molekül
        a.x = -a.x
    s.bond_dirs = {k: ("dash" if d.startswith("wedge") else "wedge") + ("_reverse" if d.endswith("_reverse") else "")
                   for k, d in s.bond_dirs.items()}
    before = s.smiles()
    s.clean()
    assert before == canon("C[C@H](N)C(=O)O") == s.smiles()


def test_stereozentrum_ohne_ch_beschriftung_und_ladung_loest_feste_h(ed):
    ed.model.from_smiles("C[C@H](N)C(=O)O")
    assert all(ed._label(i) == "" for i, a in ed.model.atoms.items() if a.element == "C")
    s = Structure()
    s.from_smiles("[NH4+]")
    s.change_charge(0, -1)
    assert s.smiles() == "N"


def test_export_fehler_wird_gemeldet(ed, tmp_path):
    ed.model.from_smiles("CCO")
    assert ed.export_molfile(tmp_path / "fehlt" / "x.mol") is None and "fehlgeschlagen" in ed.status.text()
