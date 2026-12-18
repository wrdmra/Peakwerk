"""Strukturvergleich: Vorgabe für ``peakwerk.cif.superpose`` (Tests zuerst)."""
from types import SimpleNamespace

import numpy as np
import pytest

from peakwerk.cif import superpose as sp

RNG = np.random.default_rng(7)
P = RNG.normal(size=(10, 3)) * 3


def _rot(seed=1):
    q, r = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    q = q * np.sign(np.diag(r))
    return q if np.linalg.det(q) > 0 else -q


R0, T0 = _rot(), np.array([1.5, -2.0, 0.7])


def test_kabsch_findet_drehung_und_verschiebung():
    Q = P @ R0.T + T0
    s = sp.kabsch(P, Q)
    assert s.rmsd < 1e-9 and not s.inverted
    assert np.allclose(s.rotation, R0, atol=1e-8) and np.allclose(s.translation, T0, atol=1e-8)
    assert np.linalg.det(s.rotation) == pytest.approx(1.0)


def test_kabsch_mit_rauschen_hat_kleinen_rmsd():
    Q = P @ R0.T + T0 + np.random.default_rng(3).normal(scale=0.05, size=P.shape)
    s = sp.kabsch(P, Q)
    assert 0.01 < s.rmsd < 0.1
    unaligned = float(np.sqrt(np.mean(np.sum((P - Q) ** 2, axis=1))))
    assert s.rmsd < unaligned


def test_spiegelbild_braucht_inversion():
    Q = (-P) @ R0.T + T0  # Inversion + Drehung
    assert sp.kabsch(P, Q).rmsd > 0.5
    s = sp.kabsch(P, Q, allow_inversion=True)
    assert s.rmsd < 1e-9 and s.inverted
    assert np.linalg.det(s.rotation) == pytest.approx(-1.0)
    assert np.allclose(P @ s.rotation.T + s.translation, Q, atol=1e-8)


def test_gewichte_blenden_ausreisser_aus():
    Q = P @ R0.T + T0
    Q[-1] += 5.0
    w = np.ones(len(P))
    w[-1] = 0.0
    assert sp.kabsch(P, Q, weights=w).rmsd < 1e-9
    assert sp.kabsch(P, Q).rmsd > 0.5


def test_match_atoms_nach_bezeichnung_und_ohne_h():
    la, ea = ["C1", "C2", "O1", "H1"], ["C", "C", "O", "H"]
    lb, eb = ["o1", "C2", "H1", "C1", "N1"], ["O", "C", "H", "C", "N"]
    assert sp.match_atoms(la, ea, lb, eb) == [(0, 3), (1, 1), (2, 0)]
    assert (3, 2) in sp.match_atoms(la, ea, lb, eb, skip_h=False)


def test_match_atoms_nach_element():
    la, ea = ["a", "b", "c"], ["C", "O", "C"]
    lb, eb = ["x", "y", "z", "w"], ["O", "C", "C", "C"]
    assert sp.match_atoms(la, ea, lb, eb, by="element") == [(0, 1), (1, 0), (2, 2)]
    with pytest.raises(ValueError):
        sp.match_atoms(la, ea, lb, eb, by="unsinn")


def _struct(xyz, labels, elements):
    return SimpleNamespace(xyz=np.asarray(xyz, float), labels=labels, elements=elements)


def test_compare_ordnet_zu_und_ueberlagert():
    labels = [f"C{i}" for i in range(1, 9)]
    a = _struct(P[:8], labels, ["C"] * 8)
    order = [5, 2, 7, 0, 1, 6, 3, 4]  # b hat die Atome in anderer Reihenfolge
    b = _struct((P[:8] @ R0.T + T0)[order], [labels[i] for i in order], ["C"] * 8)
    c = sp.compare(a, b)
    assert c.rmsd < 1e-9 and len(c.pairs) == 8 and not c.inverted
    assert c.deviations.shape == (8,) and np.all(c.deviations < 1e-8)
    assert c.pairs == sorted(c.pairs)


def test_compare_fehlerfaelle():
    a = _struct(P[:2], ["C1", "C2"], ["C", "C"])
    with pytest.raises(ValueError):
        sp.compare(a, a)  # weniger als 3 Paare
    with pytest.raises(ValueError):
        sp.kabsch(P, P[:5])  # verschiedene Formen
    with pytest.raises(ValueError):
        sp.kabsch(P[:2], P[:2])  # n < 3
    with pytest.raises(ValueError):
        sp.kabsch(P, P, weights=-np.ones(len(P)))
