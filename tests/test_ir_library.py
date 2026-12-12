"""Eigene IR-Bibliothek: Aufnehmen, Suchen, Überlagern (synthetische Spektren)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from aprogram.ir import library  # noqa: E402
from aprogram.ir.view import IrView  # noqa: E402

XS = [400.0 + 2 * i for i in range(1800)]


def _spec(centers):
    x = np.array(XS)
    return list(sum(np.exp(-((x - c) / 15) ** 2) for c in centers))


A, B = _spec([1715, 2950, 1200]), _spec([3300, 1600, 800, 1050])


def test_search_rank_one(tmp_path):
    lib = tmp_path / "sub" / "lib.json"
    library.add_spectrum(lib, "Keton", XS, A, "CC(=O)C")
    library.add_spectrum(lib, "Amin", XS, B)
    noisy = list(np.array(A) + np.random.default_rng(1).normal(0, 0.03, len(A)))
    hits = library.search(lib, XS, noisy)
    assert [h["name"] for h in hits] == ["Keton", "Amin"]
    assert hits[0]["smiles"] == "CC(=O)C" and hits[0]["similarity"] > 0.95 > hits[1]["similarity"]
    library.add_spectrum(lib, "Keton", XS, A)  # gleicher Name ersetzt
    assert len(library.load_library(lib)) == 2


def test_view_overlay(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = IrView()
    v.lib_path = tmp_path / "lib.json"
    v.paste_clipboard("\n".join(f"{a},{b}" for a, b in zip(XS, A)))
    v.add_to_library("Keton", "CC(=O)C")
    v.paste_clipboard("\n".join(f"{a},{b}" for a, b in zip(XS, B)))
    v.add_to_library("Amin", "")
    v.paste_clipboard("\n".join(f"{a},{b}" for a, b in zip(XS, A)))
    hits = v.own_search()
    assert hits[0]["name"] == "Keton"
    v.overlay_entry("Keton")
    assert v.ref is not None and v.ref.stem == "Keton" and len(v.ref_curve.getData()[0]) > 100


def test_interrupted_build_is_not_reported_as_complete(monkeypatch):
    from aprogram.ir import irlib

    def interrupted():
        raise OSError("Verbindung verloren")

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = IrView()
    monkeypatch.setattr(irlib, "library_build", interrupted)
    monkeypatch.setattr(irlib, "library_load", lambda: {"partial": {}})
    v._start_build()
    v._build.join(timeout=3)
    v._check_build()
    assert "Verbindung verloren" in v.compare.text()
