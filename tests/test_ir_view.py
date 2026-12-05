"""IR-Ansicht: Bandenbereiche, Peak-Doppelklick, Einfügen aus der Zwischenablage (ohne Bildschirm)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from pathlib import Path  # noqa: E402
from tempfile import gettempdir  # noqa: E402

import pyqtgraph as pg  # noqa: E402
from PySide6 import QtWidgets  # noqa: E402

from aprogram.ir.view import BANDS, IrView  # noqa: E402

PTS = [(400 + 2 * i, 1.0 if abs(400 + 2 * i - 1715) > 10 else 0.2) for i in range(1800)]


def _app():
    return QtWidgets.QApplication.instance() or QtWidgets.QApplication([])


def test_bands_toggle():
    _app()
    v = IrView()
    assert len(v.regions) == len(BANDS) == 6 and all(r.isVisible() for r in v.regions)
    v.regions_cb.setChecked(False)
    assert not any(r.isVisible() for r in v.regions)
    v.regions_cb.setChecked(True)


def test_paste_semicolon_comma_and_zoom():
    _app()
    v = IrView()
    # Excel-Stil: Semikolon, Dezimalkomma, Kopfzeile
    txt = "cm-1;A\n" + "\n".join(f"{a};{str(b).replace('.', ',')}" for a, b in PTS)
    v.paste_clipboard(txt)
    # im Benutzerdatenordner (im Test Qts Testordner), nicht im Temp-Ordner: die Auswertung verweist darauf
    assert v.path.parent.name == "eingefuegt" and v.path.exists()
    assert not v.path.is_relative_to(Path(gettempdir()))
    v.analyse()
    assert v.res["peaks"] and any(abs(p["cm-1"] - 1715) < 15 for p in v.res["peaks"])
    assert sum(isinstance(t, pg.TextItem) for t in v._labels) == len(v.res["peaks"])
    # Tab + Dezimalpunkt
    v.paste_clipboard("\n".join(f"{a}\t{b}" for a, b in PTS))
    assert v.path.exists()
    # Komma als Trenner, Dezimalpunkt
    v.paste_clipboard("\n".join(f"{a},{b}" for a, b in PTS))
    v.analyse()
    row = [i for i in range(v.peaks.rowCount()) if abs(float(v.peaks.item(i, 0).text()) - 1715) < 15][0]
    v._zoom_peak(row)
    lo, hi = v.vb.viewRange()[0]
    assert lo < 1715 < hi and hi - lo < 200


def test_label_stagger():
    _app()
    v = IrView()
    v.paste_clipboard("\n".join(f"{a},{b}" for a, b in PTS))
    v.analyse()
    # künstlich dicht liegende Peaks: Beschriftungen in einer Zeile, nebeneinander mit Mindestabstand
    v.res["peaks"] = [{"cm-1": 1700 + 3 * i, "rel_int": 0.5, "candidates": []} for i in range(4)]
    v.redraw()
    texts = [t for t in v._labels if isinstance(t, pg.TextItem)]
    assert len(texts) == 4 and len({round(t.pos().y(), 6) for t in texts}) == 1
    xs = sorted(t.pos().x() for t in texts)
    px = abs(v.vb.viewPixelSize()[0])
    assert all(b - a >= 12 * px for a, b in zip(xs, xs[1:]))
