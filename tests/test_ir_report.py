"""IR-Bericht: PDF, CSV-Export, Zeile für den Experimentalteil (ohne Bildschirm)."""
import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PySide6 import QtWidgets  # noqa: E402

from peakwerk.ir.view import IrView  # noqa: E402

PTS = [(400 + 2 * i, 1.0 if abs(400 + 2 * i - 1715) > 10 else 0.2) for i in range(1800)]


def test_pdf_csv_expline(tmp_path):
    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v = IrView()
    v.paste_clipboard("\n".join(f"{a},{b}" for a, b in PTS))
    v.analyse()
    line = v.exp_line()
    assert line.startswith("IR: ν̃ = ") and line.endswith("cm⁻¹") and any(abs(p["cm-1"] - 1715) < 15 and str(p["cm-1"]) in line for p in v.res["peaks"])
    v.atr.setChecked(True)
    assert v.exp_line().startswith("IR (ATR):")
    pdf = tmp_path / "r.pdf"
    v.write_pdf(pdf)
    b = pdf.read_bytes()
    assert b.startswith(b"%PDF-") and len(b) > 20_000
    csv = tmp_path / "p.csv"
    v.export_csv(str(csv))
    rows = csv.read_text(encoding="utf-8-sig").splitlines()
    assert rows[0].startswith("cm-1;") and len(rows) == v.peaks.rowCount() + 1
    assert v.peaks_text().count("\n") == v.peaks.rowCount()
