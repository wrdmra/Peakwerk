from zipfile import ZipFile
from pathlib import Path
import os
from PySide6 import QtWidgets
from peakwerk import reporthead as r, publication_export as p
from peakwerk.reporthead_view import ReportHeadDialog


def test_report_and_dialog(tmp_path, monkeypatch):
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr(r, 'storage_path', lambda: tmp_path / 'heads.json')
    headings = [('Title', 'Body')]
    plain = tmp_path / 'plain.tex'
    p._latex(plain, headings, [])
    dialog = ReportHeadDialog()
    dialog.fields['organisation'].setText('Labor XYZ')
    assert 'Labor XYZ' in dialog.preview.toPlainText()
    dialog.save()
    assert r.active().organisation == 'Labor XYZ'
    path = tmp_path / 'report.tex'
    p._latex(path, headings, [])
    assert 'Labor XYZ' in path.read_text(encoding='utf-8')
    p._docx(path.with_suffix('.docx'), headings, [])
    with ZipFile(path.with_suffix('.docx')) as z:
        assert b'Labor XYZ' in z.read('word/header1.xml')
    from peakwerk.reporthead_view import PdfHead
    drawn = []
    original_draw = PdfHead.draw

    def record_draw(self, painter, page, pages):
        drawn.append(self.header.toPlainText())
        original_draw(self, painter, page, pages)

    monkeypatch.setattr(PdfHead, 'draw', record_draw)
    from PySide6.QtGui import QFontDatabase
    from PySide6.QtPdf import QPdfDocument
    # Offscreen unter Windows hat keine Standardschriften. Arial explizit laden.
    font_id = -1
    font_path = Path(os.environ.get('WINDIR', 'C:/Windows')) / 'Fonts/arial.ttf'
    if not QFontDatabase.families() and font_path.is_file():
        font_id = QFontDatabase.addApplicationFont(str(font_path))
    try:
        p._pdf(path.with_suffix('.pdf'), headings, [])
        doc = QPdfDocument()
        doc.load(str(path.with_suffix('.pdf')))
        assert doc.pageCount() == 1
        assert drawn == ['Labor XYZ']
        if QFontDatabase.families():
            assert 'Labor XYZ' in doc.getAllText(0).text()
        doc.close()
    finally:
        if font_id >= 0:
            QFontDatabase.removeApplicationFont(font_id)
    r.save('Standard', r.ReportHead())
    p._latex(path, headings, [])
    assert path.read_bytes() == plain.read_bytes()
    dialog.close()


def test_series_pdf_and_html(tmp_path, monkeypatch):
    from peakwerk import series
    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    monkeypatch.setattr(r, 'storage_path', lambda: tmp_path / 'heads.json')
    r.save('Standard', r.ReportHead(organisation='Labor XYZ', footer_text='Intern', show_page_numbers=True))
    root = tmp_path / 'measurements'
    (root / 'Probe').mkdir(parents=True)
    data = series.new()
    data['samples'] = series.scan(root)
    html = series.write_reports(data, tmp_path / 'html', include_head=True)[0]
    assert 'Labor XYZ' in html.read_text(encoding='utf-8')
    pdf = series.write_reports(data, tmp_path / 'pdf', pdf=True)[0]
    assert pdf.read_bytes().startswith(b'%PDF')
    assert list((root / 'Probe').iterdir()) == []
