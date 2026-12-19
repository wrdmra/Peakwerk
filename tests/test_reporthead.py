from datetime import date
import pytest
from peakwerk import reporthead as r, i18n


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(r, 'storage_path', lambda: tmp_path / 'heads.json')
    yield
    i18n.set_language('de')


def test_storage():
    assert r.active() == r.ReportHead()
    p = r.storage_path()
    assert not p.exists()
    p.write_text('{broken', encoding='utf-8')
    assert r.active() == r.ReportHead()
    assert p.read_text() == '{broken'
    head = r.ReportHead(organisation='Labor', address='A\nB', show_date=True)
    assert r.ReportHead.from_dict(head.to_dict()) == head
    assert r.ReportHead.from_dict({'organisation': 3, 'show_date': 'yes', 'extra': 1}) == r.ReportHead()
    r.save('Praktikum', head)
    r.set_active('Praktikum')
    assert r.active() == head
    assert set(r.load_all()) == {'Standard', 'Praktikum'}
    r.delete('Praktikum')
    assert r.active() == r.ReportHead()


def test_lines_footer():
    h = r.ReportHead(organisation='Labor', address='A\nB', show_date=True, show_page_numbers=True)
    today = date(2026, 12, 19)
    assert r.lines(h, today) == ['Labor', 'A', 'B', '19.12.2026']
    assert r.footer(h, 2, 3, today) == 'Seite 2/3'
    i18n.set_language('en')
    assert r.lines(h, today)[-1] == '2026-12-19'
    assert r.footer(h, 2, 3, today) == 'Page 2/3'


def test_logo(tmp_path):
    assert r.logo(r.ReportHead()) == (None, '')
    p = tmp_path / 'logo.png'
    for data in (b'bad', b'x' * (2 * 1024 * 1024 + 1)):
        p.write_bytes(data)
        image, warning = r.logo(r.ReportHead(logo_path=str(p)))
        assert image is None and warning


def test_valid_logo_and_missing_file(tmp_path):
    from PySide6.QtGui import QImage
    path = tmp_path / 'logo.png'
    head = r.ReportHead(logo_path=str(path))
    assert r.logo(head)[1]
    image = QImage(60, 30, QImage.Format.Format_RGB32)
    image.fill(0xff336699)
    assert image.save(str(path))
    logo, warning = r.logo(head)
    assert not warning and (logo.width, logo.height, logo.extension) == (60, 30, 'png')
