import pytest

from aprogram import fileio


def test_abgebrochenes_schreiben_laesst_alte_datei_heil(tmp_path):
    f = tmp_path / "bibliothek.json"
    fileio.write_text(f, "alt")
    with pytest.raises(UnicodeEncodeError):  # Schreiben bricht mittendrin ab
        fileio.write_text(f, "neu δ", encoding="ascii")
    assert f.read_text(encoding="utf-8") == "alt" and [p.name for p in tmp_path.iterdir()] == ["bibliothek.json"]
