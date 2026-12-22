import csv
from pathlib import Path

from peakwerk.cif import core
from peakwerk.cif.compare import compare, DASH

DATA = Path(__file__).parent / "data" / "cif"
RES = DATA / "benzol.res"


def _run(tmp_path):
    path = tmp_path / "lauf-b.res"
    text = RES.read_text().replace("0.0389", "0.0359").replace("1500 data", "1450 data")
    text = text.replace("0.139000", "0.140000").replace("H3  ", "H9  ")
    text += "\nREM Highest difference peak 0.123, deepest hole -0.456, 1-sigma level 0.04\n"
    path.write_text(text)
    return path


def test_shelx_metrics_and_atoms(tmp_path):
    result = compare(core.read(RES), core.read(_run(tmp_path)))
    rows = {r[0]: r[1:] for r in result.metrics}
    assert rows["R1 (Schwelle)"][-1] == "-0.00300"
    assert rows["R1 (alle)"][0] == "0.04560"
    assert rows["Reflexe (Verfeinerung)"][-1] == "-50"
    assert rows["Δρ min / e Å⁻³"] == [DASH, "-0.4560", DASH]
    assert rows["Q-Peaks"][0] == "1"
    assert "Reflexzahl weicht ab." in result.notes
    assert result.atoms[0][:3] == ["C1", "Position", "0.010"]
    assert {tuple(row[:2]) for row in result.atoms[1:]} == {("H3", "entfernt"), ("H9", "neu")}


def test_periodic_positions_and_minor_sites():
    a, b = core.read(RES), core.read(RES)
    la, lb = a[1][1], b[1][1]
    la["_atom_site_fract_x"][0] = ".998"
    lb["_atom_site_fract_x"][0] = ".002"
    lb["_atom_site_occupancy"][1] = "0.25"
    lb["_atom_site_disorder_group"][1] = "2"
    lb["_atom_site_occupancy"][2] = "?"
    result = compare(a, b)
    assert result.atoms[0][2] == "0.040"
    assert result.atoms[1][4:] == ["0.2500", "0", "2"]
    assert result.atoms[2][4] == DASH


def test_incompatible_cells_and_symmetry():
    a, b = core.read(RES), core.read(RES)
    b[1][1]["_atom_site_fract_y"][0] = ".25"
    b[1][0]["_space_group_symop_operation_xyz"] = ["x,y,z"]
    result = compare(a, b)
    assert not result.atoms and "Kein Positionsvergleich." in result.notes
    other = compare(a, core.read(DATA / "test.cif"))
    assert "Kein Positionsvergleich." in other.notes
    assert all(row[2] == DASH for row in other.atoms)


def test_shelx_special_position_and_counts(tmp_path):
    path = tmp_path / "special.res"
    path.write_text(RES.read_text().replace("0.139000", "0.500000").replace("11.00000", "10.50000", 1)
                    + "\nREM 10 parameters refined using 0 restraints\n")
    a = core.read(path)
    b = core.read(path)
    b[0].pop("source_format")
    b[1][1]["_atom_site_occupancy"][0] = "1"
    result = compare(a, b)
    assert not result.atoms
    assert a[0]["_refine_ls_number_parameters"] == "10"
    assert a[0]["_refine_ls_number_restraints"] == "0"
    assert core._sites(a[1])[0][3] == 1  # Leser liefert die chemische Besetzung (sof 0,5 × Lagesymmetrie 2)


def test_duplicate_labels_and_missing_model():
    a, b = core.read(RES), core.read(RES)
    b[1][1]["_atom_site_label"][1] = "c1"
    assert compare(a, b).atoms[0][1] == "Name mehrdeutig"
    result = compare(a, (b[0], []))
    assert not result.atoms and "Kein Atomvergleich" in result.notes[0]


def test_compare_export_session_and_reset(tmp_path):
    from peakwerk.cif.view import CifView, QtWidgets

    app = QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    panel = view.comparison
    path = _run(tmp_path)
    panel.include([RES, path, path, DATA / "test.cif"])
    assert panel.runs.count() == 2
    panel.runs.setCurrentIndex(0)
    view.tabs.setCurrentWidget(panel)
    app.processEvents()
    assert panel.atoms.rowCount() == 3 and view.path == RES
    state = view.state()
    panel.remove.click()
    assert panel.runs.count() == 1 and path.exists()
    view.restore(state, RES)
    assert panel.runs.currentData() == str(path)
    assert "lauf-b.res" in panel.report()
    panel.write_csv(tmp_path / "vergleich.csv")
    with (tmp_path / "vergleich.csv").open(encoding="utf-8-sig", newline="") as stream:
        assert any(row[:3] == ["C1", "Position", "0.010"] for row in csv.reader(stream, delimiter=";"))
    view.write_pdf(tmp_path / "vergleich.pdf")
    assert (tmp_path / "vergleich.pdf").read_bytes().startswith(b"%PDF")
    panel.include([tmp_path / "missing.res"])
    assert not panel.export.isEnabled() and panel.metrics.rowCount() == 0
    assert "Verfeinerungsvergleich" not in panel.report() and "missing.res) nicht lesbar" in panel.report()
    view.open_path(DATA / "sucrose.cif")
    assert not panel.runs.count()
    view.close()


def test_history_three_runs_gap_and_comparability(tmp_path):
    """Abnahme 1.10.0: drei Läufe, veränderte Reflexzahl und ein fehlender Wert; die Lücke bleibt offen,
    ein kleineres R1 wählt keinen Lauf aus."""
    import numpy as np

    from peakwerk.cif.compare import history
    from peakwerk.cif.view import CifView, QtWidgets

    second = _run(tmp_path)  # R1 0.0359, 1450 Reflexe
    third = tmp_path / "lauf-c.res"
    third.write_text("\n".join(line for line in RES.read_text().splitlines() if "R1 =" not in line))  # R1 fehlt
    rows, notes = history([(p.name, core.read(p)) for p in (RES, second, third)])
    table = {r[0]: r[1:] for r in rows}
    assert table["R1 (Schwelle)"] == [.0389, .0359, None]
    assert table["Reflexe (Verfeinerung)"] == [1500, 1450, None]
    assert table["wR2"] == [.0987, .0987, .0987]
    assert len(notes) == 2 and "Lauf 2 (lauf-b.res): Reflexzahl abweichend" in notes[0]
    assert "Reflexzahl, R1-Schwelle abweichend" in notes[1]

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    panel = view.comparison
    panel.include([second, third])
    panel.runs.setCurrentIndex(1)
    assert panel.runs.currentData() == str(third)  # bleibt, obwohl Lauf 2 das kleinste R1 hat
    h = panel.history
    assert h.columnCount() == 4 and h.horizontalHeaderItem(2).text() == "2 · lauf-b.res"
    r1 = next(r for r in range(h.rowCount()) if h.item(r, 0).text() == "R1 (Schwelle)")
    assert [h.item(r1, c).text() for c in (1, 2, 3)] == ["0.03890", "0.03590", DASH]
    curve = next(c for c in panel.trend.getPlotItem().listDataItems() if c.name() == "R1 (Schwelle)")
    x, y = curve.getOriginalDataset()
    assert list(x) == [1, 2] and not np.isnan(y).any()  # Lauf 3 fehlt: Lücke, kein NaN im Diagramm
    assert "eingeschränkt" in panel.history_notes.text() and "wählen keinen Lauf aus" in panel.history_notes.text()
    panel.remove.click()
    assert h.columnCount() == 3
    view.close()


def test_run_provenance_note_and_preferred_run(tmp_path):
    """1.10.0 Schritt 2: Herkunft je Lauf, eigene Notiz, bevorzugter Lauf nur mit Begründung."""
    from peakwerk.cif.view import CifView, QtWidgets

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    run = _run(tmp_path)
    run.write_text(run.read_text() + "REM SHELXL-2019/3 test\n")
    run.with_suffix(".hkl").write_text("1 0 0 4 1\n")
    run.with_suffix(".lst").write_text("Protokoll\n")
    view = CifView()
    view.open_path(RES)
    panel = view.comparison
    panel.include([run])
    panel.run_pick.setCurrentIndex(1)
    assert "SHELXL-2019/3" in panel.run_info.text() and "lauf-b.hkl" in panel.run_info.text()
    assert "lauf-b.lst" in panel.run_info.text()
    panel.run_pick.setCurrentIndex(0)
    assert "keine .lst gefunden" in panel.run_info.text()
    panel.run_pick.setCurrentIndex(1)
    panel.run_note.setText("H-Atome frei verfeinert")
    panel.run_note.editingFinished.emit()
    h = panel.history
    note_row = next(r for r in range(h.rowCount()) if h.item(r, 0).text() == "Notiz")
    assert h.item(note_row, 2).text() == "H-Atome frei verfeinert"
    prog_row = next(r for r in range(h.rowCount()) if h.item(r, 0).text() == "Programm")
    assert h.item(prog_row, 2).text() == "SHELXL-2019/3" and h.item(prog_row, 1).text() == DASH
    panel.prefer.click()  # ohne Begründung keine Markierung
    assert panel.preferred is None and "Begründung" in panel.run_info.text()
    panel.reason.setText("Fehlordnung chemisch sinnvoll")
    panel.prefer.click()
    assert panel.preferred == (str(run), "Fehlordnung chemisch sinnvoll")
    assert h.horizontalHeaderItem(2).text().startswith("★ 2")
    assert panel.prefer.text() == "Markierung aufheben"
    assert "Bevorzugt: Lauf 2 · lauf-b.res. Begründung: Fehlordnung chemisch sinnvoll" in panel.report()
    state = view.state()
    assert state["comparison"]["notes"] == ["", "H-Atome frei verfeinert"] and state["comparison"]["preferred"] == 1
    view.restore(state, RES)
    assert panel.preferred == (str(run), "Fehlordnung chemisch sinnvoll") and panel.meta[str(run)]["note"]
    old = dict(state["comparison"])
    for key in ("notes", "preferred", "reason"):
        old.pop(key)
    view.restore({**state, "comparison": old}, RES)  # Sitzung bis 1.9
    assert panel.preferred is None and not panel.meta
    panel.reason.setText("x")
    panel.run_pick.setCurrentIndex(1)
    panel.reason.setText("x")
    panel.prefer.click()
    panel.remove.click()
    assert panel.preferred is None  # entfernter Lauf ist nicht mehr bevorzugt
    view.close()


def test_external_job_result_and_failed_run(tmp_path, monkeypatch):
    """1.10.0 Schritt 3: Ergebnis eines externen Laufs auswerten, übernehmen, Fehlschlag sichtbar halten."""
    from peakwerk.cif.map_view import job_result, prepare_job
    from peakwerk.cif.view import CifView, QtWidgets

    hkl = tmp_path / "x.hkl"
    hkl.write_text("1 0 0 4 1")
    source = tmp_path / "x.res"  # Arbeitsordner entstehen neben der Quelle, nicht in tests/data
    source.write_bytes(RES.read_bytes())
    good, bad = prepare_job(source, hkl), prepare_job(source, hkl)
    (good / "struktur.res").write_text(_run(tmp_path).read_text())
    (good / "struktur.lst").write_text("Protokoll\n")
    assert job_result(good, True) == (good / "struktur.res", "")
    assert job_result(good, False)[1] == "Programm mit Fehler beendet"
    (bad / "struktur.lst").write_text(" ** CANNOT OPEN FILE struktur.hkl **\n")
    assert job_result(bad, True) == (bad / "struktur.ins", "CANNOT OPEN FILE struktur.hkl")
    assert job_result(prepare_job(source, hkl), True)[1] == "keine Ergebnisdatei (.res) erzeugt"

    QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    view = CifView()
    view.open_path(RES)
    panel = view.comparison
    answer = QtWidgets.QMessageBox.StandardButton.No
    monkeypatch.setattr(QtWidgets.QMessageBox, "question", lambda *a: answer)
    view.maps.offer_result(good, True)
    assert not panel.runs.count()  # ohne Zustimmung nichts übernommen
    answer = QtWidgets.QMessageBox.StandardButton.Yes
    view.maps.offer_result(good, True)
    view.maps.offer_result(bad, True)
    h = panel.history
    assert h.columnCount() == 4 and h.horizontalHeaderItem(3).text() == "✗ 3 · struktur.ins"
    status = next(r for r in range(h.rowCount()) if h.item(r, 0).text() == "Status")
    assert [h.item(status, c).text() for c in (1, 2)] == ["auswertbar"] * 2
    assert h.item(status, 3).text() == "✗ CANNOT OPEN FILE struktur.hkl"
    r1 = next(r for r in range(h.rowCount()) if h.item(r, 0).text() == "R1 (Schwelle)")
    assert h.item(r1, 3).text() == DASH  # Eingabe lesbar, trotzdem kein Wert
    assert "Lauf 3 (struktur.ins) fehlgeschlagen" in panel.history_notes.text()
    assert "fehlgeschlagen" in panel.status.text() and not panel.export.isEnabled()
    curve = next(c for c in panel.trend.getPlotItem().listDataItems() if c.name() == "R1 (Schwelle)")
    assert list(curve.getOriginalDataset()[0]) == [1, 2]
    state = view.state()
    assert state["comparison"]["status"] == ["", "CANNOT OPEN FILE struktur.hkl"]
    view.restore(state, RES)
    assert panel.failed == {str(bad / "struktur.ins"): "CANNOT OPEN FILE struktur.hkl"}
    panel.add_result(bad / "struktur.ins")  # erneut als auswertbar übernommen
    assert not panel.failed
    view.close()
