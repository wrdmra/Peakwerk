from pathlib import Path

import pytest

from peakwerk.nmr import core
from peakwerk.nmr import literature as lit

DATA = Path(__file__).parent / "data"
IBU_LIT = ("1H NMR (500 MHz, CDCl3) δ 7.21 (d, J = 8.1 Hz, 2H), 7.10 (d, J = 8.1 Hz, 2H), 3.70 (q, J = 7.2 Hz, 1H), "
           "2.44 (d, J = 7.2 Hz, 2H), 1.84 (m, 1H), 1.49 (d, J = 7.2 Hz, 3H), 0.89 (d, J = 6.6 Hz, 6H).")
REGIONS = [(7.17, 7.25), (7.05, 7.14), (3.62, 3.78), (2.40, 2.50), (1.76, 1.92), (1.45, 1.53), (0.86, 0.95)]


@pytest.fixture(params=[False, True], ids=["pdata", "fid"])
def h1(request):
    s = core.load(DATA / "ibuprofen_1h", from_fid=request.param)
    assert abs(core.reference_to_solvent(s)) < 0.01
    return s


def test_experiments_found():
    assert [p.name for p in core.experiments(DATA)] == ["ibuprofen_13c", "ibuprofen_1h", "ibuprofen_cosy", "psp_hsqc"]
    assert core.experiments(DATA / "ibuprofen_1h" / "pdata" / "1") == [DATA / "ibuprofen_1h"]
    assert core.experiments(DATA.parent) == core.experiments(DATA)  # Datenordner eine Ebene über den Proben


def test_multiplets_and_report(h1):
    ms = [core.analyse_multiplet(h1, a, b) for a, b in REGIONS]
    core.normalise(ms, ms[4], 1)
    assert core.report(h1, ms) == (
        "¹H NMR (500 MHz, CDCl3) δ 7.22 (d, J = 8.1 Hz, 2H), 7.10 (d, J = 8.1 Hz, 2H), 3.71 (q, J = 7.2 Hz, 1H), "
        "2.45 (d, J = 7.2 Hz, 2H), 1.92 – 1.76 (m, 1H), 1.50 (d, J = 7.2 Hz, 3H), 0.90 (d, J = 6.6 Hz, 6H).")


def test_jtree_patterns():
    def kind(lines):
        js = core._jtree(sorted(lines), tol=0.3)
        return js and sorted(js)
    assert kind([(0, 1), (7, 2), (14, 1)]) == [7, 7]  # t
    assert kind([(0, 1), (2, 1), (8, 1), (10, 1)]) == [2, 8]  # dd
    assert kind([(0, 1), (5, 1.2)]) == [5]  # d mit Dacheffekt
    assert core._jtree([(0, 1), (3, 1), (10, 1)], tol=0.3) is None  # kein Muster 1. Ordnung


def test_reference_positions(h1):
    observed = [m.center for m in core.auto_analyse(h1)]
    expected = [s.center for s in lit.parse(IBU_LIT)]
    assert len(observed) == len(expected) == 7
    errors = [abs(a - b) for a, b in zip(sorted(observed), sorted(expected))]
    print(f"Ibuprofen max |Δδ| = {max(errors):.5f} ppm")
    assert all(e <= 0.03 for e in errors)


def test_literature_match(h1):
    r = lit.match(h1, lit.parse(IBU_LIT))
    assert r.verdict == "Verbindung bestätigt", r.detail
    assert all(abs(s.measured_n - s.n) < 0.3 + 0.25 * s.n for s in r.signals)
    wrong = lit.match(h1, lit.parse("δ 7.80 (d, J = 8.0 Hz, 2H), 4.10 (q, J = 7.1 Hz, 2H), 1.25 (t, J = 7.1 Hz, 3H)"))
    assert wrong.verdict == "Passt nicht"


def test_parse_variants():
    s = lit.parse("13C NMR (101 MHz, CDCl3) δ 181.2, 129,4 (2C), 45.1")
    assert [(x.center, x.n) for x in s] == [(181.2, None), (129.4, 2), (45.1, None)]
    m = lit.parse("δ 3.45 – 3.40 (m, 1H), 7.0 (dd, J = 8.2, 2.1 Hz, 1H)")
    assert (m[0].lo, m[0].hi, m[0].kind, m[0].n) == (3.40, 3.45, "m", 1)
    assert m[1].js == [8.2, 2.1] and m[1].kind == "dd"


def test_c13_match():
    s = core.load(DATA / "ibuprofen_13c")
    core.reference_to_solvent(s)
    r = lit.match(s, lit.parse("δ 180.6, 140.9, 137.0, 129.4, 127.3, 45.0, 44.9, 30.1, 22.4, 18.1"))
    assert r.verdict == "Verbindung bestätigt", r.detail


def test_assign_groups(h1):
    groups = dict(lit.assign(h1, [7.26, 0.9]))
    assert groups[7.26][0].startswith("Lösungsmittel") and "CH3 aliphatisch" in groups[0.9]


def test_auto_analyse(h1):
    assert core.report(h1, core.auto_analyse(h1)) == (
        "¹H NMR (500 MHz, CDCl3) δ 7.22 (d, J = 8.1 Hz, 2H), 7.10 (d, J = 8.1 Hz, 2H), 3.71 (q, J = 7.2 Hz, 1H), "
        "2.45 (d, J = 7.2 Hz, 2H), 1.89 – 1.80 (m, 1H), 1.50 (d, J = 7.2 Hz, 3H), 0.90 (d, J = 6.6 Hz, 6H).")


def test_proton_unit():
    assert core.proton_unit([2.0, 1.0, 3.0, 6.0, 0.1]) == 1.0  # 0.1: Verunreinigung
    assert core.proton_unit([2.0, 2.0, 4.0]) == 2.0  # kleinste Zahl H, die passt
    assert core.proton_unit([3.0, 3.0], total_h=6) == 1.0


def test_auto_analyse_ignores_tiny_clean_multiplets(monkeypatch):
    """Kleine d/t/q (Verunreinigung) bestimmen die H-Einheit nicht (DADest1: sonst CH3-t = 1H)."""
    sig = [(7.27, "m", 1.75), (7.19, "m", 0.635), (4.62, "d", 0.068), (4.52, "m", 0.434), (2.93, "q", 0.03),
           (1.72, "m", 1.344), (1.15, "t", 0.05), (0.84, "t", 1.386)]
    monkeypatch.setattr(core, "signal_regions", lambda spec, min_rel: [(c - 0.01, c + 0.01) for c, _, _ in sig])
    monkeypatch.setattr(core, "_split_analyse", lambda spec, lo, hi: [core.Multiplet(lo, hi, (lo + hi) / 2,
                        next(k for c, k, _ in sig if abs(c - (lo + hi) / 2) < 1e-6), [7.0])])
    monkeypatch.setattr(core, "integration_bounds", lambda spec, regs: regs)
    monkeypatch.setattr(core, "signal_integral", lambda spec, lo, hi: next(i for c, _, i in sig if abs(c - (lo + hi) / 2) < 1e-6))
    nh = {round(m.center, 2): m.nh for m in core.auto_analyse(None)}
    assert round(nh[0.84]) == 3 and round(nh[4.52]) == 1


def test_c13_peak_report():
    s = core.load(DATA / "ibuprofen_13c")
    core.reference_to_solvent(s)
    assert core.peak_report(s, core.pick_peaks(s, snr=8)) == (
        "¹³C NMR (126 MHz, CDCl3) δ 180.7, 141.0, 137.1, 129.5, 127.4, 45.2, 45.1, 30.3, 22.5, 18.2.")  # CDCl3 = 77.16


def test_window_functions():
    import numpy as np
    one = np.ones(1000, complex)
    em = core.apodize(one, {"WDW": 1, "LB": 1.0}, sw=1000.0)  # AQ = 1 s
    assert abs(em[-1].real - np.exp(-np.pi * 0.999)) < 1e-9
    gm = core.apodize(one, {"WDW": 2, "LB": -2.0, "GB": 0.3}, sw=1000.0).real
    assert abs(np.argmax(gm) - 300) <= 1 and gm.max() == 1  # Maximum bei GB·AQ
    sine = core.apodize(one, {"WDW": 3, "SSB": 2}, sw=1000.0).real  # φ = π/2: Kosinus
    assert sine[0] == 1 and abs(sine[-1]) < 0.01
    trap = core.apodize(one, {"WDW": 5, "TM1": 0.1, "TM2": 0.8}, sw=1000.0).real
    assert trap[0] == 0 and trap[500] == 1 and trap[-1] < 0.01
    for bad in ({"WDW": 2, "LB": 1.0, "GB": 0.3}, {"WDW": 2, "LB": -1.0, "GB": 1.0}, {"WDW": 5, "TM1": 0.9, "TM2": 0.5}):
        with pytest.raises(ValueError):
            core.apodize(one, bad, sw=1000.0)


def test_fid_uses_procs():
    s = core.load(DATA / "ibuprofen_1h", from_fid=True)
    assert s.proc["WDW"] == 1 and s.lb == 0.1 and len(s.real) == 65536  # LB und SI aus pdata/1/procs
    q = core.load(DATA / "ibuprofen_1h", from_fid=True, proc={"WDW": 4, "SSB": 2})
    assert q.proc["WDW"] == 4


def test_fid_dc_correction():
    import numpy as np
    fid = np.r_[np.exp(-np.arange(800) / 50) + 0j, np.zeros(200)] + (3 - 2j)
    assert abs(core.dc_correct(fid, 2)[-1]) < 1e-6  # quad: Real- und Imaginärteil getrennt
    single = core.dc_correct(fid, 1)[-1]
    assert abs(single.real - 2.5) < 1e-6 and abs(single.imag + 2.5) < 1e-6  # gemeinsamer Offset 0.5
    assert core.dc_correct(fid, 0) is fid


def test_baseline_region():
    import numpy as np
    s = core.load(DATA / "ibuprofen_1h", from_fid=True)
    s.complex_data = s.complex_data + 1e3 * s.real.max()  # großer Offset überall
    s.proc.update(ABSF1=6.5, ABSF2=4.0, ABSG=1)  # signalfreier Bereich
    s.update()
    inside, outside = s.real[s.window(6.4, 4.1)], s.real[s.window(-0.4, -0.3)]
    assert abs(np.median(inside)) < 10 * s.noise() < np.median(outside)  # nur im Bereich korrigiert


@pytest.mark.parametrize("name", ["ibuprofen_1h", "ibuprofen_13c"])
def test_autophase_recovers_rotation(name):
    import numpy as np
    s = core.load(DATA / name, from_fid=True)  # schon automatisch gephast
    good = s.real.copy()
    for rot in (137.0, 250.0):  # beliebig verdreht, auch fast gegenphasig
        s.complex_data = s.complex_data * np.exp(1j * np.deg2rad(rot))
        s.autophase()
        assert np.corrcoef(good, s.real)[0, 1] > 0.99


def test_saturation_hint():
    # BMRB-Phenylalanin (zgcppr, D1 2 s + AQ 1,5 s): Aromaten-H gemessen ~26 % zu klein
    assert 0.25 < core.saturation_loss(90, 3.5) < 0.33
    assert core.saturation_loss(30, 1 + 3.28) < 0.05  # zg30 wie im Praktikum: praktisch quantitativ
    assert core.quant_hint(core.load(DATA / "ibuprofen_1h")) is None  # zg30


def test_noise_is_cached_until_reprocessed():
    s = core.load(DATA / "ibuprofen_1h")
    n = s.noise()
    assert s.noise() == n
    s.ph0 += 90  # stark verdreht: Dispersionsanteile heben das Rauschmaß
    s.update()
    assert s.noise() != n


def test_acme_matches_nmrglue_and_rust_port():
    import nmrglue as ng
    from peakwerk.nmr.phase.acme import acme
    c = core.load(DATA / "ibuprofen_13c").complex_data
    x = ng.proc_base.ps(c, p0=37, p1=12)
    _, ref = ng.proc_autophase.autops(x, "acme", return_phases=True, disp=False)
    assert acme(x.real, x.imag) == tuple(ref)  # Nachbau rechnet bitgleich
    rs = pytest.importorskip("phase_rs")  # nur wenn rust/phase-rs gebaut ist
    assert rs.acme(x.real, x.imag) == tuple(ref)


def test_reference_uses_triplet_centre():
    s = core.load(DATA / "ibuprofen_13c")  # TopSpin hat hier auf 77.0 referenziert
    d = core.reference_to_solvent(s)
    assert abs(d - 0.16) < 0.02


def test_topspin_integral_regions():
    s = core.load(DATA / "ibuprofen_1h")
    regs = core.read_intrng(s.path)
    assert len(regs) == 6 and regs[0] == (6.887786, 7.518843)
    raw = [core.integrate(s, lo, hi) for lo, hi in regs]
    assert abs(raw[-1] / raw[2] - 6 / 2) < 0.1  # 6H Isobutyl-CH3 zu 2H CH2 (Aromatenbereich enthält CHCl3)
    assert core.read_intrng(DATA / "ibuprofen_13c") == []


def test_peak_sign():
    s = core.load(DATA / "ibuprofen_13c")
    s.complex_data = s.complex_data.copy()
    s.complex_data[s.window(60, 10)] *= -1  # aliphatische Signale negativ wie CH2 im DEPT-135
    s.update()
    pos, neg, both = (core.pick_peaks(s, snr=8, psign=k) for k in (0, 1, 2))
    assert pos and neg and all(p.height > 0 for p in pos) and all(p.height < 0 and p.ppm < 60 for p in neg)
    assert len(both) == len(pos) + len(neg)
    assert core.default_psign(s) == 0
    s.pulprog = "dept135"
    assert core.default_psign(s) == 2


def test_qnmr_content():
    assert abs(core.qnmr_content(2.0, 2, 200, 10, 1.0, 1, 100, 5, 99.0) - 99.0) < 1e-9
    with pytest.raises(ValueError):
        core.qnmr_content(1, 1, 100, 0, 1, 1, 100, 1)
    # Ibuprofen gegen sich selbst: CH3-Dublett (6H) als Analyt, CH2 (2H) als „Standard“ → 100 %
    s = core.load(DATA / "ibuprofen_1h")
    ch3, ch2 = core.integrate(s, 0.86, 0.95), core.integrate(s, 2.40, 2.50)
    assert abs(core.qnmr_content(ch3, 6, 206.28, 10, ch2, 2, 206.28, 10) - 100) < 3


def test_difference():
    import numpy as np
    from dataclasses import replace
    a = core.load(DATA / "ibuprofen_1h")
    half = replace(a, complex_data=0.5 * a.complex_data)
    d, k = core.difference(a, half)
    assert abs(k - 2) < 1e-6 and np.abs(d.real).max() < 1e-6 * a.real.max() and d.derived
    edu = a.complex_data.copy()
    edu[a.window(3.62, 3.78)] = 0  # „Edukt“ ohne das Quartett bei 3.71
    d, _ = core.difference(a, replace(a, complex_data=edu))
    assert [round(p.ppm, 1) for p in core.pick_peaks(d, snr=20, min_rel=0.2)] == [3.7] * 4
    with pytest.raises(ValueError):
        core.difference(a, core.load(DATA / "ibuprofen_13c"))


def test_jcamp_roundtrip(tmp_path):
    import nmrglue as ng
    import numpy as np
    s = core.load(DATA / "ibuprofen_1h")
    f = tmp_path / "ibu.jdx"
    core.write_jcamp(s, f)
    dic, y = ng.jcampdx.read(str(f))
    y = np.asarray(y, dtype=float)
    assert dic["NPOINTS"] == [str(len(s.real))] and len(y) == len(s.real)
    assert np.abs(y - s.real).max() < 1e-6 * np.abs(s.real).max()  # nur Rundung der ganzen Zahlen
    x = float(dic["FIRSTX"][0]) / float(dic[".OBSERVEFREQUENCY"][0])
    assert abs(x - s.ppm[0]) < 1e-6


def test_jcamp_import(tmp_path):
    import numpy as np
    s = core.load(DATA / "ibuprofen_1h")
    f = tmp_path / "ibu.jdx"
    core.write_jcamp(s, f)
    assert core.is_nmr_jcamp(f)
    r = core.read_jcamp(f)
    assert (r.nucleus, r.solvent, round(r.mhz, 2)) == ("1H", s.solvent, round(s.mhz, 2))
    assert np.abs(r.ppm - s.ppm).max() < 1e-6 and np.abs(r.real - s.real).max() < 1e-5 * s.real.max()
    ir = tmp_path / "ir.jdx"
    ir.write_text("##TITLE=x\n##JCAMP-DX=4.24\n##DATA TYPE=INFRARED SPECTRUM\n##XYDATA=(X++(Y..Y))\n##END=\n")
    assert not core.is_nmr_jcamp(ir)


def test_peaklist_xml(tmp_path):
    s = core.load(DATA / "ibuprofen_13c")
    peaks = core.pick_peaks(s, snr=8)
    f = tmp_path / "peaklist.xml"
    core.write_peaklist(s, peaks, f)
    back = core.read_peaklist(f)
    assert [round(p.ppm, 4) for p in back] == [round(p.ppm, 4) for p in peaks]
    assert all(abs(a.height - b.height) < 1e-3 * abs(b.height) + 1 for a, b in zip(back, peaks))
    exp = tmp_path / "10"  # so wie TopSpin sie in pdata/1 ablegt
    (exp / "pdata" / "1").mkdir(parents=True)
    (exp / "pdata" / "1" / "peaklist.xml").write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<PeakList>\n  <PeakList1D>\n'
        '    <PeakList1DHeader creator="x" date="d" expNo="10" name="n" owner="" procNo="1" source="s">\n'
        '      <PeakPickDetails>F1=0.000ppm, F2=0.000ppm, MI=0.00cm, MAXI=0.00cm, PC=0.000\n'
        '      </PeakPickDetails>\n    </PeakList1DHeader>\n'
        '    <Peak1D F1="77.1600" intensity="12.5" type="0"/>\n'
        '    <Peak1D F1="180.6000" intensity="3.0" type="0"/>\n  </PeakList1D>\n</PeakList>')
    assert [(p.ppm, p.height) for p in core.read_peaklist(exp)] == [(180.6, 3.0), (77.16, 12.5)]
    assert core.read_peaklist(DATA / "ibuprofen_1h") == []
    jdf = tmp_path / "messung.jdf"  # Messdatei statt Ordner (JEOL, JCAMP): keine Liste, kein XML-Fehler
    jdf.write_bytes(b"JEOL.NMR\x00\x01")
    assert core.read_peaklist(jdf) == [] and core.read_intrng(jdf) == []
    for kaputt in ("<PeakList><Peak1D", '<PeakList><Peak1D F1="abc"/></PeakList>'):
        f.write_text(kaputt)
        with pytest.raises(ValueError, match="TopSpin-Peakliste nicht lesbar"):
            core.read_peaklist(f)


def test_deconvolve():
    import numpy as np
    ppm = np.linspace(2.0, 1.0, 4096)
    hz = ppm * 500
    lor = lambda c, h, w: h / (1 + ((hz - c) / (w / 2)) ** 2)
    y = lor(750.0, 2.0, 1.5) + lor(753.0, 1.0, 1.5)  # 3 Hz Abstand, überlappend, Fläche 2 : 1
    y = y + np.random.default_rng(1).normal(0, 2e-3, len(y))
    s = core.Spectrum(path=DATA / "x", complex_data=y.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                      solvent=None, pulprog="", title="", from_fid=False)
    lines, fit = core.deconvolve(s, 1.49, 1.52)
    assert len(lines) == 2 and abs(lines[0].ppm - 1.506) < 2e-4 and abs(lines[1].ppm - 1.5) < 2e-4
    assert abs(lines[1].area / lines[0].area - 2) < 0.05 and lines[1].eta > 0.8 and abs(lines[1].fwhm_hz - 1.5) < 0.1
    # Fläche passt zu integrate() über einen weiten Bereich
    total = core.integrate(s, 1.3, 1.7)
    assert abs(sum(l.area for l in lines) / total - 1) < 0.05
    # echtes Spektrum: Dublett bei 0.90 → zwei gleich große Linien, J = 6.6 Hz
    h1 = core.load(DATA / "ibuprofen_1h")
    lines, _ = core.deconvolve(h1, 0.87, 0.93)
    assert len(lines) == 2 and abs(lines[0].area / lines[1].area - 1) < 0.1
    assert abs((lines[0].ppm - lines[1].ppm) * h1.mhz - 6.6) < 0.2


def test_sino():
    import numpy as np
    ppm = np.linspace(10, 0, 32768)
    y = 100 * np.exp(-((ppm - 5) / 0.002) ** 2) + np.random.default_rng(2).normal(0, 1, len(ppm)) + 0.3 * ppm
    s = core.Spectrum(path=DATA / "x", complex_data=y.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                      solvent=None, pulprog="", title="", from_fid=False)
    snr, nl, nh = core.sino(s, 4.9, 5.1)
    assert abs(snr / 50 - 1) < 0.1 and not (nl < 5.0 < nh)  # 100 / (2·1), Trend herausgerechnet
    assert abs(core.sino(s, 0, 10)[0] / 50 - 1) < 0.1  # ganzes Spektrum als Signalbereich
    s.proc = {"NOISF1": 9.0, "NOISF2": 8.0}
    assert core.sino(s, 4.9, 5.1)[1:] == (8.0, 9.0)
    c = core.load(DATA / "ibuprofen_13c")
    assert core.sino(c, 179, 182)[0] > 10  # Carbonyl deutlich über dem Rauschen


def test_series_table():
    from dataclasses import replace
    s = core.load(DATA / "ibuprofen_1h")
    regs = [(0.86, 0.95), (2.40, 2.50), (3.62, 3.78)]  # 6H, 2H, 1H
    half = replace(s, complex_data=0.5 * s.complex_data)  # gleiche Probe, halbe Konzentration
    rows = core.series_table([s, half], regs)
    assert rows[0][0] == 1.0 and abs(rows[0][1] - 2 / 6) < 0.03 and abs(rows[0][2] - 1 / 6) < 0.03
    assert all(abs(a - b) < 1e-9 for a, b in zip(rows[0], rows[1]))  # Konzentration fällt heraus


def test_stick_lines():
    m = lambda kind, js: core.Multiplet(0, 1, 0.5, kind, js)
    assert core.stick_lines(m("t", [7.0])) == [(-7.0, 0.25), (0.0, 0.5), (7.0, 0.25)]
    dt = core.stick_lines(m("dt", [10.0, 2.0]))
    assert len(dt) == 6 and abs(sum(h for _, h in dt) - 1) < 1e-12 and dt[0] == (-7.0, 0.125)
    assert core.stick_lines(m("sept", [6.8]))[3] == (0.0, 20 / 64)
    assert core.stick_lines(m("s", [])) == [(0.0, 1.0)]
    assert core.stick_lines(m("m", [])) == [] and core.stick_lines(m("dd", [7.0])) == []


def test_fwhm_and_simulation(h1):
    import numpy as np
    ppm = np.linspace(2.0, 1.0, 8192)
    y = 3.0 / (1 + ((ppm * 500 - 750) / 0.6) ** 2)  # Lorentz, Halbwertsbreite 1.2 Hz
    s = core.Spectrum(path=DATA / "x", complex_data=y.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                      solvent=None, pulprog="", title="", from_fid=False)
    assert core.fwhm(s, 1.5) == pytest.approx(1.2, abs=0.01)
    # Simulation eines Tripletts: Fläche wie integrate(), Linien im Abstand J
    m = core.Multiplet(1.4, 1.6, 1.5, "t", [7.0], integral=10.0)
    sim = core.simulate(s, [m], 1.2)
    s2 = core.Spectrum(path=DATA / "x", complex_data=sim.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                       solvent=None, pulprog="", title="", from_fid=False)
    assert core.integrate(s2, 1.0, 2.0) == pytest.approx(10.0, rel=0.02)
    assert [round(p.ppm * 500, 1) for p in core.pick_peaks(s2, snr=0, min_rel=0.1)] == [757.0, 750.0, 743.0]
    # echtes Spektrum: Dublett bei 0.90 wird gut nachgebildet, falsche H-Zahl fällt auf
    ms = [core.analyse_multiplet(h1, a, b) for a, b in REGIONS]
    core.normalise(ms, ms[4], 1)
    sl = h1.window(0.85, 0.96)
    w = core.fwhm(h1, core.pick_peaks(h1, 0.85, 0.96)[0].ppm)
    assert 0.3 < w < 3
    corr = np.corrcoef(core.simulate(h1, ms, w)[sl], h1.real[sl])[0, 1]
    assert corr > 0.95
    sim = core.simulate(h1, ms, w)
    assert sim[sl].sum() == pytest.approx(h1.real[sl].sum(), rel=0.15)


def test_intrng_roundtrip(tmp_path):
    regs = core.read_intrng(DATA / "ibuprofen_1h")
    f = tmp_path / "intrng"
    core.write_intrng(regs, f)
    assert core.read_intrng(f) == regs and f.read_text().startswith("P 0\n7.518843   6.887786\n")


def test_drop_solvent():
    for name, gone in (("ibuprofen_1h", {7.26}), ("ibuprofen_13c", {76.91, 77.16, 77.41})):
        s = core.load(DATA / name)
        core.reference_to_solvent(s)
        p = core.pick_peaks(s, snr=8, min_rel=0.005)
        d = core.drop_solvent(s, p)
        removed = {round(x.ppm, 2) for x in p} - {round(x.ppm, 2) for x in d}
        assert gone <= removed and all(abs(x - 77.16) < 0.3 or x == 7.26 for x in removed)


def test_auto_analyse_real_world_quartet_and_neighbours():
    """Wie in echten Spektren: Quartett 1:2.8:2.8:1 (Linienüberlappung) und zwei Tripletts 38 Hz auseinander,
    durch einen breiten Fuß verbunden – ergibt q und zwei t statt m bzw. „dt, J = 38 Hz“."""
    import numpy as np
    ppm = np.linspace(5.0, 0.0, 65536)
    hz = ppm * 500

    def lor(c, h, w=1.0):
        return h / (1 + ((hz - c) / (w / 2)) ** 2)

    y = sum(lor(2040 + d, h) for d, h in ((-9.9, 1), (-3.3, 2.8), (3.3, 2.8), (9.9, 1)))
    y = y + sum(lor(532 + d, 3 * h) for d, h in ((-7, 1), (0, 2), (7, 1)))
    y = y + sum(lor(494 + d, 3 * h) for d, h in ((-7, 1), (0, 2), (7, 1)))
    y = y + lor(513, 0.05, 60)  # breiter Fuß zwischen den Tripletts
    y = y + np.random.default_rng(0).normal(0, 1e-4, len(y))
    s = core.Spectrum(path=DATA / "x", complex_data=y.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                      solvent=None, pulprog="", title="", from_fid=False)
    ms = core.auto_analyse(s)
    assert [(m.kind, round(m.center, 2)) for m in ms] == [("q", 4.08), ("t", 1.06), ("t", 0.99)]
    assert ms[0].js == [6.6] and ms[1].js == ms[2].js == [7.0]


def test_solvent_share_from_13c_satellites():
    """CHCl3-Anteil aus den 13C-Satelliten: echtes CHCl3 → ~1; liegt ein Probensignal auf 7.26, kleiner."""
    import numpy as np
    ppm = np.linspace(8.0, 6.5, 32768)
    hz = ppm * 500

    def lor(c, h, w=1.0):
        return h / (1 + ((hz - c) / (w / 2)) ** 2)

    c = 7.26 * 500
    base = lor(c - 104.5, core.SAT_13C) + lor(c + 104.5, core.SAT_13C) + 1e-6 * np.random.default_rng(1).normal(size=len(hz))
    for extra, share in ((0.0, 1.0), (4.0, 0.2)):  # 4 Teile Probe auf der Linie → 1/5 Lösungsmittel
        y = base + lor(c, 1.0 + extra)
        s = core.Spectrum(path=DATA / "x", complex_data=y.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                          solvent="CDCl3", pulprog="", title="", from_fid=False)
        assert core.solvent_share(s, 7.26, 1.0 + extra) == pytest.approx(share, abs=0.03)


def test_impurities_cdcl3():
    m = core.Multiplet
    ms = [m(4.10, 4.14, 4.12, "q", [7.1], 1, 2), m(2.04, 2.06, 2.05, "s", [], 1, 3), m(1.24, 1.28, 1.26, "t", [7.1], 1, 3),
          m(1.60, 1.62, 1.61, "s", [], 1, 2), m(3.70, 3.74, 3.72, "q", [7.0], 1, 1)]
    s = core.load(DATA / "ibuprofen_1h")
    found = core.impurities(s, ms)
    assert found[0] == ["Ethylacetat"] and found[1] == ["Ethylacetat"] and found[3] == ["Wasser"]
    assert found[4] == ["Ethanol"]  # q 3.72 und t 1.25 vorhanden (das t teilt es sich mit Ethylacetat)
    assert core.impurities(s, ms[:1]) == {}  # das q allein genügt nicht


def test_einheit_abgeschwaechtes_signal_nicht_wegwerfen():
    """Leucin in D2O mit Wasserunterdrückung: Hα (1 H) erscheint nur mit 0,73, CH2+CH mit 3 und 2×CH3 mit 6,17.
    Früher galt Hα als Verunreinigung und alle H-Zahlen halbierten sich (1,5 und 3); richtig ist die Einheit 1."""
    u = core.proton_unit([0.73, 3.0, 6.17])
    assert abs(u - 1.0) < 0.05


def test_einheit_mit_gesamt_h_und_abgeschwaechtem_signal():
    """Mit Gesamt-H 10 (Leucin in D2O) nicht Summe/10: Hα mit 0,73 zöge sonst alle anderen Signale krumm."""
    u = core.proton_unit([0.73, 3.0, 6.17], 10)
    assert abs(u - 1.0) < 0.05
    assert abs(core.proton_unit([2.0, 3.0], 5) - 1.0) < 1e-9  # saubere Daten unverändert


def test_wasserunterdrueckung_erkannt():
    s = core.Spectrum.__new__(core.Spectrum)
    s.nucleus, s.solvent = "1H", "D2O"
    s.pulprog = "zgcppr"
    assert core.suppressed_water(s) == 4.79
    s.pulprog = "zg30"
    assert core.suppressed_water(s) is None


def test_sichtbare_h_aus_smiles():
    from peakwerk import chem

    leu = chem.parse_smiles("CC(C)CC(N)C(=O)O")
    assert chem.visible_h(leu, False) == 13 and chem.visible_h(leu, True) == 10  # NH2, COOH tauschen in D2O


def test_bound_variants_for_overlapping_signals():
    """1.11.0 Schritt 2: nur überlagerte Signale bekommen alternative Grenzen; die H-Zahl hängt sichtbar davon ab."""
    import numpy as np
    ppm = np.linspace(4.0, 0.0, 32768)
    hz = ppm * 500
    lor = lambda c, area, w: area * (w / 2) / np.pi / ((hz - c) ** 2 + (w / 2) ** 2)  # noqa: E731
    y = lor(1500.0, 1, 2.0) + lor(600.0, 2, 3.0) + lor(612.0, 3, 3.0)  # 3,00 ppm 1 H; 1,20/1,224 ppm 2 H + 3 H
    s = core.Spectrum(path=DATA / "x", complex_data=y.astype(complex), ppm=ppm, nucleus="1H", mhz=500.0,
                      solvent=None, pulprog="", title="", from_fid=False)
    mults = [core.analyse_multiplet(s, a, b) for a, b in ((2.99, 3.01), (1.218, 1.230), (1.194, 1.206))]
    unit = mults[0].integral
    v = core.bound_variants(s, mults, unit)
    assert set(v) == {1, 2}  # das freistehende Signal bleibt ohne Alternativen
    for k, h in ((1, 3), (2, 2)):
        narrow, usual, wide = v[k]
        assert narrow < usual < wide and abs(usual - h) < 0.5 and wide - narrow > 0.3


def test_intrng_hz(tmp_path):
    f = tmp_path / "intrng"
    f.write_text("H 0\n3000.0   2000.0\n 500.0    250.0\n")
    assert core.read_intrng(f) == []  # ohne SF nicht raten
    (tmp_path / "procs").write_text("##$SF= 500.0\n")
    assert core.read_intrng(f) == [(4.0, 6.0), (0.5, 1.0)]  # SF aus procs neben der Datei
    assert core.read_intrng(f, mhz=250.0) == [(8.0, 12.0), (1.0, 2.0)]  # explizit
    f.write_text("X 0\n1 2\n")
    assert core.read_intrng(f) == []  # unbekannte Kopfzeile


def test_literatur_negative_verschiebungen():
    sigs = lit.parse("19F NMR (376 MHz, CDCl3) δ -62.3 (s, 3F), −110.5 – −110.9 (m), 7.40-7.30 (m)")
    assert [(s.lo, s.hi) for s in sigs] == [(-62.3, -62.3), (-110.9, -110.5), (7.3, 7.4)]


def test_autophase_keeps_better_topspin_phase_and_restores_it():
    import numpy as np
    s = core.load(DATA / "ibuprofen_13c")  # pdata, in TopSpin gephast
    assert not s.autophase() and (s.ph0, s.ph1) == (0.0, 0.0)  # ACME wäre nicht messbar besser
    good = s.real.copy()
    s.ph0, s.ph1 = 60.0, 40.0
    s.update()
    assert s.autophase() and np.corrcoef(good, s.real)[0, 1] > 0.99  # verdreht: ACME übernimmt
    assert s.restore_topspin_phase() and (s.ph0, s.ph1) == (0.0, 0.0)
    s.pulprog, s.ph0 = "deptsp135", 90.0  # DEPT wird nie nach negativer Fläche beurteilt, sondern zurückgesetzt
    assert s.autophase() and s.ph0 == 0.0
    s.path = Path("ohne") / "procs.jdx"  # verarbeitetes DEPT ohne TopSpin-Ordner: ACME darf nicht ran
    assert not s.autophase() and (s.ph0, s.ph1) == (0.0, 0.0)


def test_krumme_h_zahl_als_hinweis():
    s = core.load(DATA / "ibuprofen_1h")
    mults = [core.Multiplet(9.0, 9.1, 9.07, "s", [], nh=1.3), core.Multiplet(2.0, 2.1, 2.05, "s", [], nh=2.9),
             core.Multiplet(1.2, 1.3, 1.25, "s", [], nh=0.3)]
    assert core.report(s, mults).endswith("9.07 (s, 1H), 2.05 (s, 3H), 1.25 (s).")  # druckfertig, nie „0H“
    assert core.nh_hint(mults) == "Integral nicht ganzzahlig, bitte prüfen: δ 9.07 (1.3 H), δ 1.25 (0.3 H)"
    assert core.nh_hint(mults[1:2]) == ""
