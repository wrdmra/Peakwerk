"""JEOL-, Varian- und NMRPipe-Dateien: echte JEOL-Datei (CC0) und nach den Formatbeschreibungen synthetisch erzeugte."""
from pathlib import Path

import nmrglue as ng
import numpy as np
import pytest

from peakwerk.nmr import core

JDF = Path(__file__).parent / "data" / "nmr" / "epicatechin_1h.jdf"
SW, MHZ, CENTRE = 6000.0, 400.0, 5.0
LINES = [(7.0, 1.0), (2.5, 0.6)]  # (ppm, Amplitude) der synthetischen Signale


def _fid(n: int = 8192, sign: int = 1) -> np.ndarray:
    """FID mit Linien bei LINES; ``sign`` legt fest, ob positive Offsets als e^{+iωt} oder e^{-iωt} abgelegt sind."""
    t = np.arange(n) / SW
    return sum(a * np.exp(sign * 2j * np.pi * (ppm - CENTRE) * MHZ * t) for ppm, a in LINES) * np.exp(-t / 0.3)


def _peak(spec: core.Spectrum, ppm: float, tol: float = 0.3) -> float:
    m = (spec.ppm > ppm - tol) & (spec.ppm < ppm + tol)
    return float(spec.ppm[m][np.argmax(spec.real[m])])


def _check_lines(spec: core.Spectrum) -> None:
    assert spec.mhz == pytest.approx(MHZ, rel=1e-3) and spec.nucleus == "1H"
    assert spec.ppm[0] > spec.ppm[-1]  # links die höchste ppm
    assert _peak(spec, 7.0) == pytest.approx(7.0, abs=0.01)
    assert _peak(spec, 2.5) == pytest.approx(2.5, abs=0.01)
    assert spec.real[spec.index(7.0)] > spec.real[spec.index(2.5)] > 0  # Verhältnis 1 : 0,6, richtig gephast


def _varian(folder: Path, reffrq: float = MHZ, rfl: float | None = None, rfp: float = 0.0) -> Path:
    udic = ng.fileiobase.create_blank_udic(1)
    udic[0].update(size=8192, complex=True, sw=SW, obs=MHZ, car=CENTRE * MHZ)
    dic = ng.varian.create_dic(udic)
    pp = dic["procpar"]
    # Referenzlinie: Standard von VnmrJ ist rfl = sw/2 - tof mit tof = Trägerabstand von 0 ppm
    tof = CENTRE * MHZ
    for key, val in dict(sw=SW, sfrq=MHZ, reffrq=reffrq, tof=tof, rfp=rfp, rfl=SW / 2 - tof if rfl is None else rfl,
                         tn="H1", solvent="cdcl3", pslabel="s2pul", samplename="Test").items():
        pp[key] = ng.varian.create_pdic_param(key, [str(val)])
    folder.mkdir(parents=True, exist_ok=True)
    ng.varian.write(str(folder), dic, _fid(sign=-1), overwrite=True)
    return folder


def _pipe(path: Path, data: np.ndarray, ft: bool, ndim: int = 1) -> Path:
    udic = ng.fileiobase.create_blank_udic(ndim)
    for i in range(ndim):
        udic[i].update(size=data.shape[i], complex=True, sw=SW, obs=MHZ, car=CENTRE * MHZ, label="1H",
                       time=not ft, freq=ft)
    dic = ng.pipe.create_dic(udic)
    ng.pipe.write(str(path), dic, data, overwrite=True)
    return path


# ---------------------------------------------------------------- JEOL (echte Datei, CC0)

def test_jeol_real_file():
    s = core.load(JDF)
    # Kopf: 399,78 MHz, 1H, DMSO-d6, 65536 Punkte bei 7494 Hz, Mitte bei 5 ppm
    assert s.mhz == pytest.approx(399.782198, abs=1e-5)
    assert (s.nucleus, s.solvent, s.from_fid) == ("1H", "DMSO-D6", True)
    assert s.ppm[0] == pytest.approx(5.0 + 7494.005 / 2 / 399.782198, abs=1e-6)
    assert len(s.complex_data) == 131072 and s.ppm[0] > s.ppm[-1]
    # Restsignal von DMSO-d5 bei 2,50 ppm (die Probe ist nicht auf Lösungsmittel referenziert, daher 0,06 ppm Toleranz);
    # Wasser in DMSO-d6 liegt bei 3,33 ppm
    assert _peak(s, 2.5, 0.2) == pytest.approx(2.5, abs=0.06)
    assert _peak(s, 3.33, 0.2) == pytest.approx(3.33, abs=0.06)
    assert s.real.max() > 20 * abs(s.real.min())  # positiv gephast


def test_jeol_reprocess_with_other_lb():
    s = core.load(JDF, from_fid=True, lb=3.0)
    assert s.lb == 3.0 and s.proc["LB"] == 3.0


def test_jeol_sniff(tmp_path):
    assert core.sniff(JDF)
    csv = tmp_path / "x.csv"
    csv.write_text("1,2\n3,4\n")
    assert not core.sniff(csv)
    fake = tmp_path / "fake.jdf"  # gleiche Endung, anderer Inhalt
    fake.write_bytes(b"nicht JEOL" * 10)
    assert not core.sniff(fake)
    assert not core.sniff(tmp_path / "gibt_es_nicht.jdf")


def test_jeol_broken_file(tmp_path):
    bad = tmp_path / "kaputt.jdf"
    bad.write_bytes(JDF.read_bytes()[:2000])
    assert core.sniff(bad)
    with pytest.raises(Exception):
        core.load(bad)


# ---------------------------------------------------------------- Varian/Agilent (synthetisch)

def test_varian_folder_and_files(tmp_path):
    folder = _varian(tmp_path / "probe.fid")
    s = core.load(folder)
    _check_lines(s)
    assert (s.solvent, s.pulprog, s.title) == ("cdcl3", "s2pul", "Test")
    assert len(s.complex_data) == 16384
    assert s.ppm[0] == pytest.approx(CENTRE + SW / 2 / MHZ, abs=1e-3)
    assert core.load(folder / "fid").path == folder  # auch die Datei selbst


def test_varian_reference_line(tmp_path):
    # Referenzlinie 100 Hz weiter: die ganze Achse verschiebt sich um 0,25 ppm
    s = core.load(_varian(tmp_path / "a.fid", rfl=SW / 2 - CENTRE * MHZ + 100.0))
    assert _peak(s, 7.0) == pytest.approx(7.0 - 0.25, abs=0.01)


def test_varian_sniff(tmp_path):
    folder = _varian(tmp_path / "probe.fid")
    assert core.sniff(folder) and core.sniff(folder / "fid") and core.sniff(folder / "procpar")
    leer = tmp_path / "leer"
    leer.mkdir()
    (leer / "fid").write_bytes(b"\0" * 100)  # ohne procpar: kein Varian (z. B. Bruker-Ordner)
    assert not core.sniff(leer)
    csv = tmp_path / "x.csv"
    csv.write_text("1,2\n")
    assert not core.sniff(csv)


# ---------------------------------------------------------------- NMRPipe (synthetisch)

def test_pipe_fid(tmp_path):
    f = _pipe(tmp_path / "test.fid", _fid().astype("complex64"), ft=False)
    assert core.sniff(f)
    s = core.load(f)
    assert s.from_fid and s.nucleus == "1H"
    assert len(s.complex_data) == 16384
    assert _peak(s, 7.0) == pytest.approx(7.0, abs=0.01)


def test_pipe_spectrum(tmp_path):
    spec = np.fft.fftshift(np.fft.fft(_fid()))[::-1].astype("complex64")  # höchste ppm zuerst, wie NMRPipe
    f = _pipe(tmp_path / "test.ft1", spec, ft=True)
    s = core.load(f)
    assert not s.from_fid and len(s.ppm) == 8192
    assert s.ppm[0] == pytest.approx(CENTRE + SW / 2 / MHZ, abs=1e-3)
    assert _peak(s, 7.0) == pytest.approx(7.0, abs=0.01)


def test_pipe_2d_rejected(tmp_path):
    f = _pipe(tmp_path / "test.ft2", np.ones((8, 16), "complex64"), ft=True, ndim=2)
    with pytest.raises(ValueError, match="mehreren Dimensionen"):
        core.load(f)


def test_pipe_sniff(tmp_path):
    csv = tmp_path / "x.ft1"  # Endung passt, Inhalt nicht
    csv.write_text("ppm,intensity\n1,2\n")
    assert not core.sniff(csv)
    txt = tmp_path / "x.csv"
    txt.write_text("1,2\n")
    assert not core.sniff(txt)
    assert not core.sniff(tmp_path)  # Ordner ohne fid/procpar
