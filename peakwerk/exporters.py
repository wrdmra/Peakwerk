"""Austauschformate schreiben (ohne Qt): JCAMP-DX (IR/Raman/UV/XRD und MS-Peaktabelle), mzML (ein Spektrum) und
nmrML (1D). Reine Funktionen; der Aufrufer wählt den Zielpfad (nie in Messdatenordner schreiben)."""
from __future__ import annotations

import base64
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


def _line(s: object) -> str:
    """Einzeiliger ASCII-Text für JCAMP-Kopfwerte."""
    return re.sub(r"\s+", " ", str(s)).strip().encode("ascii", "replace").decode("ascii")


def _xy(x, y) -> tuple[np.ndarray, np.ndarray]:
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.ndim != 1 or x.shape != y.shape or len(x) < 2:
        raise ValueError("x und y brauchen gleich viele Werte (mindestens 2).")
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError("x und y enthalten NaN oder unendliche Werte.")
    return x, y


def _head(title, data_type, xunits, yunits, x, y, meta, cls) -> list[str]:
    head = [f"##TITLE={_line(title)}", "##JCAMP-DX=5.01", f"##DATA TYPE={_line(data_type)}", f"##DATA CLASS={cls}",
            "##ORIGIN=Peakwerk", "##OWNER=-"]
    head += [f"##{_line(k).upper()}={_line(v)}" for k, v in (meta or {}).items()]
    head += [f"##XUNITS={_line(xunits)}", f"##YUNITS={_line(yunits)}", "##XFACTOR=1", "##YFACTOR=1",
             f"##FIRSTX={x[0]:.10g}", f"##LASTX={x[-1]:.10g}", f"##NPOINTS={len(x)}",
             f"##FIRSTY={y[0]:.10g}", f"##MAXY={y.max():.10g}", f"##MINY={y.min():.10g}"]
    return head


def write_jcamp_xy(path, x, y, title, data_type, xunits, yunits, meta=None) -> None:
    """JCAMP-DX 5.01 für IR/Raman/UV/XRD (``data_type`` z. B. INFRARED SPECTRUM). Gleichmäßiges x: ``##XYDATA=(X++(Y..Y))``
    (acht Y-Werte je Zeile), sonst ``##XYPOINTS=(XY..XY)``. Werte als Gleitkomma (AFFN, 8 Stellen), Faktoren 1.

    shortcut: nur AFFN, keine ASDF-Kompression (SQZ/DIF/DUP) und ein Block; Dateien werden größer, aber jeder Leser
    kommt damit klar. Nachrüsten, wenn Dateigröße stört."""
    x, y = _xy(x, y)
    d = np.diff(x)
    uniform = bool(np.all(d != 0) and np.allclose(d, d.mean(), rtol=1e-6, atol=0))
    head = _head(title, data_type, xunits, yunits, x, y, meta, "XYDATA" if uniform else "XYPOINTS")
    if uniform:
        head.append(f"##DELTAX={d.mean():.10g}")
        head.append("##XYDATA=(X++(Y..Y))")
        rows = [f"{x[0] + i * d.mean():.8g} " + " ".join(f"{v:.8g}" for v in y[i:i + 8]) for i in range(0, len(y), 8)]
    else:
        head.append("##XYPOINTS=(XY..XY)")
        rows = [f"{a:.10g}, {b:.8g}" for a, b in zip(x, y)]
    Path(path).write_text("\n".join(head + rows + ["##END="]) + "\n", encoding="ascii", errors="replace")


def write_jcamp_ms(path, mz, intensity, title) -> None:
    """JCAMP-DX ``MASS SPECTRUM`` als Peaktabelle ``##PEAK TABLE=(XY..XY)`` (ein Paar je Zeile)."""
    mz, inten = _xy(mz, intensity)
    head = _head(title, "MASS SPECTRUM", "M/Z", "RELATIVE ABUNDANCE", mz, inten, None, "PEAK TABLE")
    rows = [f"{a:.6f}, {b:.8g}" for a, b in zip(mz, inten)]
    Path(path).write_text("\n".join(head + ["##PEAK TABLE=(XY..XY)"] + rows + ["##END="]) + "\n",
                          encoding="ascii", errors="replace")


def _b64(a: np.ndarray) -> str:
    return base64.b64encode(np.asarray(a, "<f8").tobytes()).decode("ascii")


_MZML_NS = "http://psi.hupo.org/ms/mzml"


def write_mzml(path, mz, intensity, name) -> None:
    """mzML 1.1 mit einem Zentroid-Massenspektrum (MS1): m/z und Intensität als 64-bit float, little endian, ohne
    Kompression, base64.

    shortcut: nicht indiziert (kein ``indexedmzML``), keine Instrumentenangaben (leere Konfiguration) und keine
    Gültigkeitsprüfung gegen das offizielle XSD (lokal nicht verfügbar); nachrüsten, wenn ein Zielprogramm es verlangt."""
    mz, inten = _xy(mz, intensity)
    order = np.argsort(mz)
    mz, inten = mz[order], inten[order]

    def cv(parent, acc, nm, value="", unit=None):
        a = {"cvRef": "MS", "accession": acc, "name": nm, "value": str(value)}
        if unit:
            a.update(unitCvRef="MS", unitAccession=unit[0], unitName=unit[1])
        ET.SubElement(parent, "cvParam", a)

    root = ET.Element("mzML", {"xmlns": _MZML_NS, "version": "1.1.0"})
    cvl = ET.SubElement(root, "cvList", count="1")
    ET.SubElement(cvl, "cv", id="MS", fullName="Proteomics Standards Initiative Mass Spectrometry Ontology",
                  version="4.1.0", URI="https://raw.githubusercontent.com/HUPO-PSI/psi-ms-CV/master/psi-ms.obo")
    fc = ET.SubElement(ET.SubElement(root, "fileDescription"), "fileContent")
    cv(fc, "MS:1000579", "MS1 spectrum")
    cv(fc, "MS:1000127", "centroid spectrum")
    sl = ET.SubElement(root, "softwareList", count="1")
    sw = ET.SubElement(sl, "software", id="peakwerk", version="1")
    cv(sw, "MS:1000799", "custom unreleased software tool", "Peakwerk")
    ic = ET.SubElement(ET.SubElement(root, "instrumentConfigurationList", count="1"), "instrumentConfiguration", id="IC1")
    cv(ic, "MS:1000031", "instrument model")
    dp = ET.SubElement(ET.SubElement(root, "dataProcessingList", count="1"), "dataProcessing", id="dp1")
    pm = ET.SubElement(dp, "processingMethod", order="1", softwareRef="peakwerk")
    cv(pm, "MS:1000544", "Conversion to mzML")
    run = ET.SubElement(root, "run", id="run1", defaultInstrumentConfigurationRef="IC1")
    spl = ET.SubElement(run, "spectrumList", count="1", defaultDataProcessingRef="dp1")
    sp = ET.SubElement(spl, "spectrum", index="0", id=f"scan=1", defaultArrayLength=str(len(mz)))
    cv(sp, "MS:1000511", "ms level", 1)
    cv(sp, "MS:1000127", "centroid spectrum")
    cv(sp, "MS:1000294", "mass spectrum")
    i = int(np.argmax(inten))
    cv(sp, "MS:1000504", "base peak m/z", f"{mz[i]:.10g}", ("MS:1000040", "m/z"))
    cv(sp, "MS:1000505", "base peak intensity", f"{inten[i]:.10g}")
    cv(sp, "MS:1000285", "total ion current", f"{inten.sum():.10g}")
    cv(sp, "MS:1000528", "lowest observed m/z", f"{mz[0]:.10g}", ("MS:1000040", "m/z"))
    cv(sp, "MS:1000527", "highest observed m/z", f"{mz[-1]:.10g}", ("MS:1000040", "m/z"))
    ET.SubElement(sp, "userParam", name="Peakwerk-Name", value=_line(name))
    bl = ET.SubElement(sp, "binaryDataArrayList", count="2")
    for arr, acc, nm, unit in ((mz, "MS:1000514", "m/z array", ("MS:1000040", "m/z")),
                               (inten, "MS:1000515", "intensity array", ("MS:1000131", "number of detector counts"))):
        text = _b64(arr)
        b = ET.SubElement(bl, "binaryDataArray", encodedLength=str(len(text)))
        cv(b, "MS:1000523", "64-bit float")
        cv(b, "MS:1000576", "no compression")
        cv(b, acc, nm, "", unit)
        ET.SubElement(b, "binary").text = text
    ET.indent(root)
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)


_NMRML_NS = "http://nmrml.org/schema"


def write_nmrml(path, spec) -> None:
    """Minimales nmrML für ein 1D-Spektrum (``peakwerk.nmr.core.Spectrum``): Beobachtungskern, Frequenz, Spektralbreite,
    Lösungsmittel, Pulsprogramm und das angezeigte Realspektrum (``spec.real``, float64 little endian, base64, ohne
    Kompression) mit ppm-Achse (``xAxis`` von ``spec.ppm[0]`` bis ``spec.ppm[-1]``).

    shortcut: nur das prozessierte Realspektrum, keine FID (``Spectrum`` hält keine) und kein Imaginärteil; die
    CV-Akzessionen (NMRCV) sind nach Gedächtnis gesetzt und das Dokument ist nicht gegen das nmrML-XSD geprüft
    (lokal nicht verfügbar). Nachrüsten: FID ``fidData`` und Prüfung gegen das XSD, sobald es greifbar ist."""
    real = np.asarray(spec.real, float)
    ppm = np.asarray(spec.ppm, float)
    n = len(real)
    if n < 2 or len(ppm) != n:
        raise ValueError("Spektrum braucht mindestens 2 Punkte und eine passende ppm-Achse.")
    sw_hz = abs(ppm[0] - ppm[-1]) * spec.mhz

    root = ET.Element("nmrML", {"xmlns": _NMRML_NS, "version": "1.0.rc1"})
    cvl = ET.SubElement(root, "cvList")
    ET.SubElement(cvl, "cv", id="NMRCV", fullName="nmrCV", version="1.0.rc1",
                  URI="http://nmrml.org/cv/v1.0.rc1/nmrCV.owl")
    ET.SubElement(cvl, "cv", id="UO", fullName="Units of measurement ontology", version="2012-10-30",
                  URI="http://obo.cvs.sourceforge.net/*checkout*/obo/obo/ontology/phenotype/unit.obo")
    fc = ET.SubElement(ET.SubElement(root, "fileDescription"), "fileContent")
    ET.SubElement(fc, "cvParam", cvRef="NMRCV", accession="NMR:1000000", name="NMR spectrum", value="")
    ET.SubElement(fc, "userParam", name="Titel", value=_line(spec.title))
    sl = ET.SubElement(root, "softwareList")
    ET.SubElement(sl, "software", id="SF1", cvRef="NMRCV", accession="NMR:1400000", name="Peakwerk", version="1")
    ET.SubElement(ET.SubElement(root, "instrumentConfigurationList"), "instrumentConfiguration", id="IC1")

    acq = ET.SubElement(ET.SubElement(root, "acquisition"), "acquisition1D")
    ps = ET.SubElement(acq, "acquisitionParameterSet", numberOfSteadyStateScans="0", numberOfScans="1")
    ET.SubElement(ps, "softwareRef", ref="SF1")
    ET.SubElement(ps, "sampleContainer", cvRef="NMRCV", accession="NMR:1400000", name="tube")
    ET.SubElement(ps, "spinningRate", value="0", unitCvRef="UO", unitAccession="UO:0000106", unitName="hertz")
    ET.SubElement(ps, "sampleAcquisitionTemperature", value="0", unitCvRef="UO", unitAccession="UO:0000012",
                  unitName="kelvin")
    ET.SubElement(ps, "spectralWidth", value=f"{sw_hz:.10g}", unitCvRef="UO", unitAccession="UO:0000106",
                  unitName="hertz")
    ET.SubElement(ps, "irradiationFrequency", value=f"{spec.mhz:.10g}", unitCvRef="UO", unitAccession="UO:0000325",
                  unitName="megahertz")
    ET.SubElement(ps, "pulseSequence").append(
        ET.Element("userParam", name="Pulsprogramm", value=_line(spec.pulprog or "")))
    dd = ET.SubElement(ps, "DirectDimensionParameterSet", decoupled="false", numberOfDataPoints=str(n))
    ET.SubElement(dd, "acquisitionNucleus", cvRef="NMRCV", accession="NMR:1400000", name=_line(spec.nucleus))
    ET.SubElement(dd, "userParam", name="Loesungsmittel",
                  value=_line(spec.solvent or ""))

    sp = ET.SubElement(ET.SubElement(root, "spectrumList"), "spectrum1D", id="SP1", numberOfDataPoints=str(n))
    text = _b64(real)
    ET.SubElement(sp, "spectrumDataArray", compressed="false", byteFormat="Float64", encodedLength=str(len(text))).text = text
    ET.SubElement(sp, "xAxis", unitCvRef="UO", unitAccession="UO:0000169", unitName="parts per million",
                  startValue=f"{ppm[0]:.10g}", endValue=f"{ppm[-1]:.10g}")
    ET.indent(root)
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)
