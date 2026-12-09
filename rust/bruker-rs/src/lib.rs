//! Bruker-Leser für aprogram (ADR-007), Ersatz für die genutzten Teile von nmrglue: JCAMP-Parameter (acqus, procs),
//! Binärdaten (fid, 1r/1i), Digitalfilter und FFT in NMR-Reihenfolge. Verhalten wie nmrglue 0.12, geprüft in
//! `tests/test_bruker.py` gegen nmrglue mit den Daten aus `tests/data`.

#![forbid(unsafe_code)]

use num_complex::Complex64;
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyReadonlyArray1, PyReadonlyArrayDyn};
use pyo3::exceptions::{PyIndexError, PyOSError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use rustfft::FftPlanner;
use std::f64::consts::PI;

// ------------------------------------------------------------------ JCAMP-Parameterdateien

/// Pythons Leerraum (`str.isspace`): Unicode-Leerraum und U+001C bis U+001F.
fn py_ws(c: char) -> bool {
    c.is_whitespace() || ('\x1c'..='\x1f').contains(&c)
}

/// Bytes 0x80–0x9F in cp1252; 0 = nicht belegt (Python wirft dann UnicodeDecodeError).
const CP1252: [u16; 32] = [
    0x20AC, 0, 0x201A, 0x0192, 0x201E, 0x2026, 0x2020, 0x2021, 0x02C6, 0x2030, 0x0160, 0x2039,
    0x0152, 0, 0x017D, 0, 0, 0x2018, 0x2019, 0x201C, 0x201D, 0x2022, 0x2013, 0x2014, 0x02DC,
    0x2122, 0x0161, 0x203A, 0x0153, 0, 0x017E, 0x0178,
];

fn cp1252(bytes: &[u8]) -> PyResult<String> {
    bytes
        .iter()
        .map(|&b| match b {
            0x80..=0x9F => match CP1252[usize::from(b - 0x80)] {
                0 => Err(PyValueError::new_err(format!(
                    "'charmap' codec can't decode byte 0x{b:02x}"
                ))),
                c => Ok(char::from_u32(u32::from(c)).unwrap_or('\u{fffd}')),
            },
            _ => Ok(char::from(b)),
        })
        .collect()
}

/// Zeilen wie `f.readline().rstrip()` einer im Textmodus geöffneten Datei (universelle Zeilenenden);
/// `None` am Dateiende.
struct Lines {
    lines: Vec<String>,
    pos: usize,
}

impl Lines {
    fn new(text: &str) -> Self {
        let t = text.replace("\r\n", "\n").replace('\r', "\n");
        let mut lines: Vec<String> = t
            .split_inclusive('\n')
            .map(|l| l.trim_end_matches(py_ws).to_string())
            .collect();
        if lines.last().is_some_and(String::is_empty) && !t.ends_with('\n') {
            lines.pop();
        }
        Lines { lines, pos: 0 }
    }

    fn next(&mut self) -> Option<String> {
        let l = self.lines.get(self.pos).cloned();
        self.pos += 1;
        l
    }
}

fn chars_slice(s: &str, from: usize, back: usize) -> String {
    let n = s.chars().count();
    s.chars()
        .skip(from)
        .take(n.saturating_sub(from + back))
        .collect()
}

/// `parse_jcamp_value`: Zahl über Pythons `float`/`int`, sonst der Text.
fn value<'py>(py: Python<'py>, t: &str) -> PyResult<Bound<'py, PyAny>> {
    if t.is_empty() {
        return Ok(py.None().into_bound(py));
    }
    if t.starts_with('<') && t.ends_with('>') {
        return Ok(chars_slice(t, 1, 1).into_pyobject(py)?.into_any());
    }
    let builtins = py.import("builtins")?;
    let conv = if t.contains('.') || t.contains('e') || t.contains("inf") {
        "float"
    } else {
        "int"
    };
    Ok(builtins.getattr(conv)?.call1((t,)).unwrap_or_else(|_| {
        t.into_pyobject(py)
            .map_or_else(|_| py.None().into_bound(py), |s| s.into_any())
    }))
}

/// `parse_jcamp_line`; `Err` heißt: Zeile nicht lesbar (nmrglue warnt und überspringt sie).
fn parse_line<'py>(
    py: Python<'py>,
    line: &str,
    f: &mut Lines,
) -> Result<(String, Bound<'py, PyAny>), ()> {
    let eq = line.find('=').ok_or(())?;
    let key = line.get(3..eq).ok_or(())?.to_string();
    let mut text = line[eq + 1..].trim_start_matches(py_ws).to_string();
    if text.contains('<') {
        while !text.contains('>') {
            // shortcut: nmrglue liest am Dateiende ohne „>“ endlos weiter; hier endet die Zeichenkette dort
            let Some(next) = f.next() else { break };
            text += "\n";
            text += &next;
        }
        let v = chars_slice(&text, 1, 1);
        return Ok((key, v.into_pyobject(py).map_err(|_| ())?.into_any()));
    }
    if text.contains('(') {
        let dots = line.find("..").ok_or(())?;
        let close = line.find(')').ok_or(())?;
        let inner = line.get(dots + 2..close).ok_or(())?;
        let num: i64 = py
            .import("builtins")
            .and_then(|b| b.getattr("int")?.call1((inner,)))
            .and_then(|n| n.extract())
            .map_err(|_| ())?;
        let num = num.saturating_add(1);
        let list = PyList::empty(py);
        for t in line[close + 1..].split(py_ws).filter(|t| !t.is_empty()) {
            list.append(value(py, t).map_err(|_| ())?).map_err(|_| ())?;
        }
        while (list.len() as i64) < num {
            // shortcut: nmrglue liest bei zu wenigen Werten endlos weiter; hier endet die Liste am Dateiende
            let Some(next) = f.next() else { break };
            for t in next.split(py_ws).filter(|t| !t.is_empty()) {
                list.append(value(py, t).map_err(|_| ())?).map_err(|_| ())?;
            }
        }
        return Ok((key, list.into_any()));
    }
    let v = match text.as_str() {
        "yes" => true
            .into_pyobject(py)
            .map_err(|_| ())?
            .to_owned()
            .into_any(),
        "no" => false
            .into_pyobject(py)
            .map_err(|_| ())?
            .to_owned()
            .into_any(),
        _ => value(py, &text).map_err(|_| ())?,
    };
    Ok((key, v))
}

fn parse_file<'py>(py: Python<'py>, text: &str, dic: &Bound<'py, PyDict>) -> PyResult<()> {
    let core = PyList::empty(py);
    let comments = PyList::empty(py);
    dic.set_item("_coreheader", &core)?;
    dic.set_item("_comments", &comments)?;
    let mut f = Lines::new(text);
    while let Some(line) = f.next() {
        if line.is_empty() || line.starts_with("##END=") {
            break;
        }
        if line.starts_with("$$") {
            comments.append(&line)?;
        } else if line.starts_with("##") {
            match line.chars().nth(2) {
                None => return Err(PyIndexError::new_err("string index out of range")),
                Some('$') => {
                    if let Ok((k, v)) = parse_line(py, &line, &mut f) {
                        dic.set_item(k, v)?;
                    }
                }
                Some(_) => core.append(&line)?,
            }
        }
    }
    Ok(())
}

/// Wie `nmrglue.bruker.read_jcamp`: utf-8, bei Fehlern cp1252.
/// shortcut: nach einem Fehler im utf-8-Durchgang beginnt der zweite Durchgang leer (nmrglue hängt die schon
/// gelesenen Kopf- und Kommentarzeilen ein zweites Mal an); nur `_coreheader`/`_comments` können sich unterscheiden.
#[pyfunction]
fn read_jcamp(py: Python<'_>, filename: &str) -> PyResult<Py<PyDict>> {
    let bytes =
        std::fs::read(filename).map_err(|e| PyOSError::new_err(format!("{e}: {filename}")))?;
    if let Ok(text) = std::str::from_utf8(&bytes) {
        let dic = PyDict::new(py);
        if parse_file(py, text, &dic).is_ok() {
            return Ok(dic.unbind());
        }
    }
    let dic = PyDict::new(py);
    parse_file(py, &cp1252(&bytes)?, &dic)?;
    Ok(dic.unbind())
}

// ------------------------------------------------------------------ Binärdaten

fn words(filename: &str, big: bool, isfloat: bool) -> PyResult<Vec<f64>> {
    let bytes =
        std::fs::read(filename).map_err(|e| PyOSError::new_err(format!("{e}: {filename}")))?;
    let size = if isfloat { 8 } else { 4 };
    if bytes.len() % size != 0 {
        return Err(PyValueError::new_err(
            "buffer size must be a multiple of element size",
        ));
    }
    Ok(bytes
        .chunks_exact(size)
        .map(|c| match (isfloat, big) {
            (true, true) => f64::from_be_bytes(c.try_into().unwrap_or_default()),
            (true, false) => f64::from_le_bytes(c.try_into().unwrap_or_default()),
            (false, true) => f64::from(i32::from_be_bytes(c.try_into().unwrap_or_default())),
            (false, false) => f64::from(i32::from_le_bytes(c.try_into().unwrap_or_default())),
        })
        .collect())
}

/// `get_data` + `complexify_data`: Werte der Datei, bei `cplex` paarweise als komplexe Zahlen (Real, Imaginär).
/// Ohne `cplex` int32- bzw. float64-Werte wie nmrglue.
#[pyfunction]
fn read_binary(
    py: Python<'_>,
    filename: &str,
    big: bool,
    isfloat: bool,
    cplex: bool,
) -> PyResult<Py<PyAny>> {
    let w = words(filename, big, isfloat)?;
    if !cplex {
        return Ok(if isfloat {
            w.into_pyarray(py).into_any().unbind()
        } else {
            w.into_iter()
                .map(|x| x as i32)
                .collect::<Vec<i32>>()
                .into_pyarray(py)
                .into_any()
                .unbind()
        });
    }
    if w.len() % 2 != 0 {
        let n = w.len() / 2;
        return Err(PyValueError::new_err(format!(
            "operands could not be broadcast together with shapes ({},) ({n},) ",
            n + 1
        )));
    }
    let c: Vec<Complex64> = w
        .as_chunks::<2>()
        .0
        .iter()
        .map(|p| Complex64::new(p[0], p[1]))
        .collect();
    Ok(c.into_pyarray(py).into_any().unbind())
}

/// `get_data` für 1r/1i: die Werte als float64, ungeskaliert (NC_proc rechnet der Aufrufer wie nmrglue).
#[pyfunction]
fn read_pdata_binary(
    py: Python<'_>,
    filename: &str,
    big: bool,
    isfloat: bool,
) -> PyResult<Py<PyAny>> {
    Ok(words(filename, big, isfloat)?
        .into_pyarray(py)
        .into_any()
        .unbind())
}

// ------------------------------------------------------------------ FFT und Digitalfilter

fn shift(v: &mut [Complex64], inverse: bool) {
    let n = v.len();
    if n > 0 {
        if inverse {
            v.rotate_left(n / 2)
        } else {
            v.rotate_right(n / 2)
        }
    }
}

fn transform(v: &mut [Complex64], forward: bool) {
    if v.is_empty() {
        return;
    }
    let mut p = FftPlanner::new();
    let f = if forward {
        p.plan_fft_forward(v.len())
    } else {
        p.plan_fft_inverse(v.len())
    };
    f.process(v);
}

/// `f` auf jede Zeile (letzte Achse) eines 1D- oder 2D-Felds anwenden; alle Zeilen werden gleich lang.
fn rows(
    py: Python<'_>,
    data: &PyReadonlyArrayDyn<'_, Complex64>,
    f: impl Fn(Vec<Complex64>) -> Vec<Complex64>,
) -> PyResult<Py<PyAny>> {
    let a = data.as_array();
    match a.ndim() {
        1 => Ok(f(a.iter().copied().collect())
            .into_pyarray(py)
            .into_any()
            .unbind()),
        2 => {
            let out: Vec<Vec<Complex64>> = a
                .outer_iter()
                .map(|r| f(r.iter().copied().collect()))
                .collect();
            let cols = out.first().map_or(0, Vec::len);
            let flat: Vec<Complex64> = out.into_iter().flatten().collect();
            let arr = Array2::from_shape_vec((a.shape()[0], cols), flat)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
            Ok(arr.into_pyarray(py).into_any().unbind())
        }
        n => Err(PyValueError::new_err(format!(
            "nur 1D- und 2D-Daten, nicht {n}D"
        ))),
    }
}

/// `nmrglue.proc_base.fft`: FFT in NMR-Reihenfolge (`fftshift(fft(data))`) entlang der letzten Achse.
#[pyfunction]
fn fft(py: Python<'_>, data: PyReadonlyArrayDyn<'_, Complex64>) -> PyResult<Py<PyAny>> {
    rows(py, &data, |mut v| {
        transform(&mut v, true);
        shift(&mut v, false);
        v
    })
}

/// `nmrglue.bruker.reorder_submatrix` für 2D: die Datei speichert das Spektrum in Blöcken von `sub` Punkten.
/// shortcut: nur wenn `shape` ein Vielfaches von `sub` ist; sonst liest der Aufrufer über nmrglue.
#[pyfunction]
fn reorder_submatrix(
    py: Python<'_>,
    data: PyReadonlyArray1<'_, f64>,
    shape: (usize, usize),
    sub: (usize, usize),
) -> PyResult<Py<PyAny>> {
    let d = data.as_slice()?;
    let (r, c) = shape;
    let (sr, sc) = sub;
    if sr == 0 || sc == 0 || r % sr != 0 || c % sc != 0 || d.len() != r * c {
        return Err(PyValueError::new_err("Untermatrix passt nicht zur Größe"));
    }
    let mut out = Array2::<f64>::zeros((r, c));
    let per_row = c / sc;
    for (k, block) in d.chunks_exact(sr * sc).enumerate() {
        let (bi, bj) = (k / per_row, k % per_row);
        for i in 0..sr {
            for j in 0..sc {
                out[[bi * sr + i, bj * sc + j]] = block[i * sc + j];
            }
        }
    }
    Ok(out.into_pyarray(py).into_any().unbind())
}

/// Gruppenlaufzeit des Bruker-Digitalfilters je DSPFVS und DECIM (Tabelle aus nmrglue, nach W. M. Westler und
/// F. Abildgaard).
#[expect(
    clippy::excessive_precision,
    reason = "Werte wörtlich aus nmrglue; ergeben dieselben f64 wie in Python"
)]
const DSP: [(i64, &[(f64, f64)]); 4] = [
    (
        10,
        &[
            (2.0, 44.75),
            (3.0, 33.5),
            (4.0, 66.625),
            (6.0, 59.083333333333333),
            (8.0, 68.5625),
            (12.0, 60.375),
            (16.0, 69.53125),
            (24.0, 61.020833333333333),
            (32.0, 70.015625),
            (48.0, 61.34375),
            (64.0, 70.2578125),
            (96.0, 61.505208333333333),
            (128.0, 70.37890625),
            (192.0, 61.5859375),
            (256.0, 70.439453125),
            (384.0, 61.626302083333333),
            (512.0, 70.4697265625),
            (768.0, 61.646484375),
            (1024.0, 70.48486328125),
            (1536.0, 61.656575520833333),
            (2048.0, 70.492431640625),
        ],
    ),
    (
        11,
        &[
            (2.0, 46.0),
            (3.0, 36.5),
            (4.0, 48.0),
            (6.0, 50.166666666666667),
            (8.0, 53.25),
            (12.0, 69.5),
            (16.0, 72.25),
            (24.0, 70.166666666666667),
            (32.0, 72.75),
            (48.0, 70.5),
            (64.0, 73.0),
            (96.0, 70.666666666666667),
            (128.0, 72.5),
            (192.0, 71.333333333333333),
            (256.0, 72.25),
            (384.0, 71.666666666666667),
            (512.0, 72.125),
            (768.0, 71.833333333333333),
            (1024.0, 72.0625),
            (1536.0, 71.916666666666667),
            (2048.0, 72.03125),
        ],
    ),
    (
        12,
        &[
            (2.0, 46.0),
            (3.0, 36.5),
            (4.0, 48.0),
            (6.0, 50.166666666666667),
            (8.0, 53.25),
            (12.0, 69.5),
            (16.0, 71.625),
            (24.0, 70.166666666666667),
            (32.0, 72.125),
            (48.0, 70.5),
            (64.0, 72.375),
            (96.0, 70.666666666666667),
            (128.0, 72.5),
            (192.0, 71.333333333333333),
            (256.0, 72.25),
            (384.0, 71.666666666666667),
            (512.0, 72.125),
            (768.0, 71.833333333333333),
            (1024.0, 72.0625),
            (1536.0, 71.916666666666667),
            (2048.0, 72.03125),
        ],
    ),
    (
        13,
        &[
            (2.0, 2.75),
            (3.0, 2.8333333333333333),
            (4.0, 2.875),
            (6.0, 2.9166666666666667),
            (8.0, 2.9375),
            (12.0, 2.9583333333333333),
            (16.0, 2.96875),
            (24.0, 2.9791666666666667),
            (32.0, 2.984375),
            (48.0, 2.9895833333333333),
            (64.0, 2.9921875),
            (96.0, 2.9947916666666667),
        ],
    ),
];

/// `nmrglue.bruker.rm_dig_filter` (mit abgeschnittener Gruppenlaufzeit, ohne post_proc): Frequenzverschiebung
/// um die Gruppenlaufzeit (`fsh2`), Anfang mit dem gespiegelten Ende auffüllen, Ende abschneiden.
#[pyfunction]
fn rm_dig_filter(
    py: Python<'_>,
    data: PyReadonlyArrayDyn<'_, Complex64>,
    decim: f64,
    dspfvs: i64,
    grpdly: f64,
) -> PyResult<Py<PyAny>> {
    let phase = if grpdly > 0.0 {
        grpdly
    } else if dspfvs >= 14 {
        0.0
    } else {
        let table = DSP
            .iter()
            .find(|t| t.0 == dspfvs)
            .ok_or_else(|| PyValueError::new_err("dspfvs not in lookup table"))?
            .1;
        table
            .iter()
            .find(|e| e.0 == decim)
            .ok_or_else(|| PyValueError::new_err("decim not in lookup table"))?
            .1
    };
    let phase = phase.floor();
    let skip = (phase + 2.0).floor() as i64;
    let add = (skip - 6).max(0) as usize;
    rows(py, &data, |v| fsh2_cut(v, phase, skip, add))
}

fn fsh2_cut(mut v: Vec<Complex64>, phase: f64, skip: i64, add: usize) -> Vec<Complex64> {
    let n = v.len();
    let s = n as f64;
    // fsh2: fft_positive(exp(2πi·pts·k/n) · ifft_positive(data))
    shift(&mut v, true);
    transform(&mut v, true);
    let inv = 1.0 / s;
    for (k, x) in v.iter_mut().enumerate() {
        let theta = 2.0 * PI * phase * k as f64 / s;
        *x = Complex64::new(theta.cos(), theta.sin()) * (*x * inv);
    }
    transform(&mut v, false);
    for x in v.iter_mut() {
        *x *= inv;
    }
    shift(&mut v, false);
    for x in v.iter_mut() {
        *x *= s;
    }
    let add = add.min(n);
    let tail: Vec<Complex64> = (0..add).map(|i| v[n - 1 - i]).collect();
    for (x, t) in v.iter_mut().zip(tail) {
        *x += t;
    }
    v.truncate(n.saturating_sub(skip.max(0) as usize));
    v
}

#[pymodule]
#[pyo3(name = "_native")]
fn native_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(read_jcamp, m)?)?;
    m.add_function(wrap_pyfunction!(read_binary, m)?)?;
    m.add_function(wrap_pyfunction!(read_pdata_binary, m)?)?;
    m.add_function(wrap_pyfunction!(fft, m)?)?;
    m.add_function(wrap_pyfunction!(rm_dig_filter, m)?)?;
    m.add_function(wrap_pyfunction!(reorder_submatrix, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zeilen() {
        let mut l = Lines::new("##A= 1  \r\n##B=<x>\n");
        assert_eq!(l.next().as_deref(), Some("##A= 1"));
        assert_eq!(l.next().as_deref(), Some("##B=<x>"));
        assert_eq!(l.next(), None);
        assert_eq!(chars_slice("<äb>", 1, 1), "äb");
    }

    #[test]
    fn fft_reihenfolge() {
        let mut v = vec![Complex64::new(1.0, 0.0); 4];
        transform(&mut v, true);
        shift(&mut v, false);
        assert_eq!(v[2], Complex64::new(4.0, 0.0));
    }
}
