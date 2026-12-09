//! Rechenkerne des NMR-Spektrums (`aprogram/nmr/core.py`) als PyO3-Modul `nmrspec_rs._native`.
//! Handgeschrieben (ADR-011), Arrays kommen als numpy-Felder: nur Rauschen und sino-Fenster, die mit Rust 10–25×
//! schneller sind. Peaksuche, Halbwertsbreite und Signalbereiche waren nicht schneller und bleiben Python.

use aprogram_common::{median, np_sum};
use numpy::PyReadonlyArray1;
use pyo3::prelude::*;

fn vec(a: &PyReadonlyArray1<'_, f64>) -> Vec<f64> {
    a.as_array().iter().copied().collect()
}

/// `np.std(y, ddof=ddof)`: Mittelwert und Quadratsumme paarweise summiert wie numpy.
fn np_std(y: &[f64], ddof: usize) -> f64 {
    let n = y.len() as f64;
    let mean = np_sum(y) / n;
    let sq: Vec<f64> = y.iter().map(|v| (v - mean) * (v - mean)).collect();
    (np_sum(&sq) / (n - ddof as f64)).sqrt()
}

/// Standardabweichung (ddof=1) nach Abzug der Ausgleichsgeraden.
/// shortcut: Gerade in geschlossener Form statt numpys lstsq, gleich bis auf Rundung (~1e-15 relativ).
fn detrended(y: &[f64]) -> f64 {
    let n = y.len();
    if n < 2 {
        return f64::NAN;
    }
    let xm = (n - 1) as f64 / 2.0;
    let ym = np_sum(y) / n as f64;
    let (mut sxy, mut sxx) = (0.0, 0.0);
    for (i, v) in y.iter().enumerate() {
        let dx = i as f64 - xm;
        sxy += dx * (v - ym);
        sxx += dx * dx;
    }
    let slope = sxy / sxx;
    let r: Vec<f64> = y
        .iter()
        .enumerate()
        .map(|(i, v)| v - (ym + slope * (i as f64 - xm)))
        .collect();
    np_std(&r, 1)
}

/// `Spectrum.noise`: Median der Standardabweichungen von 64 Abschnitten (`np.array_split`).
#[pyfunction]
fn noise(real: PyReadonlyArray1<'_, f64>) -> f64 {
    let y = vec(&real);
    let (q, r) = (y.len() / 64, y.len() % 64);
    let mut start = 0;
    let stds: Vec<f64> = (0..64)
        .map(|k| {
            let len = q + usize::from(k < r);
            let seg = &y[start..start + len];
            start += len;
            np_std(seg, 0)
        })
        .collect();
    median(&stds)
}

/// `_detrended_std`: Rauschen eines Abschnitts ohne linearen Trend.
#[pyfunction]
fn detrended_std(y: PyReadonlyArray1<'_, f64>) -> f64 {
    detrended(&vec(&y))
}

/// Ruhigstes Fenster für `sino` (1/64 des Spektrums, halb überlappend, nicht am Signal `top`): (a, b) oder None.
#[pyfunction]
fn quiet_window(real: PyReadonlyArray1<'_, f64>, top: i64) -> Option<(usize, usize)> {
    let y = vec(&real);
    let n = y.len();
    let w = (n / 64).max(16);
    let mut best: Option<(f64, usize, usize)> = None;
    let mut a = 0;
    while a + w <= n {
        let b = a + w - 1;
        let near = a as i64 - w as i64 <= top && top <= (b + w) as i64;
        if !near {
            let s = detrended(&y[a..=b]);
            if best.is_none_or(|(bs, _, _)| s < bs) {
                best = Some((s, a, b));
            }
        }
        a += w / 2;
    }
    best.map(|(_, a, b)| (a, b))
}

#[pymodule]
#[pyo3(name = "_native")]
fn native_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(noise, m)?)?;
    m.add_function(wrap_pyfunction!(detrended_std, m)?)?;
    m.add_function(wrap_pyfunction!(quiet_window, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn std_wie_numpy() {
        assert_eq!(np_std(&[1.0, 2.0, 3.0, 4.0], 0), 1.25f64.sqrt());
        assert!((np_std(&[1.0, 2.0, 3.0, 4.0], 1) - (5.0f64 / 3.0).sqrt()).abs() < 1e-15);
    }

    #[test]
    fn gerade_ohne_rest() {
        assert!(detrended(&[1.0, 3.0, 5.0, 7.0, 9.0]).abs() < 1e-14);
        assert!(detrended(&[1.0]).is_nan());
    }
}
