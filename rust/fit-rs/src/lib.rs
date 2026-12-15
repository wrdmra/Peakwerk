//! Kleinste-Quadrate-Fits als PyO3-Modul `fit_rs._native` (handgeschrieben wie bruker-rs, ADR-011).
//! Ersetzt `scipy.optimize.least_squares` im Decay-Fit. Geprüft wird nicht gegen scipys Endpunkt (scipy hält
//! bei überbestimmten Fits bis 1e-3 relativ vor dem Optimum an), sondern: χ² nicht schlechter, Parameter
//! innerhalb max(1e-5 relativ, 1 % ihrer Unsicherheit) – siehe tests/test_fit.py.

use peakwerk_common::interp_at;
use numpy::{IntoPyArray, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Gewichtete Residuen und Jacobi-Matrix (Spalte je Parameter) an der Stelle `p`.
trait Problem {
    fn eval(&self, p: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>);
}

/// Lineares System `a·x = b` (klein, symmetrisch positiv definit) per Cholesky; None, wenn nicht positiv.
fn cholesky_solve(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let mut l = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let s: f64 = a[i][j] - (0..j).map(|k| l[i][k] * l[j][k]).sum::<f64>();
            if i == j {
                if s <= 0.0 || !s.is_finite() {
                    return None;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    let mut y = vec![0.0; n];
    for i in 0..n {
        y[i] = (b[i] - (0..i).map(|k| l[i][k] * y[k]).sum::<f64>()) / l[i][i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        x[i] = (y[i] - (i + 1..n).map(|k| l[k][i] * x[k]).sum::<f64>()) / l[i][i];
    }
    Some(x)
}

fn half_sq(r: &[f64]) -> f64 {
    0.5 * r.iter().map(|v| v * v).sum::<f64>()
}

/// Levenberg-Marquardt mit Grenzen: Parameter an einer Grenze, deren Gradient nach außen zeigt, bleiben fest,
/// der Schritt der übrigen wird auf den Kasten projiziert. Skalierung nach Moré (diag(JᵀJ), nie kleiner werdend),
/// Dämpfung nach Nielsen. Läuft bis zum Optimum (keine Verbesserung mehr in den letzten Bits).
fn lm(prob: &impl Problem, x0: &[f64], lo: &[f64], hi: &[f64]) -> Vec<f64> {
    let np = x0.len();
    let mut x: Vec<f64> = (0..np).map(|i| x0[i].clamp(lo[i], hi[i])).collect();
    let (mut r, mut jac) = prob.eval(&x);
    let mut cost = half_sq(&r);
    let mut d = vec![0.0f64; np];
    let (mut lambda, mut nu) = (-1.0f64, 2.0);
    let mut quiet = 0;
    for _ in 0..5000 {
        let a: Vec<Vec<f64>> = (0..np)
            .map(|i| {
                (0..np)
                    .map(|j| jac[i].iter().zip(&jac[j]).map(|(u, v)| u * v).sum())
                    .collect()
            })
            .collect();
        let g: Vec<f64> = (0..np)
            .map(|i| jac[i].iter().zip(&r).map(|(u, v)| u * v).sum())
            .collect();
        for i in 0..np {
            d[i] = d[i].max(a[i][i]).max(1e-300);
        }
        if lambda < 0.0 {
            lambda = 1e-3 * (0..np).map(|i| a[i][i]).fold(0.0, f64::max).max(1e-300);
        }
        let free: Vec<usize> = (0..np)
            .filter(|&i| !((x[i] <= lo[i] && g[i] > 0.0) || (x[i] >= hi[i] && g[i] < 0.0)))
            .collect();
        if free.is_empty() || free.iter().all(|&i| g[i] == 0.0) {
            break;
        }
        let m: Vec<Vec<f64>> = free
            .iter()
            .map(|&i| {
                free.iter()
                    .map(|&j| a[i][j] + if i == j { lambda * d[i] } else { 0.0 })
                    .collect()
            })
            .collect();
        let rhs: Vec<f64> = free.iter().map(|&i| -g[i]).collect();
        let Some(step) = cholesky_solve(&m, &rhs) else {
            lambda *= nu;
            nu *= 2.0;
            if lambda > 1e300 {
                break;
            }
            continue;
        };
        let mut xn = x.clone();
        for (k, &i) in free.iter().enumerate() {
            xn[i] = (x[i] + step[k]).clamp(lo[i], hi[i]);
        }
        let dx: Vec<f64> = (0..np).map(|i| xn[i] - x[i]).collect();
        if dx
            .iter()
            .zip(&x)
            .all(|(s, v)| s.abs() <= 1e-15 * v.abs().max(1e-300))
        {
            break; // Schritt unter der Rechengenauigkeit
        }
        // vorhergesagte Abnahme des quadratischen Modells für den tatsächlichen (projizierten) Schritt
        let quad: f64 = (0..np)
            .map(|i| dx[i] * (0..np).map(|j| a[i][j] * dx[j]).sum::<f64>())
            .sum();
        let pred = -(dx.iter().zip(&g).map(|(s, v)| s * v).sum::<f64>() + 0.5 * quad);
        let (rn, jn) = prob.eval(&xn);
        let cn = half_sq(&rn);
        if cn.is_finite() && cn < cost {
            let rho = if pred > 0.0 { (cost - cn) / pred } else { 1.0 };
            quiet = if cost - cn <= 1e-15 * cost {
                quiet + 1
            } else {
                0
            };
            (x, r, jac, cost) = (xn, rn, jn, cn);
            lambda *= (1.0f64 / 3.0).max(1.0 - (2.0 * rho - 1.0).powi(3));
            nu = 2.0;
            if quiet >= 3 {
                break;
            }
        } else {
            lambda *= nu;
            nu *= 2.0;
            if lambda > 1e300 {
                break;
            }
        }
    }
    x
}

/// Abklingkurve mit `n` Exponentialtermen. Tail: bg + Σ a·exp(−(t−t_ref)/τ). Mit IRF: bg + (IRF um s verschoben
/// ⊛ Σ a·exp(−(t−t₀)/τ)), abgeschnitten auf die Länge von t – wie `peakwerk.decay.core.fit`.
struct Decay {
    t: Vec<f64>,
    y: Vec<f64>,
    w: Vec<f64>,
    idx: Vec<usize>, // ausgewertete Punkte (Maske)
    irf: Option<Vec<f64>>,
    n: usize,
    t_ref: f64,
}

/// Faltung `(a ⊛ b)[k]` für k ≤ kmax (wie `np.convolve(a, b)[:len]`).
/// Die IRF ist nach dem Abschneiden des Untergrunds meist null: nur ihre Nicht-Null-Kanäle zählen.
fn conv(a: &[f64], b: &[f64], kmax: usize) -> Vec<f64> {
    let nz: Vec<usize> = (0..=kmax).filter(|&j| a[j] != 0.0).collect();
    let mut out = vec![0.0; kmax + 1];
    for &j in &nz {
        let aj = a[j];
        for (o, bv) in out[j..].iter_mut().zip(b) {
            *o += aj * bv;
        }
    }
    out
}

impl Decay {
    fn shifted(&self, irf: &[f64], s: f64) -> Vec<f64> {
        self.t
            .iter()
            .map(|&ti| interp_at(ti - s, &self.t, irf, 0.0, 0.0).unwrap_or(0.0))
            .collect()
    }

    /// Modellwerte an allen Punkten bis zum letzten ausgewerteten (nur Reconvolution) und Ableitungen.
    fn model(&self, p: &[f64], with_jac: bool) -> (Vec<f64>, Vec<Vec<f64>>) {
        let n = self.n;
        let kmax = *self.idx.last().unwrap_or(&0);
        let len = kmax + 1;
        let t0 = if self.irf.is_some() {
            self.t[0]
        } else {
            self.t_ref
        };
        let mut f = vec![p[2 * n]; len];
        let mut cols = vec![];
        let terms: Vec<(Vec<f64>, Vec<f64>)> = (0..n)
            .map(|i| {
                let (a, tau) = (p[i], p[n + i]);
                let e: Vec<f64> = self.t[..len]
                    .iter()
                    .map(|&ti| (-(ti - t0) / tau).exp())
                    .collect();
                let de: Vec<f64> = self.t[..len]
                    .iter()
                    .zip(&e)
                    .map(|(&ti, &ei)| a * ei * (ti - t0) / (tau * tau))
                    .collect();
                (e, de)
            })
            .collect();
        match &self.irf {
            None => {
                for (i, (e, _)) in terms.iter().enumerate() {
                    for k in 0..len {
                        f[k] += p[i] * e[k];
                    }
                }
                if with_jac {
                    cols.extend(terms.iter().map(|(e, _)| e.clone()));
                    cols.extend(terms.iter().map(|(_, de)| de.clone()));
                    cols.push(vec![1.0; len]);
                }
            }
            Some(irf) => {
                let s = p[2 * n + 1];
                let irf_s = self.shifted(irf, s);
                let dec: Vec<f64> = (0..len)
                    .map(|k| (0..n).map(|i| p[i] * terms[i].0[k]).sum())
                    .collect();
                for (fk, c) in f.iter_mut().zip(conv(&irf_s, &dec, kmax)) {
                    *fk += c;
                }
                if with_jac {
                    cols.extend(terms.iter().map(|(e, _)| conv(&irf_s, e, kmax)));
                    cols.extend(terms.iter().map(|(_, de)| conv(&irf_s, de, kmax)));
                    cols.push(vec![1.0; len]);
                    // Verschiebung: zentrale Differenz (die IRF ist stückweise linear interpoliert)
                    let dt =
                        (self.t[len.min(self.t.len() - 1)] - self.t[0]).abs() / len.max(1) as f64;
                    let h = 1e-6 * s.abs().max(dt).max(1e-300);
                    let plus = conv(&self.shifted(irf, s + h), &dec, kmax);
                    let minus = conv(&self.shifted(irf, s - h), &dec, kmax);
                    cols.push(
                        plus.iter()
                            .zip(&minus)
                            .map(|(u, v)| (u - v) / (2.0 * h))
                            .collect(),
                    );
                }
            }
        }
        (f, cols)
    }
}

impl Problem for Decay {
    fn eval(&self, p: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>) {
        let (f, cols) = self.model(p, true);
        let r = self
            .idx
            .iter()
            .map(|&k| (f[k] - self.y[k]) * self.w[k])
            .collect();
        let jac = cols
            .iter()
            .map(|c| self.idx.iter().map(|&k| c[k] * self.w[k]).collect())
            .collect();
        (r, jac)
    }
}

fn arr(a: &PyReadonlyArray1<'_, f64>) -> Vec<f64> {
    a.as_array().iter().copied().collect()
}

/// Decay-Fit: Parameter [a₁…aₙ, τ₁…τₙ, bg(, s)] ab `p0` innerhalb [lo, hi]. `mask` wählt die ausgewerteten
/// Punkte, `w` sind die Gewichte, `irf` (schon normiert) schaltet auf Reconvolution.
#[pyfunction]
#[pyo3(signature = (t, y, w, mask, n, t_ref, p0, lo, hi, irf=None))]
#[expect(clippy::too_many_arguments, reason = "Spiegel der Python-Signatur")]
fn decay(
    py: Python<'_>,
    t: PyReadonlyArray1<'_, f64>,
    y: PyReadonlyArray1<'_, f64>,
    w: PyReadonlyArray1<'_, f64>,
    mask: PyReadonlyArray1<'_, bool>,
    n: usize,
    t_ref: f64,
    p0: PyReadonlyArray1<'_, f64>,
    lo: PyReadonlyArray1<'_, f64>,
    hi: PyReadonlyArray1<'_, f64>,
    irf: Option<PyReadonlyArray1<'_, f64>>,
) -> PyResult<Py<PyAny>> {
    let prob = Decay {
        t: arr(&t),
        y: arr(&y),
        w: arr(&w),
        idx: mask
            .as_array()
            .iter()
            .enumerate()
            .filter(|(_, m)| **m)
            .map(|(i, _)| i)
            .collect(),
        irf: irf.as_ref().map(arr),
        n,
        t_ref,
    };
    let np = 2 * n + if prob.irf.is_some() { 2 } else { 1 };
    let (p0, lo, hi) = (arr(&p0), arr(&lo), arr(&hi));
    let lens = [
        prob.y.len(),
        prob.w.len(),
        mask.len()?,
        prob.irf.as_ref().map_or(prob.t.len(), Vec::len),
    ];
    if prob.idx.is_empty()
        || lens.iter().any(|&l| l != prob.t.len())
        || [p0.len(), lo.len(), hi.len()] != [np; 3]
    {
        return Err(PyValueError::new_err(
            "Längen von t, y, w, mask, irf oder Parametern passen nicht",
        ));
    }
    let mut p = lm(&prob, &p0, &lo, &hi);
    if prob.irf.is_some() {
        // Die verschobene IRF ist stückweise linear: liegt das Optimum auf einem Knick (Verschiebung = ganze
        // Kanäle), bleibt LM dort hängen. Abwechselnd mit fester Verschiebung nachrechnen, solange χ² sinkt.
        let cost = |p: &[f64]| half_sq(&prob.eval(p).0);
        let s = np - 1;
        for _ in 0..5 {
            let (mut lo2, mut hi2) = (lo.clone(), hi.clone());
            (lo2[s], hi2[s]) = (p[s], p[s]);
            let fixed = lm(&prob, &p, &lo2, &hi2);
            let again = lm(&prob, &fixed, &lo, &hi);
            let best = if cost(&again) <= cost(&fixed) {
                again
            } else {
                fixed
            };
            if cost(&best) >= cost(&p) * (1.0 - 1e-12) {
                break;
            }
            p = best;
        }
    }
    Ok(p.into_pyarray(py).into_any().unbind())
}

#[pymodule]
#[pyo3(name = "_native")]
fn native_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(decay, m)?)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mono_exakt() {
        let t: Vec<f64> = (0..200).map(|i| i as f64 * 0.05).collect();
        let y: Vec<f64> = t
            .iter()
            .map(|&ti| 2.0 + 100.0 * (-ti / 1.7).exp())
            .collect();
        let prob = Decay {
            w: vec![1.0; t.len()],
            idx: (0..t.len()).collect(),
            irf: None,
            n: 1,
            t_ref: 0.0,
            y,
            t,
        };
        let p = lm(
            &prob,
            &[50.0, 0.5, 0.0],
            &[0.0, 0.01, f64::NEG_INFINITY],
            &[f64::INFINITY; 3],
        );
        assert!(
            (p[0] - 100.0).abs() < 1e-8 && (p[1] - 1.7).abs() < 1e-10 && (p[2] - 2.0).abs() < 1e-8,
            "{p:?}"
        );
    }

    #[test]
    fn grenze_haelt() {
        // negative Amplitude wäre besser, Grenze a ≥ 0 hält sie bei 0
        let t: Vec<f64> = (0..50).map(|i| i as f64).collect();
        let y = vec![1.0; 50];
        let prob = Decay {
            w: vec![1.0; 50],
            idx: (0..50).collect(),
            irf: None,
            n: 1,
            t_ref: 0.0,
            y,
            t,
        };
        let p = lm(
            &prob,
            &[1.0, 5.0, 0.0],
            &[0.0, 0.1, f64::NEG_INFINITY],
            &[f64::INFINITY; 3],
        );
        assert!(p[0] >= 0.0 && (p[2] - 1.0).abs() < 1e-6, "{p:?}");
    }

    #[test]
    fn cholesky() {
        let x = cholesky_solve(&[vec![4.0, 2.0], vec![2.0, 3.0]], &[2.0, 1.0]).unwrap_or_default();
        assert!((x[0] - 0.5).abs() < 1e-15 && x[1].abs() < 1e-15);
        assert!(cholesky_solve(&[vec![0.0]], &[1.0]).is_none());
    }
}
