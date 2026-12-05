//! Rust-Port von `aprogram/nmr/phase/acme.py`: ACME-Autophasierung mit dem Nelder-Mead-Simplex von
//! scipy `fmin`. Summen und Maxima rechnen wie numpy (paarweise Summe, NaN setzt sich durch), damit
//! die Ergebnisse mit dem Python-Original übereinstimmen.

#![forbid(unsafe_code)]

use rayon::prelude::*;

const MAXFUN: usize = 400;

/// numpy `sum` für float64: paarweise Summation in Blöcken zu 8 (wie `pairwise_sum` in numpy).
fn np_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = -0.0;
        for &x in a {
            res += x;
        }
        res
    } else if n <= 128 {
        let mut r = [0.0; 8];
        r.copy_from_slice(&a[..8]);
        let mut i = 8;
        while i < n - n % 8 {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for &x in &a[i..] {
            res += x;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        np_sum(&a[..n2]) + np_sum(&a[n2..])
    }
}

/// numpy `max`: NaN setzt sich durch.
fn np_max(a: &[f64]) -> f64 {
    let mut m = a[0];
    for &x in &a[1..] {
        if x.is_nan() || m.is_nan() {
            return f64::NAN;
        }
        if x > m {
            m = x;
        }
    }
    m
}

fn score(re: &[f64], im: &[f64], p0: f64, p1: f64) -> f64 {
    let n = re.len();
    let (p0r, p1r) = (
        p0 * std::f64::consts::PI / 180.0,
        p1 * std::f64::consts::PI / 180.0,
    );
    // cos, sin und ln je Punkt kosten fast alles: auf allen Kernen; die Summen bleiben in numpys Reihenfolge
    let data: Vec<f64> = (0..n)
        .into_par_iter()
        .with_min_len(4096)
        .map(|k| {
            let a = p0r + p1r * k as f64 / n as f64;
            re[k] * a.cos() - im[k] * a.sin()
        })
        .collect();
    let ds1: Vec<f64> = data
        .windows(2)
        .map(|w| ((w[1] - w[0]) / 2.0).abs())
        .collect();
    let total = np_sum(&ds1);
    let h: Vec<f64> = ds1
        .par_iter()
        .with_min_len(4096)
        .map(|&d| {
            let p = d / total;
            let p = if p == 0.0 { 1.0 } else { p };
            -p * p.ln()
        })
        .collect();
    let h1s = np_sum(&h);
    let neg: Vec<f64> = data.iter().map(|&x| x - x.abs()).collect();
    let pfun = if np_sum(&neg) < 0.0 {
        np_sum(
            &neg.iter()
                .map(|&x| (x / 2.0) * (x / 2.0))
                .collect::<Vec<_>>(),
        )
    } else {
        0.0
    };
    (h1s + 1000.0 * pfun) / n as f64 / np_max(&data)
}

/// Stabile Sortierung nach Funktionswert wie numpy `argsort(kind="stable")`: NaN ans Ende.
fn sort(sim: &mut [[f64; 2]; 3], fsim: &mut [f64; 3]) {
    let mut idx = [0usize, 1, 2];
    idx.sort_by(|&a, &b| match (fsim[a].is_nan(), fsim[b].is_nan()) {
        // -0.0 und 0.0 gelten wie in numpy als gleich, die stabile Sortierung lässt sie stehen
        (false, false) => fsim[a]
            .partial_cmp(&fsim[b])
            .unwrap_or(std::cmp::Ordering::Equal),
        (x, y) => x.cmp(&y),
    });
    let (s, f) = (*sim, *fsim);
    for (k, &i) in idx.iter().enumerate() {
        sim[k] = s[i];
        fsim[k] = f[i];
    }
}

/// Port von `acme` (`aprogram/nmr/phase/acme.py`): Phasen (p0, p1) in Grad als Tupel.
pub fn acme(re: Vec<f64>, im: Vec<f64>) -> Result<(f64, f64), String> {
    if re.len() != im.len() {
        return Err("ValueError: Real- und Imaginärteil müssen gleich lange Listen sein".into());
    }
    if re.len() < 2 {
        return Err("ValueError: zu wenige Punkte zum Phasen".into());
    }
    let calls = std::cell::Cell::new(0usize);
    // None = Aufrufgrenze erreicht: der laufende Schritt bricht ab wie in scipy
    let f = |x: [f64; 2]| -> Option<f64> {
        if calls.get() >= MAXFUN {
            return None;
        }
        calls.set(calls.get() + 1);
        Some(score(&re, &im, x[0], x[1]))
    };
    let mut sim = [[0.0, 0.0], [0.00025, 0.0], [0.0, 0.00025]];
    let mut fsim = [0.0; 3];
    for k in 0..3 {
        // INFALLIBLE: drei Aufrufe liegen weit unter der Grenze von 400
        fsim[k] = f(sim[k]).unwrap_or(f64::INFINITY);
    }
    sort(&mut sim, &mut fsim);
    let mut iterations = 1;
    let lin = |a: f64, x: [f64; 2], b: f64, y: [f64; 2]| [a * x[0] - b * y[0], a * x[1] - b * y[1]];
    while calls.get() < MAXFUN && iterations < 400 {
        let dx = np_max(&[
            (sim[1][0] - sim[0][0]).abs(),
            (sim[1][1] - sim[0][1]).abs(),
            (sim[2][0] - sim[0][0]).abs(),
            (sim[2][1] - sim[0][1]).abs(),
        ]);
        let df = np_max(&[(fsim[0] - fsim[1]).abs(), (fsim[0] - fsim[2]).abs()]);
        if dx <= 1e-4 && df <= 1e-4 {
            break;
        }
        // Option statt Ausnahme: `?` bricht den Schritt an der Aufrufgrenze ab, sortiert wird trotzdem
        let _ = (|| -> Option<()> {
            let xbar = [(sim[0][0] + sim[1][0]) / 2.0, (sim[0][1] + sim[1][1]) / 2.0];
            let xr = lin(2.0, xbar, 1.0, sim[2]);
            let fxr = f(xr)?;
            let mut shrink = false;
            if fxr < fsim[0] {
                let xe = lin(3.0, xbar, 2.0, sim[2]);
                let fxe = f(xe)?;
                (sim[2], fsim[2]) = if fxe < fxr { (xe, fxe) } else { (xr, fxr) };
            } else if fxr < fsim[1] {
                (sim[2], fsim[2]) = (xr, fxr);
            } else if fxr < fsim[2] {
                let xc = lin(1.5, xbar, 0.5, sim[2]);
                let fxc = f(xc)?;
                if fxc <= fxr {
                    (sim[2], fsim[2]) = (xc, fxc);
                } else {
                    shrink = true;
                }
            } else {
                let xcc = [
                    0.5 * xbar[0] + 0.5 * sim[2][0],
                    0.5 * xbar[1] + 0.5 * sim[2][1],
                ];
                let fxcc = f(xcc)?;
                if fxcc < fsim[2] {
                    (sim[2], fsim[2]) = (xcc, fxcc);
                } else {
                    shrink = true;
                }
            }
            if shrink {
                for j in 1..3 {
                    sim[j] = [
                        sim[0][0] + 0.5 * (sim[j][0] - sim[0][0]),
                        sim[0][1] + 0.5 * (sim[j][1] - sim[0][1]),
                    ];
                    fsim[j] = f(sim[j])?;
                }
            }
            iterations += 1;
            Some(())
        })();
        sort(&mut sim, &mut fsim);
    }
    Ok((sim[0][0], sim[0][1]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sum_matches_pairwise_blocks() {
        let a: Vec<f64> = (0..1000).map(|i| (i as f64) * 0.1).collect();
        assert!((np_sum(&a) - 49950.0).abs() < 1e-9);
        assert_eq!(np_sum(&[1.0, 2.0]), 3.0);
    }

    #[test]
    fn max_propagates_nan() {
        assert!(np_max(&[1.0, f64::NAN, 3.0]).is_nan());
        assert_eq!(np_max(&[1.0, 3.0, 2.0]), 3.0);
    }

    #[test]
    fn phases_a_rotated_lorentzian() {
        // Lorentzlinie, um 30° (p0) gedreht: ACME dreht etwa um -30° zurück
        let n = 512;
        let (mut re, mut im) = (vec![0.0; n], vec![0.0; n]);
        for k in 0..n {
            let x = (k as f64 - 200.0) / 3.0;
            let (r, i) = (1.0 / (1.0 + x * x), -x / (1.0 + x * x));
            let a = 30f64.to_radians();
            re[k] = r * a.cos() - i * a.sin();
            im[k] = r * a.sin() + i * a.cos();
        }
        let (p0, _) = acme(re, im).unwrap();
        // ACME gleicht die Dispersion einer Einzellinie nicht ganz aus (Python liefert ebenso etwa -33°)
        assert!((p0 + 30.0).abs() < 5.0, "p0 = {p0}");
    }

    #[test]
    fn rejects_bad_input() {
        assert!(
            acme(vec![1.0], vec![1.0])
                .unwrap_err()
                .starts_with("ValueError")
        );
        assert!(
            acme(vec![1.0, 2.0], vec![1.0])
                .unwrap_err()
                .starts_with("ValueError")
        );
    }
}
