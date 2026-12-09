//! Rust-Port von `aprogram/epr/core.py`: g-Wert, Band, Linien aus dem Ableitungsspektrum, Hyperfeinaufspaltung,
//! Doppelintegral und Experimentalzeile. Gemeinsame numpy/scipy-Bausteine liegen in `rust/common` (ADR-009).

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, as_array, attr_f, div, find_peaks, fmt, iterate, median, np_sum, num, object, operand,
    py_str, py_strip, truthy, type_name,
};
use serde_json::{Value, json};

const H_MUB: f64 = 71.4477;
const G_E: f64 = 2.00232;
const BANDS: [(&str, f64); 4] = [("X", 9.5), ("Q", 34.0), ("S", 3.0), ("W", 94.0)];

/// Port of `g_value` (`aprogram/epr/core.py:26`).
pub fn g_value(b_mt: f64, nu_ghz: f64) -> Result<f64, String> {
    div(H_MUB * nu_ghz, b_mt)
}

/// Port of `band` (`aprogram/epr/core.py:30`).
pub fn band(nu_ghz: f64) -> Result<String, String> {
    // min() behält das erste Band, solange kein späteres echt kleiner ist (auch bei NaN)
    let mut best = BANDS[0];
    for b in &BANDS[1..] {
        if (b.1 - nu_ghz).abs() < (best.1 - nu_ghz).abs() {
            best = *b;
        }
    }
    Ok(best.0.into())
}

const ZERO_DIM: &str =
    "IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed";

/// `arr[i]` mit numpys Fehlern.
fn at(a: &Arr, i: usize) -> Result<f64, String> {
    match a {
        Arr::Scalar => Err(ZERO_DIM.into()),
        Arr::List(v) => v.get(i).copied().ok_or_else(|| {
            format!(
                "IndexError: index {i} is out of bounds for axis 0 with size {}",
                v.len()
            )
        }),
    }
}

/// Die Werte von `np.asarray` als 1-dimensionales Feld (0-dimensional: ein Wert).
fn values(v: &Value, a: &Arr) -> Result<Vec<f64>, String> {
    Ok(match a {
        Arr::List(v) => v.clone(),
        Arr::Scalar => vec![aprogram_common::as_float(v)?],
    })
}

/// `np.convolve(y, np.ones(5) / 5, mode="same")`: Länge max(n, 5).
fn smooth(y: &[f64]) -> Result<Vec<f64>, String> {
    let n = y.len();
    if n == 0 {
        return Err("ValueError: a cannot be empty".into());
    }
    let s = n.min(5);
    let off = (s - 1) - s / 2;
    Ok((0..n.max(5))
        .map(|i| {
            let k = off + i; // Index in der vollen Faltung (Länge n + 4)
            let lo = k.saturating_sub(4);
            let hi = k.min(n - 1);
            (lo..=hi).fold(0.0, |acc, j| acc + y[j] * 0.2)
        })
        .collect())
}

fn np_max(a: &[f64]) -> f64 {
    if a.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    a.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

fn np_min(a: &[f64]) -> f64 {
    if a.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    a.iter().copied().fold(f64::INFINITY, f64::min)
}

/// Port of `lines` (`aprogram/epr/core.py:42`).
pub fn lines(b: Value, y: Value, nu_ghz: f64, rel: Option<Value>) -> Result<Vec<Value>, String> {
    let ba = as_array(&b)?;
    let ya = as_array(&y)?;
    let y0 = values(&y, &ya)?;
    let m = median(&y0);
    let y = smooth(&y0.iter().map(|v| v - m).collect::<Vec<_>>())?;
    let span = np_max(&y) - np_min(&y);
    let span = if span == 0.0 { 1.0 } else { span };
    let d: Vec<f64> = y.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    let noise = median(&d) / 0.6745 / 2f64.sqrt() * 5f64.sqrt();
    let rel = match rel.unwrap_or(json!(0.1)) {
        Value::Null => {
            return Err(
                "TypeError: unsupported operand type(s) for *: 'NoneType' and 'float'".into(),
            );
        }
        r => operand(&r, "*")?,
    };
    let (p1, p2) = (rel * span, 6.0 * noise);
    let prom = if p2 > p1 { p2 } else { p1 };
    let mx = find_peaks(&y, None, prom);
    let neg: Vec<f64> = y.iter().map(|v| -v).collect();
    let mn = find_peaks(&neg, None, prom);
    let mut out = vec![];
    let mut used: Vec<usize> = vec![];
    for &i in &mx {
        let Some(&j) = mn.iter().find(|&&j| j > i && !used.contains(&j)) else {
            continue;
        };
        if mx.iter().any(|&k| i < k && k < j) {
            continue;
        }
        used.push(j);
        let z = (i..j).find(|&t| y[t] > 0.0 && y[t + 1] <= 0.0);
        let c = match z {
            Some(k) => {
                let (bk, bk1) = (at(&ba, k)?, at(&ba, k + 1)?);
                bk + (bk1 - bk) * y[k] / (y[k] - y[k + 1])
            }
            None => (at(&ba, i)? + at(&ba, j)?) / 2.0,
        };
        let g = g_value(c, nu_ghz)?;
        let dbpp = at(&ba, j)? - at(&ba, i)?;
        out.push(object(
            "Line",
            &[
                ("b", num(c)),
                ("g", num(g)),
                ("dbpp", num(dbpp)),
                ("amp", num(y[i] - y[j])),
            ],
        ));
    }
    Ok(out)
}

/// `len(v)` mit Pythons Fehler.
fn py_len(v: &Value) -> Result<usize, String> {
    match v {
        Value::Array(a) => Ok(a.len()),
        Value::String(s) => Ok(s.chars().count()),
        Value::Object(o)
            if !o.contains_key("$object") && aprogram_common::float_of(v).is_none() =>
        {
            match o.get("$tuple").or(o.get("$set")) {
                Some(Value::Array(a)) => Ok(a.len()),
                _ => Ok(o.len()),
            }
        }
        _ => Err(format!(
            "TypeError: object of type '{}' has no len()",
            type_name(v)
        )),
    }
}

/// Port of `hyperfine` (`aprogram/epr/core.py:83`).
pub fn hyperfine(ls: Value, nu_ghz: f64) -> Result<Option<Value>, String> {
    if py_len(&ls)? < 2 {
        return Ok(None);
    }
    let bs = iterate(&ls)?
        .iter()
        .map(|x| attr_f(x, "b"))
        .collect::<Result<Vec<_>, _>>()?;
    let c: Vec<f64> = aprogram_common::py_sort(&bs)
        .into_iter()
        .map(|i| bs[i])
        .collect();
    let n = c.len();
    let d: Vec<f64> = c.windows(2).map(|w| w[1] - w[0]).collect();
    let a = np_sum(&d) / d.len() as f64;
    let g_iso = g_value(np_sum(&c) / n as f64, nu_ghz)?;
    let even = d.iter().all(|x| (x - a).abs() <= 0.15 * a);
    Ok(Some(object(
        "Hyperfine",
        &[
            ("n", json!(n)),
            ("a_mt", num(a)),
            ("a_mhz", num(a * 28.0249 * g_iso / G_E)),
            ("spin", num((n - 1) as f64 / 2.0)),
            ("g_iso", num(g_iso)),
            ("even", json!(even)),
        ],
    )))
}

/// Länge nach numpys Broadcasting zweier 1-dimensionaler Felder.
fn broadcast(p: usize, q: usize) -> Result<usize, String> {
    match (p, q) {
        _ if p == q => Ok(p),
        (1, _) => Ok(q),
        (_, 1) => Ok(p),
        _ => Err(format!(
            "ValueError: operands could not be broadcast together with shapes ({p},) ({q},) "
        )),
    }
}

/// Element `i` eines Felds im Broadcasting (Länge 1 wiederholt sich).
fn bc(a: &[f64], i: usize) -> f64 {
    if a.len() == 1 { a[0] } else { a[i] }
}

/// `np.linspace(start, stop, num)` in numpys Rechenweg.
fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    let delta = stop - start;
    let mut y: Vec<f64> = if num > 1 {
        let div = (num - 1) as f64;
        let step = delta / div;
        (0..num)
            .map(|i| {
                if step == 0.0 {
                    i as f64 / div * delta
                } else {
                    i as f64 * step
                }
            })
            .map(|v| v + start)
            .collect()
    } else {
        (0..num).map(|i| i as f64 * delta + start).collect()
    };
    if num > 1 {
        y[num - 1] = stop;
    }
    y
}

fn mean(a: &[f64]) -> f64 {
    np_sum(a) / a.len() as f64
}

/// Port of `double_integral` (`aprogram/epr/core.py:95`).
pub fn double_integral(b: Value, y: Value) -> Result<f64, String> {
    let ba = as_array(&b)?;
    let Arr::List(y) = as_array(&y)? else {
        return Err(ZERO_DIM.into());
    };
    let n = y.len();
    let base = linspace(mean(&y[..n.min(10)]), mean(&y[n.saturating_sub(10)..]), n);
    let y: Vec<f64> = y.iter().zip(&base).map(|(v, l)| v - l).collect();
    let half: Vec<f64> = (1..n).map(|i| (y[i] + y[i - 1]) / 2.0).collect();
    let Arr::List(bv) = &ba else {
        return Err("ValueError: diff requires input that is at least one dimensional".into());
    };
    let db: Vec<f64> = bv.windows(2).map(|w| w[1] - w[0]).collect();
    let len = broadcast(half.len(), db.len())?;
    let mut a = vec![0.0];
    let mut s = 0.0;
    for i in 0..len {
        let v = bc(&half, i) * bc(&db, i);
        s = if i == 0 { v } else { s + v };
        a.push(s);
    }
    let base = linspace(a[0], a[a.len() - 1], a.len());
    let a: Vec<f64> = a.iter().zip(&base).map(|(v, l)| v - l).collect();
    let sums: Vec<f64> = (1..a.len()).map(|i| a[i] + a[i - 1]).collect();
    let len = broadcast(db.len(), sums.len())?;
    let t: Vec<f64> = (0..len).map(|i| bc(&db, i) * bc(&sums, i) / 2.0).collect();
    Ok(np_sum(&t))
}

/// `obj.<name>` als roher Wert.
fn attr(p: &Value, name: &str) -> Result<Value, String> {
    p.get("$object")
        .and(p.get("attrs"))
        .and_then(|a| a.get(name))
        .cloned()
        .ok_or_else(|| {
            format!(
                "AttributeError: '{}' object has no attribute '{name}'",
                type_name(p)
            )
        })
}

/// `f"{x:g}"`.
fn fmt_g(x: f64) -> String {
    if !x.is_finite() {
        return fmt(x, 0);
    }
    if x == 0.0 {
        return (if x.is_sign_negative() { "-0" } else { "0" }).into();
    }
    let e = format!("{x:.5e}");
    let (mant, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let strip = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').into()
        } else {
            s.into()
        }
    };
    if (-4..6).contains(&exp) {
        strip(&format!("{x:.p$}", p = (5 - exp) as usize))
    } else {
        format!(
            "{}e{}{:02}",
            strip(mant),
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        )
    }
}

/// Port of `exp_line` (`aprogram/epr/core.py:105`).
pub fn exp_line(
    ls: Value,
    nu_ghz: f64,
    conditions: Option<Value>,
    hf: Option<Value>,
) -> Result<String, String> {
    if !truthy(&ls) {
        return Ok(String::new());
    }
    let cond = match conditions.unwrap_or(json!("")) {
        Value::String(s) => py_strip(&s).to_string(),
        v => {
            return Err(format!(
                "AttributeError: '{}' object has no attribute 'strip'",
                type_name(&v)
            ));
        }
    };
    let head: Vec<String> = [
        format!("{}-band", band(nu_ghz)?),
        format!("{} GHz", fmt(nu_ghz, 2)),
        cond,
    ]
    .into_iter()
    .filter(|s| !s.is_empty())
    .collect();
    let hf = hf.unwrap_or(Value::Null);
    let even = truthy(&hf) && truthy(&attr(&hf, "even")?);
    let body = if even {
        format!(
            "giso = {}, A = {} mT ({} MHz, {} lines, I = {})",
            fmt(attr_f(&hf, "g_iso")?, 4),
            fmt(attr_f(&hf, "a_mt")?, 2),
            fmt(attr_f(&hf, "a_mhz")?, 1),
            py_str(&attr(&hf, "n")?),
            fmt_g(attr_f(&hf, "spin")?)
        )
    } else {
        let items = iterate(&ls)?;
        let mut body = items
            .iter()
            .map(|x| attr_f(x, "g").map(|g| format!("g = {}", fmt(g, 4))))
            .collect::<Result<Vec<_>, _>>()?
            .join(", ");
        if items.len() == 1 {
            body += &format!(" (ΔBpp = {} mT)", fmt(attr_f(&items[0], "dbpp")?, 2));
        }
        body
    };
    Ok(format!("EPR ({}): {body}", head.join(", ")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn g_und_band() {
        assert_eq!(band(9.43), Ok("X".into()));
        assert_eq!(band(f64::NAN), Ok("X".into()));
        assert!(g_value(0.0, 9.5).is_err());
        assert_eq!(fmt_g(1.0), "1");
        assert_eq!(fmt_g(0.5), "0.5");
        assert_eq!(fmt_g(1e7), "1e+07");
    }

    #[test]
    fn glaettung_kurz() {
        assert_eq!(smooth(&[5.0]), Ok(vec![1.0; 5]));
        assert_eq!(smooth(&[5.0, 10.0]), Ok(vec![1.0, 3.0, 3.0, 3.0, 3.0]));
        assert_eq!(linspace(0.0, 1.0, 3), vec![0.0, 0.5, 1.0]);
    }
}
