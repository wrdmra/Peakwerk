//! Rust-Port von `aprogram/cd/core.py`: Cotton-Effekte, Nulldurchgänge und Experimentalzeile.
//! Gemeinsame numpy/scipy- und Python-Bausteine liegen in `rust/common` (ADR-009).

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, as_array, as_float, attr_f, find_peaks, fmt, iterate, num, object, operand, py_sort,
    py_strip, truthy, type_name,
};
use serde_json::{Value, json};

/// `x, y = np.asarray(...)`, `m = x >= lo`, `x[m], y[m]` mit numpys Fehlern; None bei 0-dimensionalem x.
/// Ausgewählte Punkte (x, y).
type Points = (Vec<f64>, Vec<f64>);

fn masked(x: &Value, y: &Value, lo: &Value) -> Result<Option<Points>, String> {
    let (x, y) = (as_array(x)?, as_array(y)?);
    let x = match x {
        Arr::Scalar => {
            operand(lo, ">=")?;
            return Ok(None);
        }
        Arr::List(x) => x,
    };
    let lo = if x.is_empty() {
        0.0
    } else {
        operand(lo, ">=")?
    };
    let Arr::List(y) = y else {
        return Err(
            "IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed"
                .into(),
        );
    };
    if x.len() != y.len() {
        return Err(format!(
            "IndexError: boolean index did not match indexed array along axis 0; size of axis is {} but size of corresponding boolean axis is {}",
            y.len(),
            x.len()
        ));
    }
    Ok(Some(
        (0..x.len())
            .filter(|&i| x[i] >= lo)
            .map(|i| (x[i], y[i]))
            .unzip(),
    ))
}

/// `np.abs(ys).max()`: NaN setzt sich durch.
fn abs_max(ys: &[f64]) -> f64 {
    if ys.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    ys.iter().fold(f64::NEG_INFINITY, |m, v| m.max(v.abs()))
}

/// Port of `cotton` (`aprogram/cd/core.py:41`).
pub fn cotton(
    x: Value,
    y: Value,
    lo: Option<Value>,
    rel: Option<Value>,
) -> Result<Vec<Value>, String> {
    let (lo, rel) = (lo.unwrap_or(json!(190.0)), rel.unwrap_or(json!(0.05)));
    let Some((xs, ys)) = masked(&x, &y, &lo)? else {
        return Ok(vec![]);
    };
    if xs.len() < 5 {
        return Ok(vec![]);
    }
    let top = abs_max(&ys);
    let top = if top == 0.0 { 1.0 } else { top };
    let limit = operand(&rel, "*")? * top;
    let mut out: Vec<(f64, f64)> = vec![];
    for sign in [1.0, -1.0] {
        let s: Vec<f64> = ys.iter().map(|v| sign * v).collect();
        out.extend(
            find_peaks(&s, Some(limit), limit)
                .into_iter()
                .map(|i| (xs[i], ys[i])),
        );
    }
    let order = py_sort(&out.iter().map(|b| b.0).collect::<Vec<_>>());
    Ok(order
        .into_iter()
        .map(|i| {
            object(
                "Band",
                &[
                    ("nm", num(out[i].0)),
                    ("value", num(out[i].1)),
                    ("g", Value::Null),
                ],
            )
        })
        .collect())
}

/// `np.sign`.
fn sign(v: f64) -> f64 {
    if v > 0.0 {
        1.0
    } else if v < 0.0 {
        -1.0
    } else {
        v
    }
}

/// Port of `zero_crossings` (`aprogram/cd/core.py:56`).
pub fn zero_crossings(
    x: Value,
    y: Value,
    lo: Option<Value>,
    rel: Option<Value>,
) -> Result<Vec<f64>, String> {
    let (lo, rel) = (lo.unwrap_or(json!(190.0)), rel.unwrap_or(json!(0.05)));
    let Some((xs, ys)) = masked(&x, &y, &lo)? else {
        // 0-dimensionales x: y[True] ist eine Zeile; bei leerem y scheitert danach `max`
        let empty_row = matches!(as_array(&y)?, Arr::List(v) if v.is_empty());
        if empty_row && as_float(&x)? >= operand(&lo, ">=")? {
            return Err(
                "ValueError: zero-size array to reduction operation maximum which has no identity"
                    .into(),
            );
        }
        return Ok(vec![]);
    };
    if ys.is_empty() {
        return Ok(vec![]);
    }
    let limit = operand(&rel, "*")? * abs_max(&ys);
    let sig: Vec<usize> = (0..ys.len()).filter(|&i| ys[i].abs() > limit).collect();
    let mut out = vec![];
    for w in sig.windows(2) {
        let (p, q) = (w[0], w[1]);
        if sign(ys[p]) == sign(ys[q]) {
            continue;
        }
        let k = p
            + (p..=q)
                .position(|i| sign(ys[i]) != sign(ys[p]))
                .unwrap_or(0);
        let (a, b) = (k - 1, k);
        out.push(xs[a] + (xs[b] - xs[a]) * ys[a] / (ys[a] - ys[b]));
    }
    Ok(out)
}

/// `f"{x:+.1f}"`.
fn fmt_signed(x: f64) -> String {
    if x.is_nan() || x.is_infinite() {
        let s = fmt(x, 1);
        return if s.starts_with('-') {
            s
        } else {
            format!("+{s}")
        };
    }
    format!("{x:+.1}")
}

/// Port of `exp_line` (`aprogram/cd/core.py:84`).
pub fn exp_line(
    bands: Value,
    solvent: Option<Value>,
    c_mol_l: Option<Value>,
    converted: Option<Value>,
) -> Result<String, String> {
    let solvent = solvent.unwrap_or(json!(""));
    let c_mol_l = c_mol_l.unwrap_or(json!(0.0));
    let converted = converted.unwrap_or(json!(true));
    if !truthy(&bands) {
        return Ok(String::new());
    }
    let c = if truthy(&c_mol_l) {
        let v = operand(&c_mol_l, "log10")?;
        let lg = v.log10().floor();
        if lg.is_nan() {
            return Err("ValueError: cannot convert float NaN to integer".into());
        }
        if lg.is_infinite() {
            return Err("OverflowError: cannot convert float infinity to integer".into());
        }
        let e = lg as i64;
        let p10 = if e >= 0 {
            format!("1e{e}").parse::<f64>().unwrap_or(f64::INFINITY)
        } else {
            10f64.powf(e as f64)
        };
        if p10 == 0.0 {
            return Err("ZeroDivisionError: division by zero".into());
        }
        format!("c = {} × 10^{e} M", fmt(v / p10, 1)).replace('-', "−")
    } else {
        String::new()
    };
    let solvent = match &solvent {
        Value::String(s) => py_strip(s).to_string(),
        _ => {
            return Err(format!(
                "AttributeError: '{}' object has no attribute 'strip'",
                type_name(&solvent)
            ));
        }
    };
    let head: Vec<String> = [solvent, c].into_iter().filter(|s| !s.is_empty()).collect();
    let head = head.join(", ");
    let q = if truthy(&converted) { "Δε" } else { "θ" };
    let vals = iterate(&bands)?
        .iter()
        .map(|b| {
            Ok(format!(
                "{} ({})",
                fmt(attr_f(b, "nm")?, 0),
                fmt_signed(attr_f(b, "value")?)
            )
            .replace('-', "−"))
        })
        .collect::<Result<Vec<_>, String>>()?
        .join(", ");
    let head = if head.is_empty() {
        String::new()
    } else {
        format!(" ({head})")
    };
    Ok(format!("CD{head}: λ ({q}) = {vals} nm."))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn band(nm: f64, v: f64) -> Value {
        object(
            "Band",
            &[("nm", json!(nm)), ("value", json!(v)), ("g", Value::Null)],
        )
    }

    #[test]
    fn experimentalzeile() {
        let b = json!([band(254.3, 12.34), band(290.6, -4.55)]);
        assert_eq!(
            exp_line(b, Some(json!("MeCN")), Some(json!(1e-4)), None),
            Ok("CD (MeCN, c = 1.0 × 10^−4 M): λ (Δε) = 254 (+12.3), 291 (−4.5) nm.".into())
        );
        assert_eq!(exp_line(json!([]), None, None, None), Ok(String::new()));
    }

    #[test]
    fn couplet() {
        let x: Vec<f64> = (0..100).map(|i| 200.0 + f64::from(i)).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|v| {
                (-0.5 * ((v - 240.0) / 8.0_f64).powi(2)).exp()
                    - (-0.5 * ((v - 270.0) / 8.0_f64).powi(2)).exp()
            })
            .collect();
        let b = cotton(json!(x), json!(y), None, None).unwrap_or_default();
        assert_eq!(b.len(), 2);
        let z = zero_crossings(json!(x), json!(y), None, None).unwrap_or_default();
        assert_eq!(z.len(), 1);
        assert!((z[0] - 255.0).abs() < 0.5);
    }
}
