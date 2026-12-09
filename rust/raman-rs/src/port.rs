//! Rust-Port von `aprogram/raman/core.py`: Zuordnung, Banden, D/G-Verhältnis, IR-Vergleich und Experimentalzeile.
//! Gemeinsame numpy/scipy- und Python-Bausteine liegen in `rust/common` (ADR-009).

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, as_array, attr_f, div, find_peaks, fmt, iterate, masked, median, np_sum, num, object,
    operand, py_sort, py_strip, truthy, type_name, width_half,
};
use serde_json::{Map, Value, json};

/// Typische Raman-Banden (von, bis, Gruppe), wie `GROUPS` im Original.
const GROUPS: [(f64, f64, &str); 16] = [
    (100.0, 400.0, "Gitterschwingungen / M–Hal, M–M"),
    (400.0, 700.0, "M–O, M–N, M–S"),
    (430.0, 550.0, "S–S"),
    (570.0, 705.0, "C–S"),
    (990.0, 1010.0, "Aromat, Ringatmung (monosubst.)"),
    (1000.0, 1100.0, "Carbonat / Sulfat (sym. Streck)"),
    (1300.0, 1400.0, "Kohlenstoff D-Bande"),
    (1400.0, 1450.0, "N=N"),
    (1550.0, 1620.0, "Kohlenstoff G-Bande / Aromat C=C"),
    (1620.0, 1680.0, "C=C (Alken)"),
    (1650.0, 1750.0, "C=O"),
    (2100.0, 2260.0, "C≡C / C≡N"),
    (2550.0, 2600.0, "S–H"),
    (2600.0, 2750.0, "Kohlenstoff 2D-Bande"),
    (2800.0, 3100.0, "C–H"),
    (3200.0, 3600.0, "O–H / N–H"),
];

/// Port of `assign` (`aprogram/raman/core.py:38`).
pub fn assign(nu: f64) -> Result<String, String> {
    let g: Vec<&str> = GROUPS
        .iter()
        .filter(|(lo, hi, _)| *lo <= nu && nu <= *hi)
        .map(|g| g.2)
        .collect();
    Ok(g.join(", "))
}

/// `a.max()` mit NaN, das sich durchsetzt.
fn np_max(a: &[f64]) -> f64 {
    if a.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    a.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

/// `np.argmax`: erstes Maximum, ein NaN gewinnt sofort.
fn argmax(v: &[f64]) -> usize {
    let mut best = 0;
    for (i, &x) in v.iter().enumerate() {
        if x.is_nan() {
            return i;
        }
        if x > v[best] {
            best = i;
        }
    }
    best
}

/// Port of `bands` (`aprogram/raman/core.py:57`).
pub fn bands(
    x: Value,
    y: Value,
    lo: Option<Value>,
    rel: Option<Value>,
) -> Result<Vec<Value>, String> {
    let (lo, rel) = (lo.unwrap_or(json!(100.0)), rel.unwrap_or(json!(0.05)));
    // `m.sum() < 5` kommt vor `y[m]`: zu wenige Punkte geben [] ohne Formprüfung von y
    let (xa, _) = (as_array(&x)?, as_array(&y)?);
    let n = match xa {
        Arr::List(v) if v.is_empty() => 0,
        Arr::Scalar => {
            operand(&lo, ">=")?;
            0
        }
        Arr::List(v) => {
            let lo = operand(&lo, ">=")?;
            v.iter().filter(|&&v| v >= lo).count()
        }
    };
    if n < 5 {
        return Ok(vec![]);
    }
    let Some((xs, ys)) = masked(&x, &y, &lo)? else {
        return Ok(vec![]);
    };
    let top = np_max(&ys);
    let top = if top == 0.0 { 1.0 } else { top };
    let idx = find_peaks(&ys, None, operand(&rel, "*")? * top);
    let diffs: Vec<f64> = xs.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    let step = median(&diffs);
    Ok(idx
        .into_iter()
        .map(|i| {
            let (l, r) = width_half(&ys, i);
            object(
                "Band",
                &[
                    ("nu", num(xs[i])),
                    ("rel", num(ys[i] / top)),
                    ("fwhm", num((r - l) * step)),
                ],
            )
        })
        .collect())
}

/// `y[m]` für eine Maske aus x: numpys Fehler bei 0-dimensionalem oder unpassendem y.
fn pick(y: &Arr, n: usize) -> Result<&[f64], String> {
    match y {
        Arr::Scalar => Err(
            "IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed"
                .into(),
        ),
        Arr::List(v) if v.len() != n => Err(format!(
            "IndexError: boolean index did not match indexed array along axis 0; size of axis is {} but size of corresponding boolean axis is {n}",
            v.len()
        )),
        Arr::List(v) => Ok(v),
    }
}

/// `np.std`: Mittelwert und Quadratsumme paarweise wie numpy.
fn np_std(a: &[f64]) -> f64 {
    let n = a.len() as f64;
    let mean = np_sum(a) / n;
    let sq: Vec<f64> = a.iter().map(|v| (v - mean) * (v - mean)).collect();
    (np_sum(&sq) / n).sqrt()
}

/// Port of `carbon` (`aprogram/raman/core.py:71`).
pub fn carbon(x: Value, y: Value) -> Result<Option<Value>, String> {
    let (xa, ya) = (as_array(&x)?, as_array(&y)?);
    // shortcut: 0-dimensionales x zählt wie ein Wert ohne Treffer (nur im D-, G- oder 2D-Fenster anders),
    // nachrüsten, falls ein Aufrufer je einen Einzelwert übergibt
    let Arr::List(xs) = xa else { return Ok(None) };
    let top = |a: f64, b: f64| -> Result<Option<(f64, f64)>, String> {
        let idx: Vec<usize> = (0..xs.len())
            .filter(|&i| xs[i] >= a && xs[i] <= b)
            .collect();
        if idx.is_empty() {
            return Ok(None);
        }
        let y = pick(&ya, xs.len())?;
        let sub: Vec<f64> = idx.iter().map(|&i| y[i]).collect();
        let k = argmax(&sub);
        if k == 0 || k == sub.len() - 1 || sub[k] < 0.05 * np_max(y) {
            return Ok(None);
        }
        Ok(Some((xs[idx[k]], sub[k])))
    };
    let (d, g, d2) = (
        top(1300.0, 1400.0)?,
        top(1550.0, 1620.0)?,
        top(2600.0, 2750.0)?,
    );
    let quiet: Vec<usize> = (0..xs.len())
        .filter(|&i| xs[i] > 1800.0 && xs[i] < 2200.0)
        .collect();
    let noise = if quiet.len() > 5 {
        let y = pick(&ya, xs.len())?;
        np_std(&quiet.iter().map(|&i| y[i]).collect::<Vec<_>>())
    } else {
        0.0
    };
    let (Some(d), Some(g)) = (d, g) else {
        return Ok(None);
    };
    if g.1 <= 5.0 * noise || d.1 <= 5.0 * noise {
        return Ok(None);
    }
    let mut out = Map::new();
    out.insert("D".into(), num(d.0));
    out.insert("G".into(), num(g.0));
    out.insert("ID/IG".into(), num(div(d.1, g.1)?));
    if let Some(d2) = d2.filter(|d2| d2.1 > 5.0 * noise) {
        out.insert("2D".into(), num(d2.0));
        out.insert("I2D/IG".into(), num(div(d2.1, g.1)?));
    }
    Ok(Some(Value::Object(out)))
}

/// Port of `ir_compare` (`aprogram/raman/core.py:91`).
pub fn ir_compare(bs: Value, ir: Value, tol: Option<Value>) -> Result<Value, String> {
    let tol = tol.unwrap_or(json!(10.0));
    let (bs, ir) = (iterate(&bs)?, iterate(&ir)?);
    let mut matched = vec![];
    for b in &bs {
        let mut best: Option<(f64, &Value)> = None;
        for i in &ir {
            let d = (operand(i, "-")? - attr_f(b, "nu")?).abs();
            if d <= operand(&tol, "<=")? && best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, i));
            }
        }
        matched.push(best.map_or(Value::Null, |(_, i)| i.clone()));
    }
    if bs.is_empty() || ir.is_empty() {
        return Ok(json!({"$tuple": [matched, ""]}));
    }
    let n = matched.iter().filter(|m| !m.is_null()).count();
    let mut s = format!(
        "{n} von {} Raman-Banden auch im IR (±{} cm⁻¹)",
        bs.len(),
        fmt(operand(&tol, ":.0f")?, 0)
    );
    if bs.len() >= 4 && ir.len() >= 4 && n <= bs.len() / 10 {
        s += " – kaum Koinzidenzen, vereinbar mit einem Inversionszentrum (Alternativverbot)";
    }
    Ok(json!({"$tuple": [matched, s]}))
}

/// `Band.label` aus der relativen Höhe.
fn label(rel: f64) -> &'static str {
    if rel >= 0.75 {
        "vs"
    } else if rel >= 0.5 {
        "s"
    } else if rel >= 0.25 {
        "m"
    } else {
        "w"
    }
}

/// Port of `exp_line` (`aprogram/raman/core.py:107`).
pub fn exp_line(
    bs: Value,
    laser_nm: Option<Value>,
    conditions: Option<Value>,
) -> Result<String, String> {
    let laser = laser_nm.unwrap_or(json!(0.0));
    let cond = conditions.unwrap_or(json!(""));
    if !truthy(&bs) {
        return Ok(String::new());
    }
    let laser = if truthy(&laser) {
        match &laser {
            Value::String(_) => {
                return Err("ValueError: Unknown format code 'f' for object of type 'str'".into());
            }
            _ => format!("λexc = {} nm", fmt(operand(&laser, ":.0f")?, 0)),
        }
    } else {
        String::new()
    };
    let Value::String(c) = &cond else {
        return Err(format!(
            "AttributeError: '{}' object has no attribute 'strip'",
            type_name(&cond)
        ));
    };
    let head: Vec<&str> = [laser.as_str(), py_strip(c)]
        .into_iter()
        .filter(|s| !s.is_empty())
        .collect();
    let bs = iterate(&bs)?;
    let keys = bs
        .iter()
        .map(|b| attr_f(b, "nu").map(|v| -v))
        .collect::<Result<Vec<_>, _>>()?;
    let body = py_sort(&keys)
        .into_iter()
        .map(|i| {
            let b = &bs[i];
            Ok(format!(
                "{} ({})",
                fmt(attr_f(b, "nu")?, 0),
                label(attr_f(b, "rel")?)
            ))
        })
        .collect::<Result<Vec<_>, String>>()?
        .join(", ");
    let head = if head.is_empty() {
        String::new()
    } else {
        format!(" ({})", head.join(", "))
    };
    Ok(format!("Raman{head}: ν̃ = {body} cm−1."))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn band(nu: f64, rel: f64) -> Value {
        object(
            "Band",
            &[
                ("nu", json!(nu)),
                ("rel", json!(rel)),
                ("fwhm", Value::Null),
            ],
        )
    }

    #[test]
    fn zuordnung_und_zeile() {
        assert!(assign(1350.0).unwrap_or_default().contains("D-Bande"));
        let bs = json!([band(1350.0, 0.8), band(1582.0, 1.0), band(2690.0, 0.4)]);
        let s = exp_line(bs, Some(json!(532)), Some(json!("solid"))).unwrap_or_default();
        assert_eq!(
            s,
            "Raman (λexc = 532 nm, solid): ν̃ = 2690 (m), 1582 (vs), 1350 (vs) cm−1."
        );
    }

    #[test]
    fn ir_vergleich() {
        let bs = json!([
            band(3060.0, 1.0),
            band(1600.0, 1.0),
            band(1000.0, 1.0),
            band(600.0, 1.0)
        ]);
        let r = ir_compare(bs, json!([3055, 1605, 1035, 675]), None).unwrap_or_default();
        assert_eq!(r["$tuple"][0], json!([3055, 1605, null, null]));
        assert!(r["$tuple"][1].as_str().unwrap_or("").starts_with("2 von 4"));
    }
}
