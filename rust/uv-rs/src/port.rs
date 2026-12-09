//! Rust-Port von `aprogram/uv/core.py`: Banden (λmax), Lambert-Beer, Konzentration, Experimentalzeile und optische
//! Bandlücke. `load`, `to_absorbance`, `kubelka_munk` und `tauc` bleiben Python (Dateien, Felder; ADR-011).

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, argmin, as_array, attr_f, div, fmt, iterate, local_maxima, masked, median, num, object,
    operand, prominence, py_sort, py_str, truthy, type_name,
};
use serde_json::{Value, json};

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

/// `int(v)` für eine Python-Fließkommazahl.
fn py_int(v: f64) -> Result<f64, String> {
    if v.is_nan() {
        Err("ValueError: cannot convert float NaN to integer".into())
    } else if v.is_infinite() {
        Err("OverflowError: cannot convert float infinity to integer".into())
    } else {
        Ok(v.trunc())
    }
}

/// scipy `_select_by_peak_distance`: höhere Maxima verdrängen Nachbarn näher als `distance`.
fn by_distance(peaks: &[usize], x: &[f64], distance: f64) -> Vec<usize> {
    let distance = distance.ceil();
    let mut keep = vec![true; peaks.len()];
    let mut order: Vec<usize> = (0..peaks.len()).collect();
    // shortcut: stabile Sortierung; numpys quicksort kann gleich hohe Maxima anders reihen
    order.sort_by(|&a, &b| x[peaks[a]].total_cmp(&x[peaks[b]]));
    for &j in order.iter().rev() {
        if !keep[j] {
            continue;
        }
        for k in (0..j).rev() {
            if ((peaks[j] - peaks[k]) as f64) >= distance {
                break;
            }
            keep[k] = false;
        }
        for k in j + 1..peaks.len() {
            if ((peaks[k] - peaks[j]) as f64) >= distance {
                break;
            }
            keep[k] = false;
        }
    }
    (0..peaks.len())
        .filter(|&i| keep[i])
        .map(|i| peaks[i])
        .collect()
}

/// Port of `bands` (`aprogram/uv/core.py:42`).
pub fn bands(
    x: Value,
    y: Value,
    lo: Option<Value>,
    rel: Option<Value>,
) -> Result<Vec<Value>, String> {
    let (lo, rel) = (lo.unwrap_or(json!(200.0)), rel.unwrap_or(json!(0.05)));
    let Some((xs, ys)) = masked(&x, &y, &lo)? else {
        return Ok(vec![]);
    };
    if ys.len() < 3 {
        return Ok(vec![]);
    }
    let diffs: Vec<f64> = xs.windows(2).map(|w| w[1] - w[0]).collect();
    let step = median(&diffs);
    let step = if step == 0.0 { 1.0 } else { step };
    let prom = operand(&rel, "*")? * np_max(&ys);
    let distance = py_int(5.0 / step)?.max(1.0);
    let idx: Vec<usize> = by_distance(&local_maxima(&ys), &ys, distance)
        .into_iter()
        .filter(|&p| prom <= prominence(&ys, p).0)
        .collect();
    let keys: Vec<f64> = idx.iter().map(|&i| xs[i]).collect();
    Ok(py_sort(&keys)
        .into_iter()
        .map(|k| {
            let i = idx[k];
            object(
                "Band",
                &[("nm", num(xs[i])), ("a", num(ys[i])), ("eps", Value::Null)],
            )
        })
        .collect())
}

/// Port of `epsilon` (`aprogram/uv/core.py:55`).
///
/// `d_cm` defaults to `1.0` in the source.
pub fn epsilon(a: f64, conc_mol_l: f64, d_cm: f64) -> Result<f64, String> {
    div(a, conc_mol_l * d_cm)
}

/// Port of `molar` (`aprogram/uv/core.py:60`).
pub fn molar(
    conc_mg_ml: Option<Value>,
    molar_mass: Option<Value>,
    conc_mol_l: Option<Value>,
) -> Result<Option<Value>, String> {
    let given = |v: &Option<Value>| v.as_ref().filter(|v| truthy(v)).cloned();
    if let Some(c) = given(&conc_mol_l) {
        return Ok(Some(c));
    }
    match (given(&conc_mg_ml), given(&molar_mass)) {
        (Some(c), Some(m)) => Ok(Some(num(div(operand(&c, "/")?, operand(&m, "/")?)?))),
        _ => Ok(None),
    }
}

/// `Band.lg_eps`: lg ε, sofern ε gesetzt und positiv ist.
fn lg_eps(b: &Value) -> Result<Option<f64>, String> {
    let Some(attrs) = b.get("$object").and(b.get("attrs")) else {
        return Err(format!(
            "AttributeError: '{}' object has no attribute 'lg_eps'",
            type_name(b)
        ));
    };
    let eps = attrs.get("eps").cloned().unwrap_or(Value::Null);
    if !truthy(&eps) || eps.get("$undefined").is_some() {
        return Ok(None);
    }
    let e = operand(&eps, ">")?;
    Ok((e > 0.0).then(|| e.log10()))
}

/// Port of `exp_line` (`aprogram/uv/core.py:69`).
pub fn exp_line(bands_: Value, solvent: Option<Value>) -> Result<String, String> {
    let solvent = solvent.unwrap_or(json!(""));
    if !truthy(&bands_) {
        return Ok(String::new());
    }
    let bs = iterate(&bands_)?;
    let solvent = if truthy(&solvent) {
        format!(" ({})", py_str(&solvent))
    } else {
        String::new()
    };
    let head = format!("UV/Vis{solvent}: λmax");
    let mut lg = vec![];
    for b in &bs {
        match lg_eps(b)? {
            Some(v) => lg.push(v),
            None => break,
        }
    }
    let nm = |b: &Value| attr_f(b, "nm").map(|v| fmt(v, 0));
    if lg.len() == bs.len() {
        let mut vals = bs
            .iter()
            .zip(&lg)
            .map(|(b, l)| Ok(format!("{} ({})", nm(b)?, fmt(*l, 2))))
            .collect::<Result<Vec<_>, String>>()?;
        if let Some(last) = vals.last_mut() {
            *last = last.replacen(" (", " nm (", 1);
        }
        return Ok(format!("{head} (lg ε) = {}.", vals.join(", ")));
    }
    let vals = bs.iter().map(nm).collect::<Result<Vec<_>, String>>()?;
    Ok(format!("{head} = {} nm.", vals.join(", ")))
}

/// `np.gradient(f, x)` mit Kantenordnung 1 (gleiche Längen vorausgesetzt).
fn gradient(f: &[f64], x: &[f64]) -> Vec<f64> {
    let n = f.len();
    let dx: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let uniform = dx.iter().all(|&d| d == dx[0]);
    let mut out = vec![0.0; n];
    for i in 1..n - 1 {
        out[i] = if uniform {
            (f[i + 1] - f[i - 1]) / (2.0 * dx[0])
        } else {
            let (d1, d2) = (dx[i - 1], dx[i]);
            let a = -d2 / (d1 * (d1 + d2));
            let b = (d2 - d1) / (d1 * d2);
            let c = d1 / (d2 * (d1 + d2));
            a * f[i - 1] + b * f[i] + c * f[i + 1]
        };
    }
    out[0] = (f[1] - f[0]) / dx[0];
    out[n - 1] = (f[n - 1] - f[n - 2]) / dx[n - 2];
    out
}

/// `np.percentile(y, q)` (Methode „linear“, numpy 2: Index (n − 1)·q, Interpolation wie `_lerp`).
fn percentile(y: &[f64], q: f64) -> f64 {
    let mut s = y.to_vec();
    s.sort_by(f64::total_cmp);
    if s.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    let v = (s.len() - 1) as f64 * (q / 100.0);
    let prev = v.floor() as usize;
    let next = (prev + 1).min(s.len() - 1);
    let g = v - prev as f64;
    let (a, b) = (s[prev], s[next]);
    let d = b - a;
    if g >= 0.5 {
        b - d * (1.0 - g)
    } else {
        a + d * g
    }
}

/// `v[i:]` eines Feldes; ein 0-dimensionales lässt sich nicht schneiden.
fn tail(v: &Arr, i: usize) -> Result<&[f64], String> {
    match v {
        Arr::Scalar => Err(
            "IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed"
                .into(),
        ),
        Arr::List(v) => Ok(&v[i.min(v.len())..]),
    }
}

/// Port of `band_gap` (`aprogram/uv/core.py:81`).
pub fn band_gap(x: Value, y: Value, peak_nm: Option<Value>) -> Result<Option<f64>, String> {
    let (xa, ya) = (as_array(&x)?, as_array(&y)?);
    let peak = peak_nm.unwrap_or(Value::Null);
    let i = if truthy(&peak) {
        let p = operand(&peak, "-")?;
        match &xa {
            Arr::Scalar => 0,
            Arr::List(v) if v.is_empty() => {
                return Err("ValueError: attempt to get argmin of an empty sequence".into());
            }
            Arr::List(v) => argmin(&v.iter().map(|x| (x - p).abs()).collect::<Vec<_>>()),
        }
    } else {
        match &ya {
            Arr::Scalar => 0,
            Arr::List(v) if v.is_empty() => {
                return Err("ValueError: attempt to get argmax of an empty sequence".into());
            }
            Arr::List(v) => argmax(v),
        }
    };
    let (xs, ys) = (tail(&xa, i)?, tail(&ya, i)?);
    if xs.len() < 5 {
        return Ok(None);
    }
    if ys.len() != xs.len() {
        return Err(
            "ValueError: when 1d, distances must match the length of the corresponding dimension"
                .into(),
        );
    }
    let g = gradient(ys, xs);
    let j = argmin(&g);
    if g[j] >= 0.0 {
        return Ok(None);
    }
    let base = percentile(ys, 5.0);
    let edge = xs[j] + (base - ys[j]) / g[j];
    Ok((edge > 0.0).then(|| 1239.84 / edge))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn band(nm: f64, eps: Value) -> Value {
        object(
            "Band",
            &[("nm", json!(nm)), ("a", json!(0.8)), ("eps", eps)],
        )
    }

    #[test]
    fn zeile_mit_und_ohne_eps() {
        let b = json!([band(254.0, json!(8000.0)), band(310.0, json!(2500.0))]);
        assert_eq!(
            exp_line(b, Some(json!("MeCN"))).unwrap_or_default(),
            "UV/Vis (MeCN): λmax (lg ε) = 254 (3.90), 310 nm (3.40)."
        );
        let b = json!([band(254.0, Value::Null)]);
        assert_eq!(
            exp_line(b, None).unwrap_or_default(),
            "UV/Vis: λmax = 254 nm."
        );
    }

    #[test]
    fn banden_und_kante() {
        let x: Vec<f64> = (0..1000).map(|i| 200.0 + 0.5 * f64::from(i)).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|v| 0.8 * (-((v - 254.0) / 12.0).powi(2)).exp())
            .collect();
        let b = bands(json!(x), json!(y), None, None).unwrap_or_default();
        assert_eq!(b.len(), 1);
        assert_eq!(attr_f(&b[0], "nm"), Ok(254.0));
        let g = band_gap(json!(x), json!(y), None).ok().flatten();
        assert!(g.is_some_and(|g| (1239.84 / g - 270.0).abs() < 10.0));
        assert_eq!(
            molar(Some(json!(0.0)), None, Some(json!(5))),
            Ok(Some(json!(5)))
        );
    }
}
