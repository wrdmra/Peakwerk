//! Rust-Port von `aprogram/xrd/core.py`: Bragg, Scherrer, Reflexe nach SNIP-Untergrund, Abgleich mit einer
//! Referenz und Experimentalzeile. `load` und `background` bleiben Python (Datei, Feld; ADR-011).

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, as_array, attr_f, div, find_peaks, fmt, interp_at, iterate, median, np_sum, num, object,
    operand, py_sort, py_str, type_name, width_half,
};
use serde_json::{Map, Value, json};

const CU_KA: f64 = 1.540598;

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

/// `v ** 2` in Python: endliche Zahlen, deren Quadrat überläuft, geben OverflowError.
fn py_sq(v: &Value) -> Result<f64, String> {
    let x = operand(v, "**")?;
    let r = x * x;
    if x.is_finite() && r.is_infinite() {
        return Err("OverflowError: (34, 'Result too large')".into());
    }
    Ok(r)
}

fn d_of(two_theta: f64, wavelength: f64) -> f64 {
    wavelength / (2.0 * (two_theta / 2.0).to_radians().sin())
}

/// Port of `d_spacing` (`aprogram/xrd/core.py:39`).
pub fn d_spacing(two_theta: f64, wavelength: f64) -> Result<f64, String> {
    Ok(d_of(two_theta, wavelength))
}

fn scherrer_v(
    two_theta: f64,
    fwhm: &Value,
    wavelength: &Value,
    k: &Value,
    instrument: &Value,
) -> Result<Option<f64>, String> {
    let b2 = py_sq(fwhm)? - py_sq(instrument)?;
    if b2 <= 0.0 {
        return Ok(None);
    }
    let kl = operand(k, "*")? * operand(wavelength, "*")? / 10.0;
    Ok(Some(
        kl / (b2.sqrt().to_radians() * (two_theta / 2.0).to_radians().cos()),
    ))
}

/// Port of `scherrer` (`aprogram/xrd/core.py:44`).
pub fn scherrer(
    two_theta: f64,
    fwhm_deg: f64,
    wavelength: f64,
    k: Option<Value>,
    instrument_deg: Option<Value>,
) -> Result<Option<f64>, String> {
    scherrer_v(
        two_theta,
        &num(fwhm_deg),
        &num(wavelength),
        &k.unwrap_or(json!(0.9)),
        &instrument_deg.unwrap_or(json!(0.0)),
    )
}

/// `background(tt, y)` mit `width_deg = 3`: SNIP auf dem mit `uniform_filter1d(…, 5, "nearest")` geglätteten y.
fn background(tt: &Arr, y: &Arr) -> Result<Vec<f64>, String> {
    let Arr::List(tt) = tt else {
        return Err("ValueError: diff requires input that is at least one dimensional".into());
    };
    let diffs: Vec<f64> = tt.windows(2).map(|w| w[1] - w[0]).collect();
    let step = median(&diffs);
    let step = if step == 0.0 { 0.02 } else { step };
    let q = py_int(3.0 / step / 2.0)?;
    let Arr::List(y) = y else {
        return Err("TypeError: len() of unsized object".into());
    };
    let n = y.len();
    let m = q.max(2.0).min(((n as f64) - 1.0).div_euclid(2.0));
    let m = if m < 1.0 { 0 } else { m as usize };
    // scipy: laufende Summe über die am Rand verlängerte Zeile, jede Stelle durch 5 geteilt
    let mut b = Vec::with_capacity(n);
    if n > 0 {
        let at = |i: isize| y[i.clamp(0, n as isize - 1) as usize];
        let mut tmp: f64 = (-2..3).map(at).fold(0.0, |s, v| s + v);
        b.push(tmp / 5.0);
        for l in 1..n as isize {
            tmp += at(l + 2) - at(l - 3);
            b.push(tmp / 5.0);
        }
    }
    for p in 1..=m {
        let mut mid = b.clone();
        for i in p..n - p {
            mid[i] = (b[i - p] + b[i + p]) / 2.0;
        }
        b = b
            .iter()
            .zip(&mid)
            .map(|(&a, &c)| {
                if a.is_nan() || c.is_nan() {
                    f64::NAN
                } else {
                    a.min(c)
                }
            })
            .collect();
    }
    Ok(b)
}

/// `a.max()` mit NaN, das sich durchsetzt.
fn np_max(a: &[f64]) -> f64 {
    if a.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    a.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

/// Port of `reflexes` (`aprogram/xrd/core.py:65`).
pub fn reflexes(
    tt: Value,
    y: Value,
    wavelength: Option<Value>,
    min_rel: Option<Value>,
    instrument_deg: Option<Value>,
    k: Option<Value>,
) -> Result<Vec<Value>, String> {
    let wl = wavelength.unwrap_or(json!(CU_KA));
    let min_rel = min_rel.unwrap_or(json!(2.0));
    let inst = instrument_deg.unwrap_or(json!(0.0));
    let k = k.unwrap_or(json!(0.9));
    let (tta, ya) = (as_array(&tt)?, as_array(&y)?);
    let bg = background(&tta, &ya)?;
    let (Arr::List(tt), Arr::List(y)) = (tta, ya) else {
        return Ok(vec![]); // INFALLIBLE: background lehnt 0-dimensionale Felder schon ab
    };
    let net: Vec<f64> = y.iter().zip(&bg).map(|(a, b)| a - b).collect();
    let top_all = np_max(&net);
    if net.len() < 5 || top_all <= 0.0 {
        return Ok(vec![]);
    }
    let ad: Vec<f64> = net.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    let noise = 1.4826 * median(&ad) / 2f64.sqrt();
    let (a, b) = (operand(&min_rel, "/")? / 100.0 * top_all, 5.0 * noise);
    let height = if b > a { b } else { a };
    let idx = find_peaks(&net, Some(height), 3.0 * noise);
    if idx.is_empty() {
        return Ok(vec![]);
    }
    let xp: Vec<f64> = (0..tt.len().saturating_sub(1)).map(|i| i as f64).collect();
    let dtt: Vec<f64> = tt.windows(2).map(|w| w[1] - w[0]).collect();
    let top = np_max(&idx.iter().map(|&i| net[i]).collect::<Vec<_>>());
    let mut out = vec![];
    for &i in &idx {
        let (l, r) = width_half(&net, i);
        let st = interp_at(
            i as f64,
            &xp,
            &dtt,
            dtt.first().copied().unwrap_or(f64::NAN),
            dtt.last().copied().unwrap_or(f64::NAN),
        )?;
        let (lo, hi) = (l.floor() as usize, r.ceil() as usize + 1);
        let a = &tt[lo.min(tt.len())..hi.min(tt.len())];
        let w: Vec<f64> = net[lo..hi.min(net.len())]
            .iter()
            .map(|v| {
                let c = v - net[i] / 2.0;
                (if c.is_nan() { c } else { c.max(0.0) }) + 1e-12
            })
            .collect();
        if a.len() != w.len() {
            return Err(
                "TypeError: Axis must be specified when shapes of a and weights differ.".into(),
            );
        }
        let aw: Vec<f64> = a.iter().zip(&w).map(|(a, w)| a * w).collect();
        let x = np_sum(&aw) / np_sum(&w);
        let fw = (r - l) * st;
        let d = d_of(x, operand(&wl, "/")?);
        let rel = div(100.0 * net[i], top)?;
        let size = scherrer_v(x, &num(fw), &wl, &k, &inst)?;
        out.push(object(
            "Reflex",
            &[
                ("two_theta", num(x)),
                ("d", num(d)),
                ("height", num(net[i])),
                ("rel", num(rel)),
                ("fwhm", num(fw)),
                ("size_nm", size.map_or(Value::Null, num)),
            ],
        ));
    }
    Ok(out)
}

/// Ein übergebenes Datenklassen-Objekt, wie Python es zurückgibt (`$undefined` wird None).
fn clean(v: &Value) -> Value {
    match v {
        Value::Object(o) if o.contains_key("$undefined") => Value::Null,
        Value::Object(o) => Value::Object(o.iter().map(|(k, v)| (k.clone(), clean(v))).collect()),
        _ => v.clone(),
    }
}

/// `obj.<name>` als Rohwert.
fn attr(p: &Value, name: &str) -> Result<Value, String> {
    p.get("$object")
        .and(p.get("attrs"))
        .and_then(|a| a.get(name))
        .map(clean)
        .ok_or_else(|| {
            format!(
                "AttributeError: '{}' object has no attribute '{name}'",
                type_name(p)
            )
        })
}

/// Port of `compare` (`aprogram/xrd/core.py:99`).
pub fn compare(
    found: Value,
    r#ref: Value,
    tol: Option<Value>,
    min_rel: Option<Value>,
) -> Result<Value, String> {
    let tol = tol.unwrap_or(json!(0.2));
    let min_rel = min_rel.unwrap_or(json!(10.0));
    let mut used = vec![];
    let mut matches = vec![];
    let mut fs: Option<Vec<Value>> = None;
    for r in iterate(&r#ref)? {
        let keep = attr_f(&r, "rel")? >= operand(&min_rel, ">=")?;
        if !keep {
            continue;
        }
        let fs = match &fs {
            Some(f) => f,
            None => fs.insert(iterate(&found)?),
        };
        let rt = attr_f(&r, "two_theta")?;
        let mut best: Option<(f64, usize)> = None;
        for (k, f) in fs.iter().enumerate() {
            let d = (attr_f(f, "two_theta")? - rt).abs();
            if d <= operand(&tol, "<=")? && best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, k));
            }
        }
        let found_tt = match best {
            Some((_, k)) => {
                used.push(k);
                attr(&fs[k], "two_theta")?
            }
            None => Value::Null,
        };
        let mut a = Map::new();
        a.insert("two_theta".into(), attr(&r, "two_theta")?);
        a.insert("found".into(), found_tt);
        a.insert("rel_ref".into(), attr(&r, "rel")?);
        matches.push(json!({"$object": "Match", "attrs": a}));
    }
    let fs = match fs {
        Some(f) => f,
        None => iterate(&found)?,
    };
    let mut extra = vec![];
    for (k, f) in fs.iter().enumerate() {
        if !used.contains(&k) && attr_f(f, "rel")? >= operand(&min_rel, ">=")? {
            extra.push(clean(f));
        }
    }
    Ok(json!({"$tuple": [matches, extra]}))
}

/// Port of `exp_line` (`aprogram/xrd/core.py:117`).
pub fn exp_line(refl: Value, anode: Option<Value>, n: Option<Value>) -> Result<String, String> {
    let anode = anode.unwrap_or(json!("Cu Kα"));
    let n = n.unwrap_or(json!(10));
    let rs = iterate(&refl)?;
    let keys = rs
        .iter()
        .map(|r| attr_f(r, "rel").map(|v| -v))
        .collect::<Result<Vec<_>, _>>()?;
    let by_rel = py_sort(&keys);
    let len = by_rel.len() as i64;
    let end = match &n {
        Value::Null => len,
        Value::Bool(b) => i64::from(*b).min(len),
        Value::Number(v) if v.is_i64() => {
            let v = v.as_i64().unwrap_or(0);
            if v < 0 { (len + v).max(0) } else { v.min(len) }
        }
        _ => {
            return Err(
                "TypeError: slice indices must be integers or None or have an __index__ method"
                    .into(),
            );
        }
    };
    let top: Vec<&Value> = by_rel[..end as usize].iter().map(|&i| &rs[i]).collect();
    let tts = top
        .iter()
        .map(|r| attr_f(r, "two_theta"))
        .collect::<Result<Vec<_>, _>>()?;
    if top.is_empty() {
        return Ok(String::new());
    }
    let body = py_sort(&tts)
        .into_iter()
        .map(|i| {
            Ok(format!(
                "{} ({})",
                fmt(tts[i], 2),
                fmt(attr_f(top[i], "rel")?, 0)
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(format!(
        "PXRD ({}): 2θ = {}°",
        py_str(&anode),
        body.join(", ")
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bragg_und_scherrer() {
        assert!(d_spacing(28.443, CU_KA).is_ok_and(|d| (d - 3.1355).abs() < 1e-3));
        let s = scherrer(30.0, 0.2, CU_KA, None, None).ok().flatten();
        assert!(s.is_some_and(|s| (s - 41.1).abs() < 0.2));
        assert_eq!(
            scherrer(30.0, 0.05, CU_KA, None, Some(json!(0.08))),
            Ok(None)
        );
    }

    #[test]
    fn reflex_und_zeile() {
        let tt: Vec<f64> = (0..1500).map(|i| 5.0 + 0.02 * f64::from(i)).collect();
        let y: Vec<f64> = tt
            .iter()
            .map(|x| 50.0 + 1000.0 * (-0.5 * ((x - 12.0) / 0.085).powi(2)).exp())
            .collect();
        let r = reflexes(json!(tt), json!(y), None, None, None, None).unwrap_or_default();
        assert_eq!(r.len(), 1);
        assert!(attr_f(&r[0], "two_theta").is_ok_and(|x| (x - 12.0).abs() < 0.01));
        let line = exp_line(json!(r), None, None).unwrap_or_default();
        assert_eq!(line, "PXRD (Cu Kα): 2θ = 12.00 (100)°");
        let c = compare(json!(r), json!(r), None, None).unwrap_or_default();
        assert_eq!(c["$tuple"][1], json!([]));
    }
}
