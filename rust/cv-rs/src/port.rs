//! Rust-Port von `aprogram/cv/core.py`: Peaks je Laufrichtung, Redoxpaare, HOMO/LUMO und Experimentalzeile.
//! `load` und `sweeps` bleiben Python (Datei bzw. slice-Objekte); `sweeps` steckt hier intern in `peaks`.

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, as_array, as_float, float_of, fmt, iterate, local_maxima, np_sum, num, object, operand,
    prominence, py_sort, py_str, py_strip, truthy, type_name,
};
use serde_json::{Value, json};

/// Zahl in einer Python-Rechnung (bool zählt als int).
fn pynum(v: &Value) -> Option<f64> {
    match v {
        Value::Bool(b) => Some(f64::from(u8::from(*b))),
        _ => float_of(v),
    }
}

/// `a <op> b` für Zahlen, sonst Pythons TypeError.
fn bin(a: &Value, b: &Value, op: &str) -> Result<(f64, f64), String> {
    match (pynum(a), pynum(b)) {
        (Some(x), Some(y)) => Ok((x, y)),
        _ => Err(format!(
            "TypeError: unsupported operand type(s) for {op}: '{}' and '{}'",
            type_name(a),
            type_name(b)
        )),
    }
}

/// `obj.<name>`; `$undefined` ist None, ein fehlendes `Peak.onset` die Vorgabe None der Datenklasse.
fn attr(p: &Value, name: &str) -> Result<Value, String> {
    let is_peak = p.get("$object").and_then(Value::as_str) == Some("Peak");
    if is_peak && name == "onset" && p.get("attrs").and_then(|a| a.get(name)).is_none() {
        return Ok(Value::Null);
    }
    let v = p
        .get("$object")
        .and(p.get("attrs"))
        .and_then(|a| a.get(name))
        .ok_or_else(|| {
            format!(
                "AttributeError: '{}' object has no attribute '{name}'",
                type_name(p)
            )
        })?;
    Ok(if v.get("$undefined").is_some() {
        Value::Null
    } else {
        v.clone()
    })
}

/// scipy `_select_by_peak_distance`: höhere Peaks verdrängen Nachbarn näher als `distance`.
fn by_distance(peaks: Vec<usize>, x: &[f64], distance: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..peaks.len()).collect();
    // argsort: NaN zuletzt (höchste Priorität)
    order.sort_by(|&a, &b| {
        let (p, q) = (x[peaks[a]], x[peaks[b]]);
        p.is_nan()
            .cmp(&q.is_nan())
            .then(p.partial_cmp(&q).unwrap_or(std::cmp::Ordering::Equal))
    });
    let mut keep = vec![true; peaks.len()];
    for &j in order.iter().rev() {
        if !keep[j] {
            continue;
        }
        let mut k = j;
        while k > 0 && peaks[j] - peaks[k - 1] < distance {
            keep[k - 1] = false;
            k -= 1;
        }
        let mut k = j + 1;
        while k < peaks.len() && peaks[k] - peaks[j] < distance {
            keep[k] = false;
            k += 1;
        }
    }
    peaks
        .into_iter()
        .zip(keep)
        .filter_map(|(p, k)| k.then_some(p))
        .collect()
}

/// `np.gradient(f, x)` mit edge_order=1 (gleiche Abstände: einfache Formel wie numpy).
fn gradient(f: &[f64], x: &[f64]) -> Vec<f64> {
    let n = f.len();
    let dx: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let uniform = dx.iter().all(|&v| v == dx[0]);
    let mut out = vec![0.0; n];
    for k in 1..n - 1 {
        out[k] = if uniform {
            (f[k + 1] - f[k - 1]) / (2.0 * dx[0])
        } else {
            let (d1, d2) = (dx[k - 1], dx[k]);
            let a = -d2 / (d1 * (d1 + d2));
            let b = (d2 - d1) / (d1 * d2);
            let c = d1 / (d2 * (d1 + d2));
            a * f[k - 1] + b * f[k] + c * f[k + 1]
        };
    }
    out[0] = (f[1] - f[0]) / dx[0];
    out[n - 1] = (f[n - 1] - f[n - 2]) / dx[n - 2];
    out
}

/// `sweeps` des Originals als (Beginn, Ende) ohne Ende.
fn sweeps(e: &[f64]) -> Result<Vec<(usize, usize)>, String> {
    if e.len() < 2 {
        return Err("ValueError: a cannot be empty".into());
    }
    if e.len() < 7 {
        return Ok(vec![]); // kein Abschnitt hat dann mehr als 5 Schritte
    }
    let df: Vec<f64> = e.windows(2).map(|w| w[1] - w[0]).collect();
    let l = df.len();
    let k = 1.0 / 5.0;
    let d: Vec<f64> = (0..l)
        .map(|j| {
            let s = (j.saturating_sub(2)..(j + 3).min(l)).fold(0.0, |s, m| s + df[m] * k);
            if s.is_nan() {
                s
            } else if s < 0.0 {
                -1.0
            } else {
                1.0
            }
        })
        .collect();
    let mut cut = vec![0];
    cut.extend(
        (0..l - 1)
            .filter(|&m| d[m + 1] - d[m] != 0.0 || d[m].is_nan() || d[m + 1].is_nan())
            .map(|m| m + 1),
    );
    cut.push(e.len() - 1);
    Ok(cut
        .windows(2)
        .filter(|w| w[1] as isize - w[0] as isize > 5)
        .map(|w| (w[0], w[1] + 1))
        .collect())
}

/// Python-Slice `v[a:b]` mit negativen Grenzen.
fn py_slice<T: Clone>(v: &[T], a: i128, b: i128) -> Vec<T> {
    let n = v.len() as i128;
    let fix = |x: i128| (if x < 0 { x + n } else { x }).clamp(0, n) as usize;
    let (a, b) = (fix(a), fix(b));
    if a < b { v[a..b].to_vec() } else { vec![] }
}

/// Port of `peaks` (`aprogram/cv/core.py:57`).
pub fn peaks(
    e: Value,
    i: Value,
    rel: Option<Value>,
    cycle: Option<Value>,
) -> Result<Vec<Value>, String> {
    let (rel, cycle) = (rel.unwrap_or(json!(0.1)), cycle.unwrap_or(json!(1)));
    let (ea, ia) = (as_array(&e)?, as_array(&i)?);
    let Arr::List(e) = ea else {
        return Err("ValueError: diff requires input that is at least one dimensional".into());
    };
    let sw = sweeps(&e)?;
    let k = match &cycle {
        Value::Bool(b) => 2 * (i128::from(*b) - 1),
        Value::Number(n) if n.is_i64() => 2 * (i128::from(n.as_i64().unwrap_or(0)) - 1),
        Value::Number(n) if n.is_u64() => 2 * (i128::from(n.as_u64().unwrap_or(0)) - 1),
        _ if float_of(&cycle).is_some() => {
            return Err(
                "TypeError: slice indices must be integers or None or have an __index__ method"
                    .into(),
            );
        }
        _ => {
            return Err(format!(
                "TypeError: unsupported operand type(s) for -: '{}' and 'int'",
                type_name(&cycle)
            ));
        }
    };
    let mut sel = py_slice(&sw, k, k + 2);
    if sel.is_empty() {
        sel = py_slice(&sw, 0, 2);
    }
    let span = match &ia {
        Arr::Scalar => {
            // ptp eines Werts: 0, bei NaN/±inf aber NaN
            if as_float(&i)?.is_finite() {
                0.0
            } else {
                f64::NAN
            }
        }
        Arr::List(v) if v.is_empty() => {
            return Err(
                "ValueError: zero-size array to reduction operation maximum which has no identity"
                    .into(),
            );
        }
        Arr::List(v) if v.iter().any(|x| x.is_nan()) => f64::NAN,
        Arr::List(v) => {
            v.iter().copied().fold(f64::NEG_INFINITY, f64::max)
                - v.iter().copied().fold(f64::INFINITY, f64::min)
        }
    };
    let span = if span == 0.0 { 1.0 } else { span };
    let mut out: Vec<(f64, f64, bool, Option<f64>)> = vec![];
    for (a, b) in sel {
        let es = &e[a..b];
        let Arr::List(iv) = &ia else {
            return Err("IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed".into());
        };
        let cur = &iv[a.min(iv.len())..b.min(iv.len())];
        let up = es[es.len() - 1] > es[0];
        let z: Vec<f64> = cur.iter().map(|&c| if up { c } else { -c }).collect();
        let nb = 3.max(z.len() / 20).min(z.len());
        let base = np_sum(&z[..nb]) / nb as f64;
        let n = z.len();
        let pmin = match &rel {
            Value::String(_) | Value::Array(_) => {
                return Err("TypeError: can't multiply sequence by non-int of type 'float'".into());
            }
            _ => {
                pynum(&rel).ok_or_else(|| {
                    format!(
                        "TypeError: unsupported operand type(s) for *: '{}' and 'float'",
                        type_name(&rel)
                    )
                })? * span
            }
        };
        let idx: Vec<usize> = by_distance(local_maxima(&z), &z, 1.max(n / 50))
            .into_iter()
            .filter(|&p| pmin <= prominence(&z, p).0)
            .collect();
        for j in idx {
            let h = z[j] - base;
            let d = gradient(&z[..=j], &es[..=j]);
            let mut m = 0;
            for (q, v) in d.iter().enumerate() {
                if v.is_nan() {
                    m = q;
                    break;
                }
                if v.abs() > d[m].abs() {
                    m = q;
                }
            }
            let on = (d[m] != 0.0).then(|| es[m] - (z[m] - base) / d[m]);
            out.push((es[j], if up { h } else { -h }, up, on));
        }
    }
    let keys: Vec<f64> = out.iter().map(|p| p.0).collect();
    Ok(py_sort(&keys)
        .into_iter()
        .map(|q| {
            let (e, i, up, on) = out[q];
            object(
                "Peak",
                &[
                    ("e", num(e)),
                    ("i", num(i)),
                    ("anodic", json!(up)),
                    ("onset", on.map_or(Value::Null, num)),
                ],
            )
        })
        .collect())
}

/// Redoxpaar mit den Werten, wie Python sie durchreicht.
struct Couple {
    epa: Value,
    epc: Value,
    ipa: Value,
    ipc: Value,
}

impl Couple {
    fn e_half(&self) -> Result<Option<f64>, String> {
        if self.epa.is_null() || self.epc.is_null() {
            return Ok(None);
        }
        let (a, c) = bin(&self.epa, &self.epc, "+")?;
        Ok(Some((a + c) / 2.0))
    }
}

fn couples_of(pk: &Value, max_sep: &Value) -> Result<Vec<Couple>, String> {
    let pk = iterate(pk)?;
    let mut an = vec![];
    for p in &pk {
        if truthy(&attr(p, "anodic")?) {
            an.push(p);
        }
    }
    let mut ca = vec![];
    for p in &pk {
        if !truthy(&attr(p, "anodic")?) {
            ca.push(p);
        }
    }
    let mut pairs = vec![];
    for (x, a) in an.iter().enumerate() {
        for (y, c) in ca.iter().enumerate() {
            let (ae, ce) = (attr(a, "e")?, attr(c, "e")?);
            let (u, v) = bin(&ae, &ce, "-")?;
            let d = u - v;
            if 0.0 <= d && d <= operand(max_sep, "<=")? {
                pairs.push((d, x, y));
            }
        }
    }
    let keys: Vec<f64> = pairs.iter().map(|p| p.0).collect();
    let (mut ua, mut uc) = (vec![false; an.len()], vec![false; ca.len()]);
    let mut out = vec![];
    for q in py_sort(&keys) {
        let (_, x, y) = pairs[q];
        if ua[x] || uc[y] {
            continue;
        }
        (ua[x], uc[y]) = (true, true);
        let (a, c) = (an[x], ca[y]);
        out.push(Couple {
            epa: attr(a, "e")?,
            epc: attr(c, "e")?,
            ipa: attr(a, "i")?,
            ipc: attr(c, "i")?,
        });
    }
    for (x, a) in an.iter().enumerate().filter(|(x, _)| !ua[*x]) {
        let _ = x;
        out.push(Couple {
            epa: attr(a, "e")?,
            epc: Value::Null,
            ipa: attr(a, "i")?,
            ipc: Value::Null,
        });
    }
    for (y, c) in ca.iter().enumerate().filter(|(y, _)| !uc[*y]) {
        let _ = y;
        out.push(Couple {
            epa: Value::Null,
            epc: attr(c, "e")?,
            ipa: Value::Null,
            ipc: attr(c, "i")?,
        });
    }
    let mut keys = vec![];
    for c in &out {
        keys.push(match c.e_half()? {
            Some(h) => h,
            None => pynum(if c.epa.is_null() { &c.epc } else { &c.epa }).unwrap_or(f64::NAN),
        });
    }
    let mut out: Vec<Option<Couple>> = out.into_iter().map(Some).collect();
    Ok(py_sort(&keys)
        .into_iter()
        .filter_map(|q| out[q].take())
        .collect())
}

/// Port of `couples` (`aprogram/cv/core.py:110`).
pub fn couples(pk: Value, max_sep: Option<Value>) -> Result<Vec<Value>, String> {
    Ok(couples_of(&pk, &max_sep.unwrap_or(json!(0.3)))?
        .into_iter()
        .map(|c| {
            object(
                "Couple",
                &[
                    ("epa", c.epa),
                    ("epc", c.epc),
                    ("ipa", c.ipa),
                    ("ipc", c.ipc),
                ],
            )
        })
        .collect())
}

/// Port of `frontier` (`aprogram/cv/core.py:127`).
pub fn frontier(pk: Value, offset: Option<Value>, r#ref: Option<Value>) -> Result<Value, String> {
    let (offset, rf) = (offset.unwrap_or(json!(4.8)), r#ref.unwrap_or(json!(0.0)));
    let mut back = vec![];
    for c in couples_of(&pk, &json!(0.3))? {
        if let Some(h) = c.e_half()? {
            let (h, r) = bin(&num(h), &rf, "-")?;
            back.push(pynum(if h - r >= -0.05 { &c.epc } else { &c.epa }).unwrap_or(f64::NAN));
        }
    }
    let pk = iterate(&pk)?;
    let mut lists = [vec![], vec![]];
    for (w, list) in lists.iter_mut().enumerate() {
        for p in &pk {
            if truthy(&attr(p, "anodic")?) != (w == 0) {
                continue;
            }
            let on = attr(p, "onset")?;
            if on.is_null() {
                continue;
            }
            let e = attr(p, "e")?;
            if pynum(&e).is_some_and(|x| back.contains(&x)) {
                continue;
            }
            let (x, r) = bin(&e, &rf, "-")?;
            if if w == 0 {
                x - r >= -0.05
            } else {
                x - r < -0.05
            } {
                list.push(pynum(&on).unwrap_or(f64::NAN));
            }
        }
    }
    let level = |v: &[f64], better: fn(f64, f64) -> bool| -> Result<Value, String> {
        let Some(&first) = v.first() else {
            return Ok(Value::Null);
        };
        let best = v[1..]
            .iter()
            .fold(first, |b, &x| if better(x, b) { x } else { b });
        let (x, r) = bin(&num(best), &rf, "-")?;
        let (y, o) = bin(&num(x - r), &offset, "+")?;
        Ok(num(-(y + o)))
    };
    let homo = level(&lists[0], |x, b| x < b)?;
    let lumo = level(&lists[1], |x, b| x > b)?;
    Ok(json!({"$tuple": [homo, lumo]}))
}

/// `f"{x:g}"`.
fn fmt_g(x: f64) -> String {
    if !x.is_finite() || x == 0.0 {
        return if x == 0.0 && x.is_sign_negative() {
            "-0".into()
        } else if x == 0.0 {
            "0".into()
        } else {
            fmt(x, 0)
        };
    }
    let s = format!("{x:.5e}");
    let (m, ex) = s.split_once('e').unwrap_or((&s, "0"));
    let ex: i32 = ex.parse().unwrap_or(0);
    let strip = |t: &str| {
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t.to_string()
        }
    };
    if (-4..6).contains(&ex) {
        strip(&format!("{x:.*}", (5 - ex) as usize))
    } else {
        format!(
            "{}e{}{:02}",
            strip(m),
            if ex < 0 { '-' } else { '+' },
            ex.abs()
        )
    }
}

/// `f"{round(x, 2) + 0.0:.2f}"`.
fn f2(x: f64) -> String {
    let s = fmt(x, 2);
    if s == "-0.00" { "0.00".into() } else { s }
}

/// Port of `exp_line` (`aprogram/cv/core.py:142`).
pub fn exp_line(
    cs: Value,
    r#ref: Option<Value>,
    ref_name: Option<Value>,
    conditions: Option<Value>,
    rate_mv_s: Option<Value>,
) -> Result<String, String> {
    if !truthy(&cs) {
        return Ok(String::new());
    }
    let rf = r#ref.unwrap_or(json!(0.0));
    let ref_name = ref_name.unwrap_or(json!("Fc/Fc⁺"));
    let conditions = conditions.unwrap_or(json!(""));
    let rate = rate_mv_s.unwrap_or(json!(100.0));
    let mut parts = vec![];
    for c in iterate(&cs)? {
        if c.get("$object").and_then(Value::as_str) != Some("Couple") {
            attr(&c, "e_half")?;
        }
        let epa = attr(&c, "epa")?;
        let epc = if epa.is_null() {
            Value::Null
        } else {
            attr(&c, "epc")?
        };
        let cp = Couple {
            epa,
            epc,
            ipa: Value::Null,
            ipc: Value::Null,
        };
        if let Some(h) = cp.e_half()? {
            let (h, r) = bin(&num(h), &rf, "-")?;
            let (a, c) = bin(&cp.epa, &cp.epc, "-")?;
            parts.push(format!(
                "E1/2 = {} V (ΔEp = {} mV)",
                f2(h - r),
                fmt(1000.0 * (a - c), 0)
            ));
        } else if !cp.epa.is_null() {
            let (a, r) = bin(&cp.epa, &rf, "-")?;
            parts.push(format!("Epa = {} V (irrev.)", f2(a - r)));
        } else {
            let epc = attr(&c, "epc")?;
            let (a, r) = bin(&epc, &rf, "-")?;
            parts.push(format!("Epc = {} V (irrev.)", f2(a - r)));
        }
    }
    let Value::String(cond) = &conditions else {
        return Err(format!(
            "AttributeError: '{}' object has no attribute 'strip'",
            type_name(&conditions)
        ));
    };
    let g = match &rate {
        Value::String(_) => {
            return Err("ValueError: Unknown format code 'g' for object of type 'str'".into());
        }
        _ => pynum(&rate).map(fmt_g).ok_or_else(|| {
            format!(
                "TypeError: unsupported format string passed to {}.__format__",
                type_name(&rate)
            )
        })?,
    };
    let cond: Vec<String> = [py_strip(cond).to_string(), format!("{g} mV s⁻¹")]
        .into_iter()
        .filter(|p| !p.is_empty())
        .collect();
    Ok(format!(
        "CV ({}; vs {}): {}",
        cond.join(", "),
        py_str(&ref_name),
        parts.join(", ")
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn g_format_wie_python() {
        assert_eq!(fmt_g(100.0), "100");
        assert_eq!(fmt_g(0.5), "0.5");
        assert_eq!(fmt_g(9007199254740992.0), "9.0072e+15");
        assert_eq!(fmt_g(1e-5), "1e-05");
        assert_eq!(f2(-0.001), "0.00");
    }

    #[test]
    fn paar_und_irreversibel() {
        let p = |e: f64, an: bool| {
            object(
                "Peak",
                &[
                    ("e", json!(e)),
                    ("i", json!(1.0)),
                    ("anodic", json!(an)),
                    ("onset", json!(e - 0.05)),
                ],
            )
        };
        let cs =
            couples(json!([p(0.5, true), p(0.43, false), p(1.1, true)]), None).unwrap_or_default();
        assert_eq!(cs.len(), 2);
        let line = exp_line(json!(cs), None, None, None, None).unwrap_or_default();
        assert_eq!(
            line,
            "CV (100 mV s⁻¹; vs Fc/Fc⁺): E1/2 = 0.46 V (ΔEp = 70 mV), Epa = 1.10 V (irrev.)"
        );
    }
}
