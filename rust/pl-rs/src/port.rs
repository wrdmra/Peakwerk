//! Rust-Port von `aprogram/pl/core.py`: Emissionsmaxima (über `uv.bands`), Halbwertsbreite, Integral,
//! Stokes-Verschiebung, Quantenausbeute, CIE-Farbort, Anzeigefarbe, Anregung gegen Absorption und Experimentalzeile.
//! Gemeinsame numpy/scipy-Bausteine liegen in `rust/common` (ADR-009).

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, Points, argmin, as_array, attr_f, div, float_of, fmt, interp_at, iterate, local_maxima,
    masked, median, np_sum, num, object, operand, prominence, py_sort, py_str, truthy, type_name,
};
use serde_json::{Value, json};

const ZERO_DIM: &str =
    "IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed";

fn np_max(a: &[f64]) -> f64 {
    if a.iter().any(|v| v.is_nan()) {
        return f64::NAN;
    }
    a.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

/// scipy `_select_by_peak_distance`: höhere Maxima zuerst, Nachbarn näher als `distance` fallen weg.
fn by_distance(x: &[f64], peaks: &[usize], distance: f64) -> Vec<usize> {
    let d = distance.ceil();
    let mut order: Vec<usize> = (0..peaks.len()).collect();
    // shortcut: stabile Sortierung statt numpys Quicksort, Gleichstände gleich hoher Maxima können anders fallen
    order.sort_by(|&a, &b| {
        let (u, v) = (x[peaks[a]], x[peaks[b]]);
        u.partial_cmp(&v)
            .unwrap_or_else(|| u.is_nan().cmp(&v.is_nan()))
    });
    let mut keep = vec![true; peaks.len()];
    for &j in order.iter().rev() {
        if !keep[j] {
            continue;
        }
        for k in (0..j).rev() {
            if ((peaks[j] - peaks[k]) as f64) >= d {
                break;
            }
            keep[k] = false;
        }
        for k in j + 1..peaks.len() {
            if ((peaks[k] - peaks[j]) as f64) >= d {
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

/// `int(v)` eines Python-Floats.
fn py_int(v: f64) -> Result<f64, String> {
    if v.is_nan() {
        Err("ValueError: cannot convert float NaN to integer".into())
    } else if v.is_infinite() {
        Err("OverflowError: cannot convert float infinity to integer".into())
    } else {
        Ok(v.trunc())
    }
}

/// Port of `maxima` (`aprogram/pl/core.py:40`), also `uv.bands` (`aprogram/uv/core.py:42`).
pub fn maxima(
    x: Value,
    y: Value,
    lo: Option<Value>,
    rel: Option<Value>,
) -> Result<Vec<Value>, String> {
    let (lo, rel) = (lo.unwrap_or(json!(250.0)), rel.unwrap_or(json!(0.1)));
    let Some((xs, ys)) = masked(&x, &y, &lo)? else {
        return Ok(vec![]);
    };
    if ys.len() < 3 {
        return Ok(vec![]);
    }
    let d: Vec<f64> = xs.windows(2).map(|w| w[1] - w[0]).collect();
    let step = median(&d);
    let step = if step == 0.0 { 1.0 } else { step };
    let prom = operand(&rel, "*")? * np_max(&ys);
    let distance = py_int(5.0 / step)?.max(1.0);
    let idx: Vec<usize> = by_distance(&ys, &local_maxima(&ys), distance)
        .into_iter()
        .filter(|&p| prom <= prominence(&ys, p).0)
        .collect();
    let nm: Vec<f64> = idx.iter().map(|&i| xs[i]).collect();
    Ok(py_sort(&nm)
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

/// `arr[i]` mit numpys Fehlern, negative Indizes wie Python.
fn at(a: &Arr, i: isize) -> Result<f64, String> {
    match a {
        Arr::Scalar => Err(ZERO_DIM.into()),
        Arr::List(v) => {
            let n = v.len() as isize;
            let j = if i < 0 { i + n } else { i };
            if (0..n).contains(&j) {
                Ok(v[j as usize])
            } else {
                Err(format!(
                    "IndexError: index {i} is out of bounds for axis 0 with size {n}"
                ))
            }
        }
    }
}

fn len(a: &Arr) -> Result<isize, String> {
    match a {
        Arr::Scalar => Err("TypeError: len() of unsized object".into()),
        Arr::List(v) => Ok(v.len() as isize),
    }
}

/// Port of `fwhm` (`aprogram/pl/core.py:46`).
pub fn fwhm(x: Value, y: Value, peak_nm: f64) -> Result<Option<f64>, String> {
    let (xa, ya) = (as_array(&x)?, as_array(&y)?);
    let i = match &xa {
        Arr::Scalar => 0,
        Arr::List(v) if v.is_empty() => {
            return Err("ValueError: attempt to get argmin of an empty sequence".into());
        }
        Arr::List(v) => argmin(&v.iter().map(|x| (x - peak_nm).abs()).collect::<Vec<_>>()),
    } as isize;
    let half = at(&ya, i)? / 2.0;
    let mut lo = i;
    while lo > 0 && at(&ya, lo)? > half {
        lo -= 1;
    }
    let mut hi = i;
    while hi < len(&ya)? - 1 && at(&ya, hi)? > half {
        hi += 1;
    }
    if at(&ya, lo)? > half || at(&ya, hi)? > half {
        return Ok(None);
    }
    let edge = |p: isize, q: isize| -> Result<f64, String> {
        let yp = [at(&ya, p)?, at(&ya, q)?];
        let xp = [at(&xa, p)?, at(&xa, q)?];
        interp_at(half, &yp, &xp, xp[0], xp[1])
    };
    let a = edge(lo, lo + 1)?;
    let b = edge(hi, hi - 1)?;
    Ok(Some(b - a))
}

/// `np.trapezoid(y, x)`.
fn trapezoid(y: &[f64], x: &[f64]) -> f64 {
    let t: Vec<f64> = (1..x.len())
        .map(|i| (x[i] - x[i - 1]) * (y[i] + y[i - 1]) / 2.0)
        .collect();
    np_sum(&t)
}

/// `m = (x >= lo) & (x <= hi)`; mit mehr als `min` Treffern `(x[m], y[m])`, sonst None.
fn window(
    x: &Value,
    y: &Value,
    lo: &Value,
    hi: &Value,
    min: usize,
) -> Result<Option<Points>, String> {
    let (xa, ya) = (as_array(x)?, as_array(y)?);
    // numpy vergleicht ein leeres Feld auch mit None ohne Fehler
    let empty = matches!(&xa, Arr::List(v) if v.is_empty());
    let (lo, hi) = if empty {
        (0.0, 0.0)
    } else {
        (operand(lo, ">=")?, operand(hi, "<=")?)
    };
    let Arr::List(xv) = xa else { return Ok(None) };
    let m: Vec<usize> = (0..xv.len())
        .filter(|&i| xv[i] >= lo && xv[i] <= hi)
        .collect();
    if m.len() <= min {
        return Ok(None);
    }
    let Arr::List(yv) = ya else {
        return Err(ZERO_DIM.into());
    };
    if yv.len() != xv.len() {
        return Err(format!(
            "IndexError: boolean index did not match indexed array along axis 0; size of axis is {} but size of corresponding boolean axis is {}",
            yv.len(),
            xv.len()
        ));
    }
    Ok(Some((
        m.iter().map(|&i| xv[i]).collect(),
        m.iter().map(|&i| yv[i]).collect(),
    )))
}

/// Port of `integral` (`aprogram/pl/core.py:63`).
pub fn integral(x: Value, y: Value, lo: Option<Value>, hi: Option<Value>) -> Result<f64, String> {
    let (lo, hi) = (lo.unwrap_or(json!(0.0)), hi.unwrap_or(json!(1e9)));
    Ok(window(&x, &y, &lo, &hi, 1)?.map_or(0.0, |(xs, ys)| trapezoid(&ys, &xs)))
}

/// Port of `stokes` (`aprogram/pl/core.py:69`).
pub fn stokes(abs_nm: f64, em_nm: f64) -> Result<f64, String> {
    Ok(div(1e7, abs_nm)? - div(1e7, em_nm)?)
}

/// `a ** b` für Python-Floats: Überlauf ist ein Fehler.
fn py_pow(a: f64, b: f64) -> Result<f64, String> {
    let r = a.powf(b);
    if r.is_infinite() && a.is_finite() && b.is_finite() {
        Err("OverflowError: (34, 'Result too large')".into())
    } else {
        Ok(r)
    }
}

/// Port of `quantum_yield` (`aprogram/pl/core.py:74`).
pub fn quantum_yield(
    f: f64,
    a: f64,
    n: f64,
    f_ref: f64,
    a_ref: f64,
    n_ref: f64,
    phi_ref: f64,
) -> Result<f64, String> {
    let t1 = phi_ref * div(f, f_ref)?;
    let t2 = div(1.0 - py_pow(10.0, -a_ref)?, 1.0 - py_pow(10.0, -a)?)?;
    let t3 = py_pow(div(n, n_ref)?, 2.0)?;
    Ok(t1 * t2 * t3)
}

fn gauss(x: f64, mu: f64, s1: f64, s2: f64) -> f64 {
    let t = (x - mu) / if x < mu { s1 } else { s2 };
    (-0.5 * (t * t)).exp()
}

/// `cmf` (`aprogram/pl/core.py:84`) für einen Punkt.
fn cmf(nm: f64) -> [f64; 3] {
    [
        1.056 * gauss(nm, 599.8, 37.9, 31.0) + 0.362 * gauss(nm, 442.0, 16.0, 26.7)
            - 0.065 * gauss(nm, 501.1, 20.4, 26.2),
        0.821 * gauss(nm, 568.8, 46.9, 40.5) + 0.286 * gauss(nm, 530.9, 16.3, 31.1),
        1.217 * gauss(nm, 437.0, 11.8, 36.0) + 0.681 * gauss(nm, 459.0, 26.0, 13.8),
    ]
}

/// Port of `cie` (`aprogram/pl/core.py:95`).
pub fn cie(x: Value, y: Value) -> Result<Option<Value>, String> {
    let Some((xs, ys)) = window(&x, &y, &json!(380.0), &json!(780.0), 2)? else {
        return Ok(None);
    };
    let w: Vec<f64> = ys.iter().map(|&v| if v < 0.0 { 0.0 } else { v }).collect();
    let c: Vec<[f64; 3]> = xs.iter().map(|&v| cmf(v)).collect();
    let [cx, cy, cz] = [0, 1, 2].map(|k| {
        let f: Vec<f64> = w.iter().zip(&c).map(|(w, c)| w * c[k]).collect();
        trapezoid(&f, &xs)
    });
    let s = cx + cy + cz;
    Ok((s > 0.0).then(|| json!({"$tuple": [num(cx / s), num(cy / s)]})))
}

/// Port of `srgb` (`aprogram/pl/core.py:106`).
pub fn srgb(cx: f64, cy: f64) -> Result<String, String> {
    let v = [div(cx, cy)?, 1.0, div(1.0 - cx - cy, cy)?];
    const M: [[f64; 3]; 3] = [
        [3.2406, -1.5372, -0.4986],
        [-0.9689, 1.8758, 0.0415],
        [0.0557, -0.2040, 1.0570],
    ];
    let rgb = M.map(|r| r[0] * v[0] + r[1] * v[1] + r[2] * v[2]);
    let top = np_max(&rgb);
    let top = if 1e-9 > top { 1e-9 } else { top };
    let mut out = String::from("#");
    for c in rgb {
        let c = (c / top).clamp(0.0, 1.0); // NaN bleibt NaN wie bei np.clip
        let c = if c <= 0.0031308 {
            12.92 * c
        } else {
            1.055 * c.powf(1.0 / 2.4) - 0.055
        };
        let v = py_int((255.0 * c).round_ties_even())?;
        out += &format!("{:02x}", v as i64);
    }
    Ok(out)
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

/// Port of `excitation_match` (`aprogram/pl/core.py:115`).
pub fn excitation_match(
    ex: Value,
    absorb: Value,
    tol: Option<Value>,
) -> Result<Vec<Value>, String> {
    let tol = tol.unwrap_or(json!(10.0));
    let mut out = vec![];
    for b in iterate(&ex)? {
        let mut near: Option<(Value, f64)> = None;
        for a in iterate(&absorb)? {
            let k = (attr_f(&a, "nm")? - attr_f(&b, "nm")?).abs();
            if near.as_ref().is_none_or(|(_, best)| k < *best) {
                near = Some((a, k));
            }
        }
        let bn = attr(&b, "nm")?;
        let m = match near {
            Some((a, _))
                if truthy(&a)
                    && (attr_f(&a, "nm")? - attr_f(&b, "nm")?).abs() <= operand(&tol, "<=")? =>
            {
                attr(&a, "nm")?
            }
            _ => Value::Null,
        };
        out.push(json!({"$tuple": [bn, m]}));
    }
    Ok(out)
}

/// `f"{v:.{prec}f}"` für einen beliebigen Wert.
fn fmt_val(v: &Value, prec: usize) -> Result<String, String> {
    match v {
        Value::Bool(b) => Ok(fmt(f64::from(u8::from(*b)), prec)),
        Value::String(_) => {
            Err("ValueError: Unknown format code 'f' for object of type 'str'".into())
        }
        _ => float_of(v).map(|x| fmt(x, prec)).ok_or_else(|| {
            format!(
                "TypeError: unsupported format string passed to {}.__format__",
                type_name(v)
            )
        }),
    }
}

/// `v[i]` für die Werte, die als `cie_xy` vorkommen.
fn item(v: &Value, i: usize) -> Result<Value, String> {
    let seq = match v {
        Value::Array(a) => a.clone(),
        Value::String(s) => s.chars().map(|c| Value::String(c.into())).collect(),
        Value::Object(o) => match o.get("$tuple") {
            Some(Value::Array(a)) => a.clone(),
            _ if !o.contains_key("$object") && float_of(v).is_none() => {
                return Err(format!("KeyError: {i}"));
            }
            _ => {
                return Err(format!(
                    "TypeError: '{}' object is not subscriptable",
                    type_name(v)
                ));
            }
        },
        _ => {
            return Err(format!(
                "TypeError: '{}' object is not subscriptable",
                type_name(v)
            ));
        }
    };
    seq.get(i)
        .cloned()
        .ok_or_else(|| "IndexError: tuple index out of range".into())
}

/// `", ".join(f"{b.nm:.0f}" for b in bs)`.
fn nm_list(bs: &Value) -> Result<String, String> {
    Ok(iterate(bs)?
        .iter()
        .map(|b| fmt_val(&attr(b, "nm")?, 0))
        .collect::<Result<Vec<_>, _>>()?
        .join(", "))
}

/// Port of `exp_line` (`aprogram/pl/core.py:129`).
#[expect(clippy::too_many_arguments, reason = "Signatur des Originals")]
pub fn exp_line(
    em: Value,
    solvent: Option<Value>,
    lam_ex: Option<Value>,
    stokes_cm: Option<Value>,
    phi: Option<Value>,
    standard: Option<Value>,
    cie_xy: Option<Value>,
    ex: Option<Value>,
) -> Result<String, String> {
    if !truthy(&em) {
        return Ok(String::new());
    }
    let some = |v: Option<Value>| v.filter(|v| !v.is_null());
    let lam = match lam_ex.filter(truthy) {
        Some(l) => Value::String(format!("λex = {} nm", fmt_val(&l, 0)?)),
        None => json!(""),
    };
    let mut cond = vec![];
    for p in [solvent.unwrap_or(json!("")), lam]
        .iter()
        .filter(|p| truthy(p))
    {
        match p {
            Value::String(s) => cond.push(s.clone()),
            _ => {
                return Err(format!(
                    "TypeError: sequence item {}: expected str instance, {} found",
                    cond.len(),
                    type_name(p)
                ));
            }
        }
    }
    let cond = cond.join(", ");
    let mut parts = vec![format!("λem = {} nm", nm_list(&em)?)];
    if let Some(ex) = ex.filter(truthy) {
        parts.push(format!("excitation maxima {} nm", nm_list(&ex)?));
    }
    if let Some(s) = some(stokes_cm) {
        parts.push(format!("Stokes shift {} cm⁻¹", fmt_val(&s, 0)?));
    }
    if let Some(p) = some(phi) {
        let p = fmt_val(&p, 2)?;
        let std = standard.unwrap_or(json!(""));
        let std = if truthy(&std) {
            format!(" ({})", py_str(&std))
        } else {
            String::new()
        };
        parts.push(format!("ΦF = {p}{std}"));
    }
    if let Some(c) = cie_xy.filter(truthy) {
        let (a, b) = (fmt_val(&item(&c, 0)?, 2)?, fmt_val(&item(&c, 1)?, 2)?);
        parts.push(format!("CIE (x, y) = ({a}, {b})"));
    }
    let head = if cond.is_empty() {
        String::new()
    } else {
        format!(" ({cond})")
    };
    Ok(format!("Fluorescence{head}: {}", parts.join(", ")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn abstand_und_farbe() {
        assert_eq!(
            by_distance(&[0.0, 2.0, 0.0, 3.0, 0.0], &[1, 3], 3.0),
            vec![3]
        );
        assert_eq!(
            by_distance(&[0.0, 2.0, 0.0, 3.0, 0.0], &[1, 3], 1.0),
            vec![1, 3]
        );
        assert_eq!(srgb(0.64, 0.33), Ok("#ff0000".into()));
        assert!(srgb(0.3, 0.0).is_err());
        assert_eq!(stokes(350.0, 450.0).map(|v| v.round()), Ok(6349.0));
    }
}
