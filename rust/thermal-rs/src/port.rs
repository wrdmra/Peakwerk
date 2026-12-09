//! Rust-Port von `aprogram/thermal/core.py`: TGA-Stufen, DSC-Peaks und Experimentalzeilen.
//! Gemeinsame numpy/scipy- und Python-Bausteine liegen in `rust/common` (ADR-009); numpy-Nachbauten, die dort
//! fehlen (arange, gradient, convolve, percentile, trapezoid, `:g`), stehen hier.

#![forbid(unsafe_code)]

use aprogram_common::{
    Arr, argmin, as_array, find_peaks, fmt, interp_at, iterate, median, np_sum, num, object,
    operand, py_sort, py_str, truthy, type_name,
};
use serde_json::{Value, json};

const ZERO_DIM: &str =
    "IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed";

fn list(a: Arr) -> Result<Vec<f64>, String> {
    match a {
        Arr::Scalar => Err(ZERO_DIM.into()),
        Arr::List(v) => Ok(v),
    }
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

/// Pythons `max(a, b)`: b nur, wenn es größer ist.
fn py_max(a: f64, b: f64) -> f64 {
    if b > a { b } else { a }
}

/// `f"{x:g}"` für Zahlen (6 signifikante Stellen, Nullen hinten weg).
fn fmt_g(v: &Value) -> Result<String, String> {
    let x = match v {
        Value::Bool(b) => f64::from(u8::from(*b)),
        _ => aprogram_common::float_of(v).ok_or_else(|| {
            format!(
                "ValueError: Unknown format code 'g' for object of type '{}'",
                type_name(v)
            )
        })?,
    };
    if x.is_nan() {
        return Ok("nan".into());
    }
    if x.is_infinite() {
        return Ok((if x > 0.0 { "inf" } else { "-inf" }).into());
    }
    if x == 0.0 {
        return Ok((if x.is_sign_negative() { "-0" } else { "0" }).into());
    }
    let sci = format!("{x:.5e}");
    let (mant, exp) = sci.split_once('e').unwrap_or((&sci, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let strip = |s: String| {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    };
    if (-4..6).contains(&exp) {
        Ok(strip(format!("{x:.*}", (5 - exp) as usize)))
    } else {
        let sign = if exp < 0 { '-' } else { '+' };
        Ok(format!(
            "{}e{sign}{:02}",
            strip(mant.to_string()),
            exp.unsigned_abs()
        ))
    }
}

/// `_grid`: `np.arange(t[0], t[-1], 0.1)` wie numpy (a[i] = start + i·(a[1] − a[0])) und `np.interp`.
fn grid(t: &Value, y: &Value) -> Result<(Vec<f64>, Vec<f64>), String> {
    let (t, y) = (as_array(t)?, as_array(y)?);
    let t = list(t)?;
    let (Some(&start), Some(&stop)) = (t.first(), t.last()) else {
        return Err("IndexError: index 0 is out of bounds for axis 0 with size 0".into());
    };
    let step = 0.1;
    let len = ((stop - start) / step).ceil();
    if !len.is_finite() {
        return Err("ValueError: arange: cannot compute length".into());
    }
    let len = len.max(0.0) as usize;
    let delta = (start + step) - start;
    let g: Vec<f64> = (0..len)
        .map(|i| {
            if i == 0 {
                start
            } else {
                start + i as f64 * delta
            }
        })
        .collect();
    let Arr::List(y) = y else {
        return Err("ValueError: object of too small depth for desired array".into());
    };
    if y.len() != t.len() {
        return Err("ValueError: fp and xp are not of the same length.".into());
    }
    let (l, r) = (y[0], y[y.len() - 1]);
    let yi = g
        .iter()
        .map(|&x| interp_at(x, &t, &y, l, r))
        .collect::<Result<_, _>>()?;
    Ok((g, yi))
}

/// `_smooth`: gleitender Mittelwert über n Punkte mit Randwerten (`np.pad(mode="edge")`, `np.convolve(valid)`).
fn smooth(y: &[f64], n: usize) -> Result<Vec<f64>, String> {
    if y.is_empty() {
        return Err(
            "ValueError: can't extend empty axis 0 using modes other than 'constant' or 'empty'"
                .into(),
        );
    }
    let n = 1.max(n | 1);
    let h = n / 2;
    let k = 1.0 / n as f64;
    let p: Vec<f64> = std::iter::repeat_n(y[0], h)
        .chain(y.iter().copied())
        .chain(std::iter::repeat_n(y[y.len() - 1], h))
        .collect();
    // shortcut: Summe der Reihe nach; numpy nimmt BLAS-ddot (andere Reihenfolge), Abweichung im ULP-Bereich
    Ok(p.windows(n)
        .map(|w| w.iter().map(|v| v * k).sum())
        .collect())
}

/// `np.gradient(f, x)`: zweite Ordnung innen (ungleichmäßige Abstände), erste Ordnung am Rand.
fn gradient(f: &[f64], x: &[f64]) -> Result<Vec<f64>, String> {
    let n = f.len();
    if n < 2 {
        return Err("ValueError: Shape of array too small to calculate a numerical gradient, at least (edge_order + 1) elements are required.".into());
    }
    let dx: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let uniform = dx.iter().all(|&d| d == dx[0]);
    let mut out = vec![0.0; n];
    for i in 1..n - 1 {
        out[i] = if uniform {
            (f[i + 1] - f[i - 1]) / (2.0 * dx[0])
        } else {
            let (dx1, dx2) = (dx[i - 1], dx[i]);
            let a = -dx2 / (dx1 * (dx1 + dx2));
            let b = (dx2 - dx1) / (dx1 * dx2);
            let c = dx1 / (dx2 * (dx1 + dx2));
            a * f[i - 1] + b * f[i] + c * f[i + 1]
        };
    }
    out[0] = (f[1] - f[0]) / dx[0];
    out[n - 1] = (f[n - 1] - f[n - 2]) / dx[n - 2];
    Ok(out)
}

/// `np.percentile(y, q)` (Methode „linear“).
fn percentile(y: &[f64], q: f64) -> f64 {
    if y.is_empty() || y.iter().any(|x| x.is_nan()) {
        return f64::NAN;
    }
    let mut s = y.to_vec();
    s.sort_by(f64::total_cmp);
    let v = s.len() as f64 * q + (1.0 - q) - 1.0;
    let last = s.len() - 1;
    let (prev, next) = if v >= last as f64 {
        (last, last)
    } else if v < 0.0 {
        (0, 0)
    } else {
        (v.floor() as usize, v.floor() as usize + 1)
    };
    let g = v - prev as f64;
    let (a, b) = (s[prev], s[next]);
    let diff = b - a;
    if g >= 0.5 {
        b - diff * (1.0 - g)
    } else {
        a + diff * g
    }
}

/// `np.trapezoid(y, x)`.
fn trapezoid(y: &[f64], x: &[f64]) -> f64 {
    let t: Vec<f64> = (1..y.len())
        .map(|k| (x[k] - x[k - 1]) * (y[k] + y[k - 1]) / 2.0)
        .collect();
    np_sum(&t)
}

/// Port of `guess_kind` (`aprogram/thermal/core.py:46`).
pub fn guess_kind(y: Value) -> Result<String, String> {
    let dsc = Ok("DSC".to_string());
    let y = match as_array(&y)? {
        Arr::Scalar => {
            // 0-dimensional: y.min() geht, erst y[0] scheitert
            let v = aprogram_common::as_float(&y)?;
            if v.is_nan() || v <= 0.0 {
                return dsc;
            }
            return Err(ZERO_DIM.into());
        }
        Arr::List(v) => v,
    };
    if y.is_empty() {
        return Err(
            "ValueError: zero-size array to reduction operation minimum which has no identity"
                .into(),
        );
    }
    if y.iter().any(|v| v.is_nan()) {
        return dsc;
    }
    let min = y.iter().copied().fold(f64::INFINITY, f64::min);
    let max = np_max(&y);
    let (first, last) = (y[0], y[y.len() - 1]);
    Ok(if min > 0.0 && max <= 1.02 * first && last < 0.98 * first {
        "TGA".into()
    } else {
        "DSC".into()
    })
}

/// Port of `tga` (`aprogram/thermal/core.py:82`).
pub fn tga(t: Value, m: Value, min_loss: Option<Value>) -> Result<Value, String> {
    let min_loss = min_loss.unwrap_or(json!(0.5));
    let (g, y) = grid(&t, &m)?;
    let k = 1.max(y.len() / 200);
    let m0 = np_sum(&y[..k.min(y.len())]) / k as f64;
    let y: Vec<f64> = y.iter().map(|v| 100.0 * v / m0).collect();
    let dtg: Vec<f64> = gradient(&smooth(&y, 51)?, &g)?
        .into_iter()
        .map(|v| -v)
        .collect();
    let dtg_s = smooth(&dtg, 51)?;
    let idx = find_peaks(&dtg_s, None, py_max(np_max(&dtg_s) * 0.05, 1e-4));
    let mut bounds = vec![0];
    bounds.extend(idx.windows(2).map(|w| w[0] + argmin(&dtg_s[w[0]..w[1]])));
    bounds.push(g.len() - 1);
    let mut steps = vec![];
    for (k, &i) in idx.iter().enumerate() {
        let (lo, hi) = (bounds[k], bounds[k + 1]);
        let loss = y[lo] - y[hi];
        if loss < operand(&min_loss, "<")? {
            continue;
        }
        let slope = -dtg_s[i];
        let onset = if slope < 0.0 {
            g[i] + (y[lo] - y[i]) / slope
        } else {
            g[lo]
        };
        steps.push(object(
            "Step",
            &[
                ("start", num(g[lo])),
                ("end", num(g[hi])),
                ("onset", num(py_max(onset, g[lo]))),
                ("dtg_peak", num(g[i])),
                ("loss", num(loss)),
            ],
        ));
    }
    let td5 = y
        .iter()
        .position(|&v| v <= 95.0)
        .map_or(Value::Null, |i| num(g[i]));
    Ok(object(
        "Tga",
        &[
            ("steps", Value::Array(steps)),
            ("td5", td5),
            ("residue", num(y[y.len() - 1])),
            ("t_end", num(g[g.len() - 1])),
        ],
    ))
}

/// Port of `dsc` (`aprogram/thermal/core.py:117`).
pub fn dsc(
    t: Value,
    q: Value,
    rate: Option<Value>,
    mass_mg: Option<Value>,
    endo_up: Option<Value>,
    rel: Option<Value>,
) -> Result<Vec<Value>, String> {
    let rate = rate.unwrap_or(json!(10.0));
    let mass_mg = mass_mg.unwrap_or(json!(0.0));
    let rel = rel.unwrap_or(json!(0.1));
    let (g, y) = grid(&t, &q)?;
    let y = smooth(&y, 15)?;
    let sign = if endo_up.as_ref().is_some_and(truthy) {
        1.0
    } else {
        -1.0
    };
    let base = percentile(&y, 0.5);
    let dev: Vec<f64> = y.iter().map(|v| (v - base).abs()).collect();
    let mut events: Vec<(f64, Value)> = vec![];
    for (s, kind) in [(sign, "endo"), (-sign, "exo")] {
        let z: Vec<f64> = y.iter().map(|v| s * (v - base)).collect();
        let d: Vec<f64> = z.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
        let noise = 1.4826 * median(&d) * 10.0 + 1e-12;
        let prom = py_max(operand(&rel, "*")? * np_max(&dev), noise);
        for i in find_peaks(&z, None, prom) {
            let (mut lo, mut steep) = (i, 0.0);
            while lo > 0 && z[lo - 1] <= z[lo] && (z[lo] - z[lo - 1] > 0.02 * steep || steep == 0.0)
            {
                steep = py_max(steep, z[lo] - z[lo - 1]);
                lo -= 1;
            }
            let (mut hi, mut steep) = (i, 0.0);
            while hi < z.len() - 1
                && z[hi + 1] <= z[hi]
                && (z[hi] - z[hi + 1] > 0.02 * steep || steep == 0.0)
            {
                steep = py_max(steep, z[hi] - z[hi + 1]);
                hi += 1;
            }
            let (xp, fp) = ([g[lo], g[hi]], [z[lo], z[hi]]);
            let line = |x: f64| interp_at(x, &xp, &fp, fp[0], fp[1]);
            let net = (lo..=hi)
                .map(|k| Ok(z[k] - line(g[k])?))
                .collect::<Result<Vec<f64>, String>>()?;
            let area = trapezoid(&net, &g[lo..=hi]);
            let d = gradient(&z[lo..=i], &g[lo..=i])?;
            let j = lo + argmax(&d);
            let bj = line(g[j])?;
            let bslope = (z[hi] - z[lo]) / (g[hi] - g[lo]);
            let onset = if d[j - lo] > bslope {
                g[j] - (z[j] - bj) / (d[j - lo] - bslope)
            } else {
                g[lo]
            };
            let r = operand(&rate, "/")?;
            if r == 0.0 {
                return Err("ZeroDivisionError: division by zero".into());
            }
            let m = operand(&mass_mg, ">")?;
            let dh = area * 60.0 / r / (if m > 0.0 { m } else { 1.0 });
            let ev = object(
                "Event",
                &[
                    ("kind", json!(kind)),
                    ("onset", num(py_max(onset, g[lo]))),
                    ("peak", num(g[i])),
                    ("end", num(g[hi])),
                    (
                        "enthalpy",
                        if r > 0.0 { num(dh.abs()) } else { Value::Null },
                    ),
                ],
            );
            events.push((g[i], ev));
        }
    }
    let keys: Vec<f64> = events.iter().map(|e| e.0).collect();
    Ok(py_sort(&keys)
        .into_iter()
        .map(|k| events[k].1.clone())
        .collect())
}

/// `obj.<name>` als Wert (None als Null).
fn attr<'a>(p: &'a Value, name: &str) -> Result<&'a Value, String> {
    p.get("$object")
        .and(p.get("attrs"))
        .and_then(|a| a.get(name))
        .ok_or_else(|| {
            format!(
                "AttributeError: '{}' object has no attribute '{name}'",
                type_name(p)
            )
        })
}

/// `f"{v:.{prec}f}"` für ein Attribut.
fn attr_fmt(p: &Value, name: &str, prec: usize) -> Result<String, String> {
    let v = attr(p, name)?;
    match v {
        Value::Bool(b) => Ok(fmt(f64::from(u8::from(*b)), prec)),
        _ => aprogram_common::float_of(v)
            .map(|x| fmt(x, prec))
            .ok_or_else(|| {
                format!(
                    "ValueError: Unknown format code 'f' for object of type '{}'",
                    type_name(v)
                )
            }),
    }
}

/// Port of `tga_line` (`aprogram/thermal/core.py:158`).
pub fn tga_line(
    r: Value,
    atmosphere: Option<Value>,
    rate: Option<Value>,
) -> Result<String, String> {
    let mut parts = vec![];
    if !attr(&r, "td5")?.is_null() {
        parts.push(format!("Td5% = {} °C", attr_fmt(&r, "td5", 0)?));
    }
    let steps = attr(&r, "steps")?;
    if truthy(steps) {
        let s = iterate(steps)?
            .iter()
            .map(|s| {
                Ok(format!(
                    "{}% (onset {} °C)",
                    attr_fmt(s, "loss", 1)?,
                    attr_fmt(s, "onset", 0)?
                ))
            })
            .collect::<Result<Vec<_>, String>>()?;
        parts.push(format!("mass loss {}", s.join(", ")));
    }
    parts.push(format!(
        "residue {}% at {} °C",
        attr_fmt(&r, "residue", 1)?,
        attr_fmt(&r, "t_end", 0)?
    ));
    let atmosphere = atmosphere.map_or("N2".into(), |a| py_str(&a));
    let rate = fmt_g(&rate.unwrap_or(json!(10.0)))?;
    Ok(format!(
        "TGA ({atmosphere}, {rate} K/min): {}",
        parts.join("; ")
    ))
}

/// Port of `dsc_line` (`aprogram/thermal/core.py:169`).
pub fn dsc_line(events: Value, rate: Option<Value>) -> Result<String, String> {
    if !truthy(&events) {
        return Ok(String::new());
    }
    let mut parts = vec![];
    for e in iterate(&events)? {
        let dh = if attr(&e, "enthalpy")?.is_null() {
            String::new()
        } else {
            format!(", ΔH = {} J/g", attr_fmt(&e, "enthalpy", 0)?)
        };
        let kind = if attr(&e, "kind")? == "endo" {
            "endotherm"
        } else {
            "exotherm"
        };
        parts.push(format!(
            "{kind} onset {} °C, peak {} °C{dh}",
            attr_fmt(&e, "onset", 1)?,
            attr_fmt(&e, "peak", 1)?
        ));
    }
    let rate = fmt_g(&rate.unwrap_or(json!(10.0)))?;
    Ok(format!("DSC ({rate} K/min): {}", parts.join("; ")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn format_g_wie_python() {
        assert_eq!(fmt_g(&json!(10.0)).as_deref(), Ok("10"));
        assert_eq!(fmt_g(&json!(2147483648.0)).as_deref(), Ok("2.14748e+09"));
        assert_eq!(fmt_g(&json!(0.0001)).as_deref(), Ok("0.0001"));
        assert_eq!(fmt_g(&json!(0.00001234)).as_deref(), Ok("1.234e-05"));
        assert_eq!(fmt_g(&json!(2.5)).as_deref(), Ok("2.5"));
    }

    #[test]
    fn numpy_bausteine() {
        assert_eq!(percentile(&[3.0, 1.0, 2.0, 4.0], 0.5), 2.5);
        assert_eq!(
            gradient(&[0.0, 1.0, 4.0], &[0.0, 1.0, 2.0]),
            Ok(vec![1.0, 2.0, 3.0])
        );
        assert_eq!(trapezoid(&[1.0, 1.0, 1.0], &[0.0, 1.0, 3.0]), 3.0);
        assert_eq!(smooth(&[0.0, 3.0, 0.0], 3), Ok(vec![1.0, 1.0, 1.0]));
    }

    #[test]
    fn zeilen() {
        let e = object(
            "Event",
            &[
                ("kind", json!("endo")),
                ("onset", json!(1.0)),
                ("peak", json!(2.0)),
                ("end", json!(3.0)),
                ("enthalpy", Value::Null),
            ],
        );
        assert_eq!(
            dsc_line(json!([e]), None).as_deref(),
            Ok("DSC (10 K/min): endotherm onset 1.0 °C, peak 2.0 °C")
        );
        assert_eq!(guess_kind(json!([10.0, 9.0, 8.0])).as_deref(), Ok("TGA"));
    }
}
