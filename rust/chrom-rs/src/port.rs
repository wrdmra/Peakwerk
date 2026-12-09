//! Rust-Port von `aprogram/chrom/core.py`: Rauschen, Peaksuche mit Integration, Hauptpeak,
//! Enantiomere und Experimentalzeile. Numpy und scipy (`find_peaks`, `peak_widths`, `percentile`,
//! `convolve`, `interp`, `trapezoid`) sind so nachgebaut, dass Reihenfolge und Rundung passen.

#![forbid(unsafe_code)]

use serde_json::{Map, Value, json};

/// `np.asarray(v, dtype=float)`: ein Wert (0-dimensional) oder eine Liste.
enum Arr {
    Scalar,
    List(Vec<f64>),
}

fn as_float(v: &Value) -> Result<f64, String> {
    match v {
        Value::Null => Ok(f64::NAN),
        Value::Bool(b) => Ok(f64::from(u8::from(*b))),
        Value::String(s) => {
            let x = py_strip(s).replace('_', "");
            match x.to_ascii_lowercase().trim_start_matches(['+', '-']) {
                "inf" | "infinity" | "nan" => x
                    .to_ascii_lowercase()
                    .replace("infinity", "inf")
                    .parse()
                    .map_err(|_| String::new()),
                _ => x.parse::<f64>().map_err(|_| String::new()),
            }
            .map_err(|_| format!("ValueError: could not convert string to float: '{s}'"))
        }
        Value::Array(_) => Err("ValueError: setting an array element with a sequence.".into()),
        _ => float_of(v).ok_or_else(|| {
            format!(
                "TypeError: float() argument must be a string or a real number, not '{}'",
                type_name(v)
            )
        }),
    }
}

fn as_array(v: &Value) -> Result<Arr, String> {
    let items = match v {
        Value::Array(a) => a,
        Value::Object(o) => match o.get("$tuple") {
            Some(Value::Array(a)) => a,
            _ => return as_float(v).map(|_| Arr::Scalar),
        },
        _ => return as_float(v).map(|_| Arr::Scalar),
    };
    items
        .iter()
        .map(as_float)
        .collect::<Result<_, _>>()
        .map(Arr::List)
}

/// Zahl für eine Python-Rechnung (`snr * n`, `t >= t_from`): None und Texte gehen nicht.
fn operand(v: &Value, op: &str) -> Result<f64, String> {
    match v {
        Value::Bool(b) => Ok(f64::from(u8::from(*b))),
        _ => float_of(v).ok_or_else(|| {
            format!(
                "TypeError: '{op}' not supported between instances of 'float' and '{}'",
                type_name(v)
            )
        }),
    }
}

/// Port of `noise` (`aprogram/chrom/core.py:22`).
pub fn noise(y: Value) -> Result<f64, String> {
    match as_array(&y)? {
        Arr::Scalar => {
            Err("ValueError: diff requires input that is at least one dimensional".into())
        }
        Arr::List(y) => Ok(noise_of(&y)),
    }
}

fn noise_of(y: &[f64]) -> f64 {
    let d: Vec<f64> = y.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    let r = 1.4826 * median(&d) / 2f64.sqrt();
    if r == 0.0 { 1e-12 } else { r }
}

/// Port of `find` (`aprogram/chrom/core.py:37`).
pub fn find(
    t: Value,
    y: Value,
    t_from: Option<Value>,
    t_to: Option<f64>,
    min_pct: Option<Value>,
    snr: Option<Value>,
) -> Result<Vec<Value>, String> {
    let t_from = t_from.unwrap_or_else(|| json!(0.0));
    let min_pct = min_pct.unwrap_or_else(|| json!(0.05));
    let snr = snr.unwrap_or_else(|| json!(10.0));
    let (t, y) = (as_array(&t)?, as_array(&y)?);
    // `t >= t_from` scheitert an None oder Text nur, wenn t nicht leer ist
    let t = match t {
        Arr::Scalar => {
            operand(&t_from, ">=")?;
            return Ok(vec![]); // 0-dimensional: höchstens ein Punkt bleibt, also < 5
        }
        Arr::List(t) => t,
    };
    let t_from = if t.is_empty() {
        0.0
    } else {
        operand(&t_from, ">=")?
    };
    let hi_t = match t_to {
        Some(x) => x,
        None if t.is_empty() => {
            return Err(
                "ValueError: zero-size array to reduction operation maximum which has no identity"
                    .into(),
            );
        }
        None if t.iter().any(|x| x.is_nan()) => f64::NAN,
        None => t.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    };
    let Arr::List(y) = y else {
        return Err(
            "IndexError: too many indices for array: array is 0-dimensional, but 1 were indexed"
                .into(),
        );
    };
    if t.len() != y.len() {
        return Err(format!(
            "IndexError: boolean index did not match indexed array along axis 0; size of axis is {} but size of corresponding boolean axis is {}",
            y.len(),
            t.len()
        ));
    }
    let keep: Vec<usize> = (0..t.len())
        .filter(|&i| t[i] >= t_from && t[i] <= hi_t)
        .collect();
    let (t, y): (Vec<f64>, Vec<f64>) = keep.iter().map(|&i| (t[i], y[i])).unzip();
    if t.len() < 5 {
        return Ok(vec![]);
    }
    let snr = operand(&snr, "*")?;
    let n = noise_of(&y);
    let base = percentile10(&y);
    let cand = local_maxima(&y);
    let mut idx = vec![];
    for &p in &cand {
        let (prom, _, _) = prominence(&y, p);
        if prom >= snr * n {
            idx.push(p);
        }
    }
    let ys: Vec<f64> = (0..y.len())
        .map(|k| (k.saturating_sub(2)..(k + 3).min(y.len())).fold(0.0, |s, j| s + y[j] * 0.2))
        .collect();
    let mut edges = vec![0];
    edges.extend(&idx);
    edges.push(y.len() - 1);
    let mut peaks = vec![];
    for (k, &i) in idx.iter().enumerate() {
        let (left, right) = width_half(&y, i);
        let v_lo = edges[k] + argmin(&ys[edges[k]..=i]);
        let v_hi = i + argmin(&ys[i..=edges[k + 2]]);
        let mut lo = v_lo.max(i.min(left as usize));
        while lo > v_lo && ys[lo - 1] < ys[lo] && ys[lo] > base + 3.0 * n {
            lo -= 1;
        }
        let mut hi = v_hi.min(i.max(right.ceil() as usize));
        while hi < v_hi && ys[hi + 1] < ys[hi] && ys[hi] > base + 3.0 * n {
            hi += 1;
        }
        let (xp, fp) = ([t[lo], t[hi]], [y[lo], y[hi]]);
        let f: Vec<f64> = (lo..=hi).map(|j| y[j] - interp(t[j], xp, fp)).collect();
        let parts: Vec<f64> = (0..f.len() - 1)
            .map(|j| (t[lo + j + 1] - t[lo + j]) * (f[j + 1] + f[j]) / 2.0)
            .collect();
        let area = np_sum(&parts) * 60.0;
        let h = y[i] - interp(t[i], xp, fp);
        if area > 0.0 {
            peaks.push([t[i], t[lo], t[hi], h, area, 0.0]);
        }
    }
    normalise(&mut peaks);
    if !peaks.is_empty() {
        let min_pct = operand(&min_pct, ">=")?;
        peaks.retain(|p| p[5] >= min_pct);
    }
    normalise(&mut peaks);
    Ok(peaks.iter().map(peak_value).collect())
}

/// Port of `main_peak` (`aprogram/chrom/core.py:83`).
pub fn main_peak(peaks: Value) -> Result<Option<Value>, String> {
    if !truthy(&peaks) {
        return Ok(None);
    }
    let items = iterate(&peaks)?;
    let mut best: Option<(f64, &Value)> = None;
    for p in &items {
        let a = attr(p, "area")?;
        if best.is_none_or(|(b, _)| a > b) {
            best = Some((a, p));
        }
    }
    Ok(best.map(|(_, p)| with_pct(p)))
}

/// Port of `enantiomers` (`aprogram/chrom/core.py:87`).
pub fn enantiomers(peaks: Value) -> Result<Option<Value>, String> {
    let Some((ee, a, b, rs)) = enantiomers_raw(&peaks)? else {
        return Ok(None);
    };
    Ok(Some(json!({"$tuple": [num(ee), a, b, num(rs)]})))
}

/// Port of `exp_line` (`aprogram/chrom/core.py:100`).
pub fn exp_line(
    peaks: Value,
    method: Option<Value>,
    detector: Option<Value>,
    conditions: Option<Value>,
    chiral: Option<Value>,
) -> Result<String, String> {
    let method = method.unwrap_or_else(|| json!("HPLC"));
    let detector = detector.unwrap_or_else(|| json!(""));
    let conditions = conditions.unwrap_or_else(|| json!(""));
    let chiral = chiral.unwrap_or_else(|| json!(false));
    let Some(p) = main_peak(peaks.clone())? else {
        return Ok(String::new());
    };
    let strip = |v: &Value| match v {
        Value::String(s) => Ok(py_strip(s).to_string()),
        _ => Err(format!(
            "AttributeError: '{}' object has no attribute 'strip'",
            type_name(v)
        )),
    };
    let cond: Vec<String> = [strip(&conditions)?, strip(&detector)?]
        .into_iter()
        .filter(|x| !x.is_empty())
        .collect();
    let cond = cond.join(", ");
    let method = py_str(&method);
    let head = if cond.is_empty() {
        format!("{method}: ")
    } else {
        format!("{method} ({cond}): ")
    };
    if truthy(&chiral)
        && let Some((ee, a, b, _)) = enantiomers_raw(&peaks)?
    {
        let (ar, br) = (attr(&a, "rt")?, attr(&b, "rt")?);
        return Ok(format!(
            "{head}tR (major) = {} min, tR (minor) = {} min, {}% ee",
            fmt(ar, 2),
            fmt(br, 2),
            fmt(ee, 0)
        ));
    }
    Ok(format!(
        "{head}tR = {} min, purity {}% (area)",
        fmt(attr(&p, "rt")?, 2),
        fmt(attr(&p, "pct")?, 1)
    ))
}

fn enantiomers_raw(peaks: &Value) -> Result<Option<(f64, Value, Value, f64)>, String> {
    let items = match peaks {
        Value::Null | Value::Bool(_) | Value::Number(_) => {
            return Err(format!(
                "TypeError: object of type '{}' has no len()",
                type_name(peaks)
            ));
        }
        _ => iterate(peaks)?,
    };
    if items.len() < 2 {
        return Ok(None);
    }
    let keys = items
        .iter()
        .map(|p| attr(p, "area").map(|a| -a))
        .collect::<Result<Vec<_>, _>>()?;
    let order = py_sort(&keys);
    let (a, b) = (with_pct(&items[order[0]]), with_pct(&items[order[1]]));
    let (aa, ba) = (attr(&a, "area")?, attr(&b, "area")?);
    let ee = div(100.0 * (aa - ba), aa + ba)?;
    let (first, second) = if attr(&b, "rt")? < attr(&a, "rt")? {
        (&b, &a)
    } else {
        (&a, &b)
    };
    let w = (attr(first, "end")? - attr(first, "start")?)
        + (attr(second, "end")? - attr(second, "start")?);
    let rs = div(2.0 * (attr(second, "rt")? - attr(first, "rt")?), w)?;
    Ok(Some((ee, a, b, rs)))
}

/// Ein Peak wie die Datenklasse ihn baut: fehlendes `pct` ist 0.0.
fn with_pct(p: &Value) -> Value {
    let mut p = p.clone();
    if p["$object"] == "Peak"
        && let Some(Value::Object(attrs)) = p.get_mut("attrs")
        && !attrs.contains_key("pct")
    {
        attrs.insert("pct".into(), json!(0.0));
    }
    p
}

fn div(a: f64, b: f64) -> Result<f64, String> {
    if b == 0.0 {
        Err("ZeroDivisionError: division by zero".into())
    } else {
        Ok(a / b)
    }
}

// ---------------------------------------------------------------- Python-Verhalten

/// Python-Name des Typs, wie ihn Fehlermeldungen nennen.
fn type_name(v: &Value) -> String {
    match v {
        Value::Null => "NoneType".into(),
        Value::Bool(_) => "bool".into(),
        Value::Number(n) if n.is_f64() => "float".into(),
        Value::Number(_) => "int".into(),
        Value::String(_) => "str".into(),
        Value::Array(_) => "list".into(),
        Value::Object(o) => match o.get("$object") {
            Some(Value::String(c)) => c.clone(),
            _ if o.contains_key("$num") || o.contains_key("$float") => "float".into(),
            _ if o.contains_key("$tuple") => "tuple".into(),
            _ => "dict".into(),
        },
    }
}

/// `str(v)` für die Werte, die als Methode vorkommen.
fn py_str(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        Value::Null => "None".into(),
        Value::Bool(b) => (if *b { "True" } else { "False" }).into(),
        Value::Number(n) if !n.is_f64() => n.to_string(),
        _ => match float_of(v) {
            Some(x) if x.is_nan() => "nan".into(),
            Some(x) if x.is_infinite() => (if x > 0.0 { "inf" } else { "-inf" }).into(),
            Some(x) if x == x.trunc() && x.abs() < 1e16 => format!("{x:.1}"),
            Some(x) => format!("{x}"),
            None => v.to_string(),
        },
    }
}

fn float_of(v: &Value) -> Option<f64> {
    match v {
        Value::Number(n) => n.as_f64(),
        Value::Object(o) => match o.get("$num").and_then(Value::as_str) {
            Some("NaN") => Some(f64::NAN),
            Some("Infinity") => Some(f64::INFINITY),
            Some("-Infinity") => Some(f64::NEG_INFINITY),
            Some("-0") => Some(-0.0),
            _ => o
                .get("$float")
                .and_then(Value::as_str)
                .and_then(|s| s.parse().ok()),
        },
        _ => None,
    }
}

fn truthy(v: &Value) -> bool {
    match v {
        Value::Null => false,
        Value::Bool(b) => *b,
        Value::Number(_) => float_of(v).is_some_and(|x| x != 0.0),
        Value::String(s) => !s.is_empty(),
        Value::Array(a) => !a.is_empty(),
        Value::Object(o) => match float_of(v) {
            Some(x) => x != 0.0,
            None if o.contains_key("$object") => true,
            None => match o.get("$tuple").or(o.get("$set")) {
                Some(Value::Array(a)) => !a.is_empty(),
                _ => !o.is_empty(),
            },
        },
    }
}

/// `for x in v`: Liste, Tupel, Zeichen eines Strings, Schlüssel eines Dicts.
fn iterate(v: &Value) -> Result<Vec<Value>, String> {
    match v {
        Value::Array(a) => Ok(a.clone()),
        Value::String(s) => Ok(s.chars().map(|c| Value::String(c.into())).collect()),
        Value::Object(o) => match o.get("$tuple").or(o.get("$set")) {
            Some(Value::Array(a)) => Ok(a.clone()),
            _ if o.contains_key("$object") || float_of(v).is_some() => Err(not_iterable(v)),
            _ => Ok(o.keys().map(|k| Value::String(k.clone())).collect()),
        },
        _ => Err(not_iterable(v)),
    }
}

fn not_iterable(v: &Value) -> String {
    format!("TypeError: '{}' object is not iterable", type_name(v))
}

/// `p.<name>` eines Peaks als Zahl.
fn attr(p: &Value, name: &str) -> Result<f64, String> {
    let missing = || {
        format!(
            "AttributeError: '{}' object has no attribute '{name}'",
            type_name(p)
        )
    };
    let attrs = p.get("$object").and(p.get("attrs")).ok_or_else(missing)?;
    match attrs.get(name) {
        Some(x) => float_of(x).ok_or_else(|| format!("TypeError: '{name}' is not a number")),
        None if name == "pct" && p["$object"] == "Peak" => Ok(0.0),
        None => Err(missing()),
    }
}

fn num(x: f64) -> Value {
    if x.is_nan() {
        json!({"$num": "NaN"})
    } else if x.is_infinite() {
        json!({"$num": if x > 0.0 { "Infinity" } else { "-Infinity" }})
    } else if x == 0.0 && x.is_sign_negative() {
        json!({"$num": "-0"})
    } else {
        json!(x)
    }
}

fn peak_value(p: &[f64; 6]) -> Value {
    let names = ["rt", "start", "end", "height", "area", "pct"];
    let attrs: Map<String, Value> = names
        .iter()
        .zip(p)
        .map(|(k, &x)| ((*k).to_string(), num(x)))
        .collect();
    json!({"$object": "Peak", "attrs": attrs})
}

/// `str.strip()`: Pythons Leerraum umfasst auch die Trennzeichen U+001C bis U+001F.
fn py_strip(s: &str) -> &str {
    s.trim_matches(|c: char| c.is_whitespace() || ('\x1c'..='\x1f').contains(&c))
}

/// `f"{x:.{prec}f}"`.
fn fmt(x: f64, prec: usize) -> String {
    if x.is_nan() {
        "nan".into()
    } else if x.is_infinite() {
        (if x > 0.0 { "inf" } else { "-inf" }).into()
    } else {
        format!("{x:.prec$}")
    }
}

/// Reihenfolge von `sorted(keys)` (stabil, nur `<`): CPythons Lauf-Erkennung und binäres Einsortieren,
/// für kurze Listen genau wie list.sort, damit auch NaN-Schlüssel gleich landen.
fn py_sort(keys: &[f64]) -> Vec<usize> {
    let mut a: Vec<usize> = (0..keys.len()).collect();
    let n = a.len();
    if n >= 64 {
        a.sort_by(|&i, &j| {
            keys[i]
                .partial_cmp(&keys[j])
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        return a;
    }
    if n < 2 {
        return a;
    }
    let lt = |a: &[usize], i: usize, j: usize| keys[a[i]] < keys[a[j]];
    let mut run = 1;
    while run < n && !lt(&a, run, run - 1) {
        run += 1;
    }
    if run < n {
        let descend = run == 1 || !lt(&a, 0, run - 1);
        if descend {
            if run > 1 {
                a[..run].reverse();
            }
            run += 1;
            let mut neq = 0;
            while run < n {
                if lt(&a, run, run - 1) {
                    if neq > 0 {
                        a[run - neq - 1..run].reverse();
                        neq = 0;
                    }
                } else if lt(&a, run - 1, run) {
                    break;
                } else {
                    neq += 1;
                }
                run += 1;
            }
            if neq > 0 {
                a[run - neq - 1..run].reverse();
            }
            a[..run].reverse();
            while run < n && !lt(&a, run, run - 1) {
                run += 1;
            }
        }
    }
    for ok in run..n {
        let pivot = a[ok];
        let (mut l, mut r) = (0, ok);
        while l < r {
            let m = (l + r) >> 1;
            if keys[pivot] < keys[a[m]] {
                r = m
            } else {
                l = m + 1
            }
        }
        a.copy_within(l..ok, l + 1);
        a[l] = pivot;
    }
    a
}

/// `_normalise`: `sum()` von Python rechnet seit 3.12 kompensiert (Neumaier).
fn normalise(peaks: &mut [[f64; 6]]) {
    let mut tot = 0.0;
    if let Some((first, rest)) = peaks.split_first() {
        let (mut s, mut c) = (first[4], 0.0);
        for p in rest {
            let x = p[4];
            let t = s + x;
            c += if s.abs() >= x.abs() {
                (s - t) + x
            } else {
                (x - t) + s
            };
            s = t;
        }
        tot = if c != 0.0 && c.is_finite() { s + c } else { s };
    }
    let tot = if tot == 0.0 { 1.0 } else { tot };
    for p in peaks.iter_mut() {
        p[5] = 100.0 * p[4] / tot;
    }
}

// ---------------------------------------------------------------- numpy / scipy

fn median(d: &[f64]) -> f64 {
    if d.is_empty() || d.iter().any(|x| x.is_nan()) {
        return f64::NAN;
    }
    let mut s = d.to_vec();
    s.sort_by(f64::total_cmp);
    let m = s.len() / 2;
    if s.len() % 2 == 1 {
        s[m]
    } else {
        (s[m - 1] + s[m]) / 2.0
    }
}

/// `np.percentile(y, 10)` (Methode „linear“, numpys Index- und Interpolationsformel).
fn percentile10(y: &[f64]) -> f64 {
    if y.iter().any(|x| x.is_nan()) {
        return f64::NAN;
    }
    let mut s = y.to_vec();
    s.sort_by(f64::total_cmp);
    let q = 0.1;
    let v = s.len() as f64 * q + (1.0 - q) - 1.0; // numpy: n·q + (α + q(1 − α − β)) − 1 mit α = β = 1
    let (prev, next) = if v >= (s.len() - 1) as f64 {
        (s.len() - 1, s.len() - 1)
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

/// scipy `_local_maxima_1d`: Mitte jedes (auch flachen) lokalen Maximums.
fn local_maxima(x: &[f64]) -> Vec<usize> {
    let mut mid = vec![];
    let i_max = x.len().saturating_sub(1);
    let mut i = 1;
    while i < i_max {
        if x[i - 1] < x[i] {
            let mut ahead = i + 1;
            while ahead < i_max && x[ahead] == x[i] {
                ahead += 1;
            }
            if x[ahead] < x[i] {
                mid.push((i + ahead - 1) / 2);
                i = ahead;
            }
        }
        i += 1;
    }
    mid
}

/// scipy `_peak_prominences` ohne Fenster: (Prominenz, linke Basis, rechte Basis).
fn prominence(x: &[f64], peak: usize) -> (f64, usize, usize) {
    let (mut lb, mut left_min) = (peak, x[peak]);
    let mut i = peak as isize;
    while i >= 0 && x[i as usize] <= x[peak] {
        if x[i as usize] < left_min {
            left_min = x[i as usize];
            lb = i as usize;
        }
        i -= 1;
    }
    let (mut rb, mut right_min) = (peak, x[peak]);
    let mut i = peak;
    while i < x.len() && x[i] <= x[peak] {
        if x[i] < right_min {
            right_min = x[i];
            rb = i;
        }
        i += 1;
    }
    let m = if right_min > left_min {
        right_min
    } else {
        left_min
    };
    (x[peak] - m, lb, rb)
}

/// scipy `_peak_widths` bei halber Prominenz: linke und rechte Schnittposition.
fn width_half(x: &[f64], peak: usize) -> (f64, f64) {
    let (prom, i_min, i_max) = prominence(x, peak);
    let height = x[peak] - prom * 0.5;
    let mut i = peak;
    while i_min < i && height < x[i] {
        i -= 1;
    }
    let mut left = i as f64;
    if x[i] < height {
        left += (height - x[i]) / (x[i + 1] - x[i]);
    }
    let mut i = peak;
    while i < i_max && height < x[i] {
        i += 1;
    }
    let mut right = i as f64;
    if x[i] < height {
        right -= (height - x[i]) / (x[i - 1] - x[i]);
    }
    (left, right)
}

/// `np.argmin`: erstes Minimum, ein NaN gewinnt sofort.
fn argmin(v: &[f64]) -> usize {
    let mut best = 0;
    for (i, &x) in v.iter().enumerate() {
        if x.is_nan() {
            return i;
        }
        if x < v[best] {
            best = i;
        }
    }
    best
}

/// `np.interp(x, [x0, x1], [f0, f1])`.
fn interp(x: f64, xp: [f64; 2], fp: [f64; 2]) -> f64 {
    if x.is_nan() {
        return x;
    }
    if x > xp[1] {
        return fp[1];
    }
    if x < xp[0] {
        return fp[0];
    }
    if x >= xp[1] || xp[0] == x {
        return if x >= xp[1] { fp[1] } else { fp[0] };
    }
    let slope = (fp[1] - fp[0]) / (xp[1] - xp[0]);
    let r = slope * (x - xp[0]) + fp[0];
    if !r.is_nan() {
        return r;
    }
    let r = slope * (x - xp[1]) + fp[1];
    if r.is_nan() && fp[0] == fp[1] {
        fp[0]
    } else {
        r
    }
}

/// `np.add.reduce`: paarweise Summe über das ganze Feld (leer: 0.0).
fn np_sum(a: &[f64]) -> f64 {
    if a.is_empty() { 0.0 } else { pairwise(a) }
}

fn pairwise(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        a.iter().fold(-0.0, |s, x| s + x)
    } else if n <= 128 {
        let mut r: [f64; 8] = a[..8].try_into().unwrap_or([0.0; 8]);
        let mut i = 8;
        while i < n - n % 8 {
            for (j, rj) in r.iter_mut().enumerate() {
                *rj += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for x in &a[i..] {
            res += x;
        }
        res
    } else {
        let n2 = n / 2 - (n / 2) % 8;
        pairwise(&a[..n2]) + pairwise(&a[n2..])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formatierung_wie_python() {
        assert_eq!(fmt(0.125, 2), "0.12");
        assert_eq!(fmt(2.5, 0), "2");
        assert_eq!(fmt(-0.001, 2), "-0.00");
        assert_eq!(fmt(f64::NAN, 1), "nan");
    }

    #[test]
    fn sortierung_stabil_und_mit_nan() {
        assert_eq!(py_sort(&[3.0, 1.0, 2.0]), vec![1, 2, 0]);
        assert_eq!(py_sort(&[1.0, 1.0, 0.0]), vec![2, 0, 1]);
        assert_eq!(py_sort(&[2.0, f64::NAN, 1.0]), vec![0, 1, 2]);
    }

    #[test]
    fn peak_aus_gauss() {
        let t: Vec<f64> = (0..300).map(|i| i as f64 * 0.01).collect();
        let y: Vec<f64> = t
            .iter()
            .map(|x| 100.0 * (-0.5 * ((x - 1.5) / 0.05f64).powi(2)).exp() + 0.01 * (x * 37.0).sin())
            .collect();
        let p = find(json!(t), json!(y), None, None, None, None).unwrap_or_default();
        assert_eq!(p.len(), 1);
        assert!((attr(&p[0], "rt").unwrap_or(0.0) - 1.5).abs() < 0.011);
        assert_eq!(attr(&p[0], "pct").unwrap_or(0.0), 100.0);
    }

    #[test]
    fn leere_und_falsche_eingaben() {
        assert_eq!(main_peak(json!([])), Ok(None));
        assert_eq!(main_peak(json!({})), Ok(None));
        assert!(enantiomers(json!(null)).is_err());
        assert_eq!(noise(json!([1.0, 1.0, 1.0])), Ok(1e-12));
        assert!(noise(json!(0)).is_err());
        assert!(find(json!([]), json!([]), None, None, None, None,).is_err());
    }
}
