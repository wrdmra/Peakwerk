//! Gemeinsame Bausteine der Rust-Ports von aprogram (ADR-009): Python-Verhalten (Wahrheitswert, Iteration,
//! Formatierung, Sortierung) und nachgebaute numpy/scipy-Funktionen mit gleicher Rechenreihenfolge.

#![forbid(unsafe_code)]

use serde_json::{Value, json};

/// `np.asarray(v, dtype=float)`: ein Wert (0-dimensional) oder eine Liste.
pub enum Arr {
    Scalar,
    List(Vec<f64>),
}

pub fn as_float(v: &Value) -> Result<f64, String> {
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

pub fn as_array(v: &Value) -> Result<Arr, String> {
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
pub fn operand(v: &Value, op: &str) -> Result<f64, String> {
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

pub fn div(a: f64, b: f64) -> Result<f64, String> {
    if b == 0.0 {
        Err("ZeroDivisionError: division by zero".into())
    } else {
        Ok(a / b)
    }
}

/// Python-Name des Typs, wie ihn Fehlermeldungen nennen.
pub fn type_name(v: &Value) -> String {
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
pub fn py_str(v: &Value) -> String {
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

pub fn float_of(v: &Value) -> Option<f64> {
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

pub fn truthy(v: &Value) -> bool {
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
pub fn iterate(v: &Value) -> Result<Vec<Value>, String> {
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

pub fn not_iterable(v: &Value) -> String {
    format!("TypeError: '{}' object is not iterable", type_name(v))
}

pub fn num(x: f64) -> Value {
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

/// `str.strip()`: Pythons Leerraum umfasst auch die Trennzeichen U+001C bis U+001F.
pub fn py_strip(s: &str) -> &str {
    s.trim_matches(|c: char| c.is_whitespace() || ('\x1c'..='\x1f').contains(&c))
}

/// `f"{x:.{prec}f}"`.
pub fn fmt(x: f64, prec: usize) -> String {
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
pub fn py_sort(keys: &[f64]) -> Vec<usize> {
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

pub fn median(d: &[f64]) -> f64 {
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
pub fn percentile10(y: &[f64]) -> f64 {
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
pub fn local_maxima(x: &[f64]) -> Vec<usize> {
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
pub fn prominence(x: &[f64], peak: usize) -> (f64, usize, usize) {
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
pub fn width_half(x: &[f64], peak: usize) -> (f64, f64) {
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
pub fn argmin(v: &[f64]) -> usize {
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

/// `np.add.reduce`: paarweise Summe über das ganze Feld (leer: 0.0).
pub fn np_sum(a: &[f64]) -> f64 {
    if a.is_empty() { 0.0 } else { pairwise(a) }
}

pub fn pairwise(a: &[f64]) -> f64 {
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

/// `np.interp(x, xp, fp, left, right)` für einen Wert (numpys Suche und NaN-Rückfall).
pub fn interp_at(x: f64, xp: &[f64], fp: &[f64], left: f64, right: f64) -> Result<f64, String> {
    if xp.is_empty() {
        return Err("ValueError: array of sample points is empty".into());
    }
    if xp.len() != fp.len() {
        return Err("ValueError: fp and xp are not of the same length.".into());
    }
    let n = xp.len();
    if x.is_nan() {
        return Ok(x);
    }
    if n == 1 {
        return Ok(if x < xp[0] {
            left
        } else if x > xp[0] {
            right
        } else {
            fp[0]
        });
    }
    if x > xp[n - 1] {
        return Ok(right);
    }
    if x < xp[0] {
        return Ok(left);
    }
    let j = xp.partition_point(|&v| v <= x).saturating_sub(1);
    if j == n - 1 || xp[j] == x {
        return Ok(fp[j]);
    }
    let slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
    let r = slope * (x - xp[j]) + fp[j];
    if !r.is_nan() {
        return Ok(r);
    }
    let r = slope * (x - xp[j + 1]) + fp[j + 1];
    Ok(if r.is_nan() && fp[j] == fp[j + 1] {
        fp[j]
    } else {
        r
    })
}

/// scipy `find_peaks(x, height=height, prominence=prominence)`: Indizes der Maxima, die beide Grenzen erreichen.
pub fn find_peaks(x: &[f64], height: Option<f64>, prominence_min: f64) -> Vec<usize> {
    local_maxima(x)
        .into_iter()
        .filter(|&p| height.is_none_or(|h| h <= x[p]))
        .filter(|&p| prominence_min <= prominence(x, p).0)
        .collect()
}

/// `{"$object": name, "attrs": {...}}`, wie die Bindings eine Datenklasse übergeben.
pub fn object(name: &str, attrs: &[(&str, Value)]) -> Value {
    let attrs: serde_json::Map<String, Value> = attrs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect();
    json!({"$object": name, "attrs": attrs})
}

/// `obj.<name>` als Zahl.
pub fn attr_f(p: &Value, name: &str) -> Result<f64, String> {
    let missing = || {
        format!(
            "AttributeError: '{}' object has no attribute '{name}'",
            type_name(p)
        )
    };
    let v = p
        .get("$object")
        .and(p.get("attrs"))
        .and_then(|a| a.get(name))
        .ok_or_else(missing)?;
    float_of(v).ok_or_else(|| format!("TypeError: '{name}' is not a number"))
}

/// `x, y = np.asarray(...)`, `m = x >= lo`, `x[m], y[m]` mit numpys Fehlern; None bei 0-dimensionalem x.
/// Ausgewählte Punkte (x, y).
pub type Points = (Vec<f64>, Vec<f64>);

pub fn masked(x: &Value, y: &Value, lo: &Value) -> Result<Option<Points>, String> {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interp_wie_numpy() {
        let (xp, fp) = ([1.0, 2.0, 4.0], [10.0, 20.0, 0.0]);
        assert_eq!(interp_at(3.0, &xp, &fp, f64::NAN, f64::NAN), Ok(10.0));
        assert_eq!(interp_at(4.0, &xp, &fp, f64::NAN, f64::NAN), Ok(0.0));
        assert!(interp_at(5.0, &xp, &fp, f64::NAN, f64::NAN).is_ok_and(f64::is_nan));
    }

    #[test]
    fn python_formatierung_und_sortierung() {
        assert_eq!(fmt(0.125, 2), "0.12");
        assert_eq!(py_sort(&[2.0, f64::NAN, 1.0]), vec![0, 1, 2]);
        assert!(!truthy(&json!({})) && truthy(&json!({"$object": "Band", "attrs": {}})));
    }
}
pub mod smiles;
