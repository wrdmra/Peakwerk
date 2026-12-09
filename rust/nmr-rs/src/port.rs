//! Rust-Port der reinen Rechenteile von `aprogram/nmr/core.py`: Lösungsmittelname, qNMR-Gehalt, Linien eines
//! Multipletts 1. Ordnung, Sättigungsverlust und Integral pro Proton. Alles mit Spectrum-Objekten bleibt Python.

#![forbid(unsafe_code)]

use aprogram_common::{div, median, num, py_sort, type_name};
use serde_json::{Value, json};

const SOLVENTS: [&str; 12] = [
    "cdcl3", "dmso", "cd3od", "acetone", "c6d6", "cd2cl2", "cd3cn", "d2o", "thf", "dioxane",
    "pyridine", "tfa",
];
const ALIASES: [(&str, &str); 12] = [
    ("chloroform", "cdcl3"),
    ("dmso-d6", "dmso"),
    ("dmsod6", "dmso"),
    ("meod", "cd3od"),
    ("methanol", "cd3od"),
    ("acetone-d6", "acetone"),
    ("acetoned6", "acetone"),
    ("thf-d8", "thf"),
    ("dioxane-d8", "dioxane"),
    ("pyr", "pyridine"),
    ("pyridine-d5", "pyridine"),
    ("dmf", "dmf"),
];

/// Port of `solvent_key` (`aprogram/nmr/core.py:118`).
pub fn solvent_key(name: Option<String>) -> Result<Option<String>, String> {
    let k = name
        .unwrap_or_default()
        .trim_matches(['<', '>', ' '])
        .to_lowercase();
    let k = ALIASES
        .iter()
        .find(|a| a.0 == k)
        .map_or(k.as_str(), |a| a.1)
        .to_string();
    Ok(SOLVENTS.contains(&k.as_str()).then_some(k))
}

/// Python `min(a, b, …)`: der erste Wert, den kein späterer mit `<` unterbietet.
fn py_min(v: &[f64]) -> f64 {
    v[1..].iter().fold(v[0], |m, &x| if x < m { x } else { m })
}

/// Port of `qnmr_content` (`aprogram/nmr/core.py:710`).
pub fn qnmr_content(
    i_a: f64,
    n_a: f64,
    mw_a: f64,
    w_a: f64,
    i_s: f64,
    n_s: f64,
    mw_s: f64,
    w_s: f64,
    p_s: f64,
) -> Result<f64, String> {
    if py_min(&[n_a, mw_a, w_a, n_s, mw_s, w_s]) <= 0.0 || i_s == 0.0 {
        return Err("ValueError: H-Zahlen, Molmassen, Einwaagen und das Standard-Integral müssen größer als 0 sein".into());
    }
    Ok(div(
        div(div(div(i_a, i_s)? * n_s, n_a)? * mw_a, mw_s)? * w_s,
        w_a,
    )? * p_s)
}

fn attr<'a>(m: &'a Value, name: &str) -> Result<&'a Value, String> {
    m.get("$object")
        .and(m.get("attrs"))
        .and_then(|a| a.get(name))
        .ok_or_else(|| {
            format!(
                "AttributeError: '{}' object has no attribute '{name}'",
                type_name(m)
            )
        })
}

/// `round(x, 6)` (Pythons korrekt gerundete Dezimalstellen).
fn round6(x: f64) -> f64 {
    if !x.is_finite() {
        return x;
    }
    format!("{x:.6}").parse().unwrap_or(x)
}

fn comb(n: u32, k: u32) -> f64 {
    (0..k).fold(1u64, |c, i| c * u64::from(n - i) / u64::from(i + 1)) as f64
}

/// Port of `stick_lines` (`aprogram/nmr/core.py:792`).
pub fn stick_lines(m: Value) -> Result<Vec<Value>, String> {
    let kind = attr(&m, "kind")?.as_str().unwrap_or_default().to_string();
    if kind == "s" {
        return Ok(vec![json!({"$tuple": [0.0, 1.0]})]);
    }
    let mut names: Vec<&str> = vec![];
    let mut rest = kind.as_str();
    while !rest.is_empty() {
        match ["sext", "sept", "oct", "non", "d", "t", "q", "p"]
            .into_iter()
            .find(|n| rest.starts_with(n))
        {
            Some(n) => {
                names.push(n);
                rest = &rest[n.len()..];
            }
            None => rest = &rest[rest.chars().next().map_or(1, char::len_utf8)..],
        }
    }
    let js: Vec<f64> = match attr(&m, "js")? {
        Value::Array(a) => a
            .iter()
            .map(|v| aprogram_common::float_of(v).unwrap_or(f64::NAN))
            .collect(),
        v => {
            return Err(format!(
                "TypeError: object of type '{}' has no len()",
                type_name(v)
            ));
        }
    };
    if kind == "m" || names.concat() != kind || names.len() != js.len() {
        return Ok(vec![]);
    }
    let mut lines: Vec<(f64, f64)> = vec![(0.0, 1.0)];
    for (name, j) in names.iter().zip(&js) {
        let n: u32 = match *name {
            "d" => 1,
            "t" => 2,
            "q" => 3,
            "p" => 4,
            "sext" => 5,
            "sept" => 6,
            "oct" => 7,
            _ => 8,
        };
        let mut new: Vec<(f64, f64)> = vec![];
        for &(x, h) in &lines {
            for k in 0..=n {
                let pos = round6(x + (f64::from(k) - f64::from(n) / 2.0) * j);
                let add = h * comb(n, k) / f64::from(1u32 << n);
                match new.iter_mut().find(|e| e.0 == pos) {
                    Some(e) => e.1 += add,
                    None => new.push((pos, add)),
                }
            }
        }
        lines = new;
    }
    let order = py_sort(&lines.iter().map(|l| l.0).collect::<Vec<_>>());
    Ok(order
        .into_iter()
        .map(|k| json!({"$tuple": [num(lines[k].0), num(lines[k].1)]}))
        .collect())
}

/// `math.exp` mit Pythons OverflowError.
fn exp(x: f64) -> Result<f64, String> {
    let e = x.exp();
    if e.is_infinite() && x.is_finite() {
        Err("OverflowError: math range error".into())
    } else {
        Ok(e)
    }
}

/// Zahl für `-tr / t1`; None ergibt Pythons TypeError.
fn ratio(tr: &Value, t1: &Value) -> Result<f64, String> {
    let (Some(a), Some(b)) = (aprogram_common::float_of(tr), aprogram_common::float_of(t1)) else {
        return Err(format!(
            "TypeError: unsupported operand type(s) for /: '{}' and '{}'",
            type_name(tr),
            type_name(t1)
        ));
    };
    div(-a, b)
}

/// Port of `saturation_loss` (`aprogram/nmr/core.py:1049`).
pub fn saturation_loss(
    flip_deg: f64,
    tr: Value,
    t1_slow: Option<Value>,
    t1_fast: Option<Value>,
) -> Result<f64, String> {
    let (t1_slow, t1_fast) = (t1_slow.unwrap_or(json!(3.0)), t1_fast.unwrap_or(json!(1.0)));
    let a = flip_deg.to_radians();
    if a.is_infinite() {
        return Err(format!(
            "ValueError: expected a finite input, got {}",
            if a > 0.0 { "inf" } else { "-inf" }
        ));
    }
    let c = a.cos();
    let s = |t1: &Value| -> Result<f64, String> {
        let e = exp(ratio(&tr, t1)?)?;
        div(1.0 - e, 1.0 - c * e)
    };
    Ok(1.0 - div(s(&t1_slow)?, s(&t1_fast)?)?)
}

/// Python-Summe von floats (Neumaier wie CPython).
fn py_sum(a: impl IntoIterator<Item = f64>) -> f64 {
    let (mut s, mut c) = (0.0f64, 0.0f64);
    for x in a {
        let t = s + x;
        c += if s.abs() >= x.abs() {
            (s - t) + x
        } else {
            (x - t) + s
        };
        s = t;
    }
    if c != 0.0 && c.is_finite() { s + c } else { s }
}

/// `round(x)` als ganze Zahl (half-even), mit Pythons Fehlern für NaN und unendlich.
fn round_int(x: f64) -> Result<f64, String> {
    if x.is_nan() {
        return Err("ValueError: cannot convert float NaN to integer".into());
    }
    if x.is_infinite() {
        return Err("OverflowError: cannot convert float infinity to integer".into());
    }
    Ok(x.round_ties_even())
}

/// `hash(x)` eines endlichen oder unendlichen floats wie CPython.
fn py_hash(v: f64) -> i64 {
    const BITS: u32 = 61;
    const MODULUS: u64 = (1 << BITS) - 1;
    if v.is_infinite() {
        return if v > 0.0 { 314_159 } else { -314_159 };
    }
    let (mut m, mut e) = frexp(v);
    let sign: i64 = if m < 0.0 {
        m = -m;
        -1
    } else {
        1
    };
    let mut x: u64 = 0;
    while m != 0.0 {
        x = ((x << 28) & MODULUS) | x >> (BITS - 28);
        m *= 268_435_456.0;
        e -= 28;
        let y = m as u64;
        m -= y as f64;
        x += y;
        if x >= MODULUS {
            x -= MODULUS;
        }
    }
    let e = if e >= 0 {
        e % 61
    } else {
        61 - 1 - ((-1 - e) % 61)
    } as u32;
    x = ((x << e) & MODULUS) | x >> (BITS - e);
    let h = (x as i64).wrapping_mul(sign);
    if h == -1 { -2 } else { h }
}

fn frexp(v: f64) -> (f64, i32) {
    if v == 0.0 {
        return (v, 0);
    }
    let bits = v.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32;
    if exp == 0 {
        let (m, e) = frexp(v * 2f64.powi(54));
        return (m, e - 54);
    }
    (
        f64::from_bits((bits & !(0x7ff << 52)) | (1022 << 52)),
        exp - 1022,
    )
}

/// Pythons set von floats mit seiner Reihenfolge beim Durchlaufen (Hash-Tabelle wie CPython).
struct PySet {
    table: Vec<Option<(f64, i64)>>,
    fill: usize,
}

impl PySet {
    fn new() -> Self {
        PySet {
            table: vec![None; 8],
            fill: 0,
        }
    }

    fn slot(&self, h: i64, x: Option<f64>) -> Option<usize> {
        let mask = self.table.len() - 1;
        let mut perturb = h as u64;
        let mut i = (h as u64 as usize) & mask;
        loop {
            let probes = if i + 9 <= mask { 9 } else { 0 };
            for (j, e) in self.table.iter().enumerate().skip(i).take(probes + 1) {
                match *e {
                    None => return Some(j),
                    Some((y, hy)) if hy == h && x.is_some_and(|x| x == y) => return None,
                    _ => {}
                }
            }
            perturb >>= 5;
            i = (i
                .wrapping_mul(5)
                .wrapping_add(1)
                .wrapping_add(perturb as usize))
                & mask;
        }
    }

    fn resize(&mut self, minused: usize) {
        let mut size = 8;
        while size <= minused {
            size <<= 1;
        }
        let old = std::mem::replace(&mut self.table, vec![None; size]);
        for (x, h) in old.into_iter().flatten() {
            if let Some(j) = self.slot(h, None) {
                self.table[j] = Some((x, h));
            }
        }
    }

    fn add(&mut self, x: f64) {
        let h = py_hash(x);
        if let Some(j) = self.slot(h, Some(x)) {
            self.table[j] = Some((x, h));
            self.fill += 1;
            let mask = self.table.len() - 1;
            if self.fill * 5 >= mask * 3 {
                let used = self.fill;
                self.resize(if used > 50_000 { used * 2 } else { used * 4 });
            }
        }
    }

    /// `self | other`: Kopie von self, dann die Werte von other in dessen Reihenfolge.
    fn union(&self, other: &PySet) -> PySet {
        let mut out = PySet {
            table: self.table.clone(),
            fill: self.fill,
        };
        if (out.fill + other.fill) * 5 >= (out.table.len() - 1) * 3 {
            out.resize((out.fill + other.fill) * 2);
        }
        for x in other.iter() {
            out.add(x);
        }
        out
    }

    fn iter(&self) -> impl Iterator<Item = f64> + '_ {
        self.table.iter().flatten().map(|e| e.0)
    }
}

/// `min(s, key=f)`: der erste Wert, dessen Schlüssel kein späterer mit `<` unterbietet.
fn min_by(s: &PySet, f: impl Fn(f64) -> Result<f64, String>) -> Result<f64, String> {
    let mut best: Option<(f64, f64)> = None;
    for u in s.iter() {
        let k = f(u)?;
        if best.is_none_or(|b| k < b.1) {
            best = Some((u, k));
        }
    }
    Ok(best.map_or(f64::NAN, |b| b.0))
}

/// Port of `proton_unit` (`aprogram/nmr/core.py:1078`).
pub fn proton_unit(integrals: Vec<f64>, total_h: Option<i64>) -> Result<f64, String> {
    let ints: Vec<f64> = integrals.into_iter().filter(|&i| i > 0.0).collect();
    if ints.is_empty() {
        return Ok(1.0);
    }
    let total = py_sum(ints.iter().copied());
    if let Some(th) = total_h.filter(|&t| t != 0) {
        let md = 0.25 * median(&ints);
        let main: Vec<f64> = ints.iter().copied().filter(|&i| i >= md).collect();
        let tot = py_sum(main.iter().copied());
        let thf = th as f64;
        let fit = |u: f64| -> Result<f64, String> {
            let mut err = vec![];
            let mut n = 0.0;
            for &i in &main {
                let q = div(i, u)?;
                err.push(i * (q - round_int(q)?).abs());
            }
            for &i in &main {
                n += round_int(div(i, u)?)?;
            }
            Ok(div(py_sum(err), tot)? + (n - thf).abs() / thf)
        };
        let mut a = PySet::new();
        a.add(div(tot, thf)?);
        let mut b = PySet::new();
        for &i in &main {
            for k in 1..7 {
                b.add(i / f64::from(k));
            }
        }
        return min_by(&a.union(&b), fit);
    }
    let score = |u: f64| -> Result<f64, String> {
        let kept: Vec<f64> = ints.iter().copied().filter(|&i| i >= 0.5 * u).collect();
        let mut err = vec![];
        for &i in &kept {
            let q = div(i, u)?;
            err.push(i * (q - round_int(q)?).abs());
        }
        let sk = py_sum(kept.iter().copied());
        Ok(div(py_sum(err), total)? + div(4.0 * (total - sk), total)? + div(0.01 * sk, u)?)
    };
    let mut s = PySet::new();
    for &i in &ints {
        for k in 1..4 {
            s.add(i / f64::from(k));
        }
    }
    min_by(&s, score)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bausteine() {
        assert_eq!(py_hash(1.5), 1_152_921_504_606_846_977);
        assert_eq!(py_hash(2.0), 2);
        assert_eq!(py_hash(-1.0), -2);
        assert_eq!(
            solvent_key(Some("<DMSO-d6>".into())).unwrap_or_default(),
            Some("dmso".into())
        );
        assert_eq!(
            stick_lines(json!({"$object": "Multiplet", "attrs": {"kind": "t", "js": [7.0]}}))
                .unwrap_or_default()
                .len(),
            3
        );
        assert!((proton_unit(vec![2.0, 3.0, 1.0], None).unwrap_or_default() - 1.0).abs() < 1e-12);
    }
}
