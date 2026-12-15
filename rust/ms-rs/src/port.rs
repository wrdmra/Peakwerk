//! Rust-Port von `peakwerk/ms/core.py`: exakte Masse, Addukte, Isotopenmuster, Summenformelsuche,
//! Elementaranalyse und Peaksuche. Formeln sind Python-Dicts (`serde_json::Map`, Reihenfolge wie eingefügt);
//! Python-Zahlen (int/float), `dict()`, `sum()` (Neumaier) und `round()` sind unten nachgebaut.

#![forbid(unsafe_code)]

use peakwerk_common::{
    Arr, as_array, float_of, fmt, iterate, median, np_sum, num, py_strip, truthy, type_name,
};
use serde_json::{Map, Value, json};

const ELECTRON: f64 = 0.000548579909;
const EA_TOL: f64 = 0.4;
const EA_ELEMENTS: [&str; 4] = ["C", "H", "N", "S"];

/// Isotope (Masse, Häufigkeit) und Wertigkeit, wie `ISOTOPES` und `VALENCE` im Original.
/// (Element, Isotope (Masse, Häufigkeit), Wertigkeit).
type Isotope = (&'static str, &'static [(f64, f64)], i128);
/// (Name, Formeländerung, Ladung).
type Adduct = (&'static str, &'static [(&'static str, i128)], i128);

const ISOTOPES: [Isotope; 13] = [
    (
        "H",
        &[(1.00782503207, 0.999885), (2.0141017778, 0.000115)],
        1,
    ),
    ("C", &[(12.0, 0.9893), (13.0033548378, 0.0107)], 4),
    (
        "N",
        &[(14.0030740048, 0.99636), (15.0001088982, 0.00364)],
        3,
    ),
    (
        "O",
        &[
            (15.99491461956, 0.99757),
            (16.99913170, 0.00038),
            (17.9991610, 0.00205),
        ],
        2,
    ),
    ("F", &[(18.99840322, 1.0)], 1),
    ("Na", &[(22.9897692809, 1.0)], 1),
    (
        "Si",
        &[
            (27.9769265325, 0.92223),
            (28.976494700, 0.04685),
            (29.97377017, 0.03092),
        ],
        4,
    ),
    ("P", &[(30.97376163, 1.0)], 3),
    (
        "S",
        &[
            (31.97207100, 0.9499),
            (32.97145876, 0.0075),
            (33.96786690, 0.0425),
            (35.96708076, 0.0001),
        ],
        2,
    ),
    ("Cl", &[(34.96885268, 0.7576), (36.96590259, 0.2424)], 1),
    ("K", &[(38.96370668, 0.932581), (40.96182576, 0.067302)], 1),
    ("Br", &[(78.9183371, 0.5069), (80.9162906, 0.4931)], 1),
    ("I", &[(126.904473, 1.0)], 1),
];

const ADDUCTS: [Adduct; 9] = [
    ("[M+H]+", &[("H", 1)], 1),
    ("[M+Na]+", &[("Na", 1)], 1),
    ("[M+K]+", &[("K", 1)], 1),
    ("[M+NH4]+", &[("N", 1), ("H", 4)], 1),
    ("[M]+", &[], 1),
    ("[M+2H]2+", &[("H", 2)], 2),
    ("[M-H]-", &[("H", -1)], -1),
    ("[M+Cl]-", &[("Cl", 1)], -1),
    ("[M]-", &[], -1),
];

// ------------------------------------------------------------------ Python-Bausteine

/// Python-Zahl: int (bool zählt mit) oder float.
#[derive(Clone, Copy, Debug, PartialEq)]
enum N {
    I(i128),
    F(f64),
}

impl N {
    fn f(self) -> f64 {
        match self {
            N::I(i) => i as f64,
            N::F(x) => x,
        }
    }
    fn val(self) -> Value {
        match self {
            N::I(i) => {
                i64::try_from(i).map_or_else(|_| json!({"$int": i.to_string()}), |i| json!(i))
            }
            N::F(x) => num(x),
        }
    }
}

fn num_of(v: &Value) -> Option<N> {
    match v {
        Value::Bool(b) => Some(N::I(i128::from(*b))),
        Value::Number(n) if !n.is_f64() => n
            .as_i64()
            .map(i128::from)
            .or(n.as_u64().map(i128::from))
            .map(N::I),
        Value::Object(o) if o.contains_key("$int") => o["$int"].as_str()?.parse().ok().map(N::I),
        _ => float_of(v).map(N::F),
    }
}

fn type_err(op: &str, a: &Value) -> String {
    format!(
        "TypeError: unsupported operand type(s) for {op}: '{}'",
        type_name(a)
    )
}

fn need(v: &Value, op: &str) -> Result<N, String> {
    num_of(v).ok_or_else(|| type_err(op, v))
}

fn add(a: N, b: N) -> Result<N, String> {
    match (a, b) {
        (N::I(x), N::I(y)) => x.checked_add(y).map(N::I).ok_or_else(big),
        _ => Ok(N::F(a.f() + b.f())),
    }
}

fn sub(a: N, b: N) -> Result<N, String> {
    match (a, b) {
        (N::I(x), N::I(y)) => x.checked_sub(y).map(N::I).ok_or_else(big),
        _ => Ok(N::F(a.f() - b.f())),
    }
}

fn mul(a: N, b: N) -> Result<N, String> {
    match (a, b) {
        (N::I(x), N::I(y)) => x.checked_mul(y).map(N::I).ok_or_else(big),
        _ => Ok(N::F(a.f() * b.f())),
    }
}

/// `a / b` (wahre Division).
fn div(a: N, b: N) -> Result<f64, String> {
    if b.f() == 0.0 {
        return Err("ZeroDivisionError: division by zero".into());
    }
    Ok(a.f() / b.f())
}

fn big() -> String {
    // shortcut: Python-ints sind unbegrenzt, hier i128; nachrüsten, falls Formeln solche Zahlen je erreichen
    "OverflowError: int too large".into()
}

/// `sum(items)`: ints exakt, ab dem ersten float Neumaier-Summe wie CPython ≥ 3.12.
fn py_sum(items: impl IntoIterator<Item = N>) -> Result<N, String> {
    let mut acc = N::I(0);
    let mut c = 0.0;
    for x in items {
        acc = match (acc, x) {
            (N::I(_), _) => add(acc, x)?,
            (N::F(f), N::F(x)) => {
                let t = f + x;
                if f.abs() >= x.abs() {
                    c += (f - t) + x;
                } else {
                    c += (x - t) + f;
                }
                N::F(t)
            }
            (N::F(f), N::I(i)) => N::F(f + i as f64),
        };
    }
    Ok(match acc {
        N::F(f) if c != 0.0 && c.is_finite() => N::F(f + c),
        _ => acc,
    })
}

/// `round(x)` auf eine ganze Zahl (Banker's Rounding).
fn py_round(x: f64) -> Result<f64, String> {
    if x.is_nan() {
        return Err("ValueError: cannot convert float NaN to integer".into());
    }
    if x.is_infinite() {
        return Err("OverflowError: cannot convert float infinity to integer".into());
    }
    Ok(x.round_ties_even() + 0.0)
}

/// `repr(float)`.
fn float_repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return (if x > 0.0 { "inf" } else { "-inf" }).into();
    }
    let e = format!("{x:e}");
    let (mant, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    if (-4..16).contains(&exp) {
        let s = format!("{x}");
        if s.contains('.') { s } else { s + ".0" }
    } else {
        format!(
            "{mant}e{}{:02}",
            if exp < 0 { '-' } else { '+' },
            exp.unsigned_abs()
        )
    }
}

fn str_repr(s: &str) -> String {
    if s.contains('\'') && !s.contains('"') {
        format!("\"{s}\"")
    } else {
        format!("'{}'", s.replace('\\', "\\\\").replace('\'', "\\'"))
    }
}

fn repr(v: &Value) -> String {
    match v {
        Value::String(s) => str_repr(s),
        _ => py_str(v),
    }
}

/// `str(v)`.
fn py_str(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        Value::Null => "None".into(),
        Value::Bool(b) => (if *b { "True" } else { "False" }).into(),
        Value::Array(a) => format!("[{}]", a.iter().map(repr).collect::<Vec<_>>().join(", ")),
        Value::Object(o) => match (o.get("$tuple"), num_of(v)) {
            (Some(Value::Array(a)), _) if a.len() == 1 => format!("({},)", repr(&a[0])),
            (Some(Value::Array(a)), _) => {
                format!("({})", a.iter().map(repr).collect::<Vec<_>>().join(", "))
            }
            (_, Some(N::I(i))) => i.to_string(),
            (_, Some(N::F(x))) => float_repr(x),
            _ => format!(
                "{{{}}}",
                o.iter()
                    .map(|(k, x)| format!("{}: {}", str_repr(k), repr(x)))
                    .collect::<Vec<_>>()
                    .join(", ")
            ),
        },
        Value::Number(_) => match num_of(v) {
            Some(N::I(i)) => i.to_string(),
            Some(N::F(x)) => float_repr(x),
            None => v.to_string(),
        },
    }
}

/// `f"{v:.{prec}f}"`.
fn fmt_f(v: &Value, prec: usize) -> Result<String, String> {
    match (v, num_of(v)) {
        (_, Some(n)) => Ok(fmt(n.f(), prec)),
        (Value::String(_), _) => {
            Err("ValueError: Unknown format code 'f' for object of type 'str'".into())
        }
        _ => Err(format!(
            "TypeError: unsupported format string passed to {}.__format__",
            type_name(v)
        )),
    }
}

/// `f"{x:+.1f}"`.
fn fmt_signed(x: f64) -> String {
    let s = fmt(x, 1);
    if s.starts_with('-') {
        s
    } else {
        format!("+{s}")
    }
}

fn is_dict(v: &Value) -> bool {
    matches!(v, Value::Object(o) if !["$tuple", "$object", "$num", "$float", "$int", "$set", "$bytes"]
        .iter().any(|k| o.contains_key(*k)))
}

/// `f.items()`.
fn items(f: &Value) -> Result<&Map<String, Value>, String> {
    match f {
        Value::Object(o) if is_dict(f) => Ok(o),
        _ => Err(format!(
            "AttributeError: '{}' object has no attribute 'items'",
            type_name(f)
        )),
    }
}

/// `dict(f)`: Dict kopieren oder aus Paaren bauen.
fn to_dict(f: &Value) -> Result<Map<String, Value>, String> {
    if is_dict(f) {
        return items(f).cloned();
    }
    let iterable = match f {
        Value::String(_) | Value::Array(_) => true,
        Value::Object(o) => o.contains_key("$tuple") || o.contains_key("$set"),
        _ => false,
    };
    if !iterable {
        return Err(format!(
            "TypeError: '{}' object is not iterable",
            type_name(f)
        ));
    }
    let mut out = Map::new();
    for (i, e) in iterate(f)?.iter().enumerate() {
        let pair = match e {
            Value::String(_) | Value::Array(_) => iterate(e)?,
            Value::Object(o) if o.contains_key("$tuple") || is_dict(e) => iterate(e)?,
            _ => {
                return Err(format!(
                    "TypeError: cannot convert dictionary update sequence element #{i} to a sequence"
                ));
            }
        };
        if pair.len() != 2 {
            return Err(format!(
                "ValueError: dictionary update sequence element #{i} has length {}; 2 is required",
                pair.len()
            ));
        }
        let Value::String(k) = &pair[0] else {
            // shortcut: Dict-Schlüssel außer Text gehen nicht durch JSON; nachrüsten, falls ein Aufrufer sie nutzt
            return Err("TypeError: Schlüssel muss Text sein".into());
        };
        out.insert(k.clone(), pair[1].clone());
    }
    Ok(out)
}

fn iso(el: &str) -> Result<&'static Isotope, String> {
    ISOTOPES
        .iter()
        .find(|i| i.0 == el)
        .ok_or_else(|| format!("KeyError: {}", str_repr(el)))
}

/// Mittlere Atommasse: `sum(m * p) / sum(p)` mit Pythons `sum`.
fn avg_parts(el: &str) -> Result<(f64, f64), String> {
    let i = iso(el)?;
    let s1 = py_sum(i.1.iter().map(|(m, p)| N::F(m * p)))?.f();
    let s2 = py_sum(i.1.iter().map(|(_, p)| N::F(*p)))?.f();
    Ok((s1, s2))
}

fn mul_f(k: &Value, x: f64) -> Result<f64, String> {
    Ok(need(k, "*")?.f() * x)
}

/// `{el: k * avg(el)}` wie in `average_mass` und `composition`.
fn weights(f: &Value) -> Result<Vec<(String, f64)>, String> {
    items(f)?
        .iter()
        .map(|(el, k)| {
            let (s1, s2) = avg_parts(el)?;
            Ok((el.clone(), mul_f(k, s1)? / s2))
        })
        .collect()
}

/// Unicode-Ziffern (`\d` in Python) und ihr Wert.
fn digit(c: char) -> Option<u32> {
    // shortcut: Tabelle der Unicode-Ziffernblöcke (Nd, je 10 Zeichen ab der Null), Stand Unicode 15
    const ZEROS: [u32; 68] = [
        0x30, 0x660, 0x6F0, 0x7C0, 0x966, 0x9E6, 0xA66, 0xAE6, 0xB66, 0xBE6, 0xC66, 0xCE6, 0xD66,
        0xDE6, 0xE50, 0xED0, 0xF20, 0x1040, 0x1090, 0x17E0, 0x1810, 0x1946, 0x19D0, 0x1A80, 0x1A90,
        0x1B50, 0x1BB0, 0x1C40, 0x1C50, 0xA620, 0xA8D0, 0xA900, 0xA9D0, 0xA9F0, 0xAA50, 0xABF0,
        0xFF10, 0x104A0, 0x10D30, 0x11066, 0x110F0, 0x11136, 0x111D0, 0x112F0, 0x11450, 0x114D0,
        0x11650, 0x116C0, 0x11730, 0x118E0, 0x11950, 0x11C50, 0x11D50, 0x11DA0, 0x11F50, 0x16A60,
        0x16AC0, 0x16B50, 0x1D7CE, 0x1D7D8, 0x1D7E2, 0x1D7EC, 0x1D7F6, 0x1E140, 0x1E2F0, 0x1E4F0,
        0x1E950, 0x1FBF0,
    ];
    let c = c as u32;
    ZEROS
        .iter()
        .find(|&&z| (z..z + 10).contains(&c))
        .map(|z| c - z)
}

fn ascii_digits(s: &str) -> String {
    s.chars()
        .map(|c| digit(c).map_or(c, |d| char::from(b'0' + d as u8)))
        .collect()
}

fn py_isspace(c: char) -> bool {
    c.is_whitespace() || ('\x1c'..='\x1f').contains(&c)
}

fn get_str<'a>(v: &'a Value, method: &str) -> Result<&'a str, String> {
    v.as_str().ok_or_else(|| {
        format!(
            "AttributeError: '{}' object has no attribute '{method}'",
            type_name(v)
        )
    })
}

// ------------------------------------------------------------------ Formeln und Massen

/// Port of `parse_formula` (`peakwerk/ms/core.py:41`).
pub fn parse_formula(text: Value) -> Result<Value, String> {
    let s: Vec<char> = get_str(&text, "replace")?
        .replace(' ', "")
        .chars()
        .collect();
    let bad = || format!("ValueError: Summenformel nicht lesbar: {}", repr(&text));
    let mut n = Map::new();
    let mut pos = 0;
    while pos < s.len() {
        if !s[pos].is_ascii_uppercase() {
            return Err(bad());
        }
        let mut end = pos + 1;
        if end < s.len() && s[end].is_ascii_lowercase() {
            end += 1;
        }
        let el: String = s[pos..end].iter().collect();
        let mut k: i128 = 0;
        let start = end;
        while end < s.len()
            && let Some(d) = digit(s[end])
        {
            k = k
                .checked_mul(10)
                .and_then(|k| k.checked_add(i128::from(d)))
                .ok_or_else(big)?;
            end += 1;
        }
        if iso(&el).is_err() {
            return Err(bad());
        }
        let k = if end == start { 1 } else { k };
        let old = n.get(&el).and_then(num_of).unwrap_or(N::I(0));
        n.insert(el, add(old, N::I(k))?.val());
        pos = end;
    }
    if n.is_empty() {
        return Err(bad());
    }
    Ok(Value::Object(n))
}

/// `f[k]` für Dict oder Liste.
fn index(f: &Value, k: &Value) -> Result<Value, String> {
    if is_dict(f) {
        let Value::String(k) = k else {
            return Err(format!("KeyError: {}", repr(k)));
        };
        return f
            .get(k)
            .cloned()
            .ok_or_else(|| format!("KeyError: {}", str_repr(k)));
    }
    let list = match f {
        Value::Array(a) => a,
        Value::Object(o) if o.contains_key("$tuple") => {
            o["$tuple"].as_array().ok_or("TypeError")?
        }
        _ => {
            return Err(format!(
                "TypeError: '{}' object is not subscriptable",
                type_name(f)
            ));
        }
    };
    match num_of(k) {
        Some(N::I(i)) => {
            let n = list.len() as i128;
            let j = if i < 0 { i + n } else { i };
            if (0..n).contains(&j) {
                Ok(list[j as usize].clone())
            } else {
                Err("IndexError: list index out of range".into())
            }
        }
        _ => Err(format!(
            "TypeError: list indices must be integers or slices, not {}",
            type_name(k)
        )),
    }
}

/// Port of `hill` (`peakwerk/ms/core.py:56`).
pub fn hill(f: Value) -> Result<String, String> {
    let all = if is_dict(&f) {
        items(&f)?
            .keys()
            .map(|k| Value::String(k.clone()))
            .collect()
    } else {
        iterate(&f)?
    };
    let mut keys = vec![];
    for k in all {
        if truthy(&index(&f, &k)?) {
            keys.push(k);
        }
    }
    let (c, h) = (json!("C"), json!("H"));
    let has_c = keys.contains(&c);
    let mut rest: Vec<Value> = keys
        .iter()
        .filter(|k| !(*k == &c || *k == &h) || !has_c)
        .cloned()
        .collect();
    if rest.iter().all(Value::is_string) {
        rest.sort_by(|a, b| a.as_str().cmp(&b.as_str()));
    } else if rest.iter().all(|k| num_of(k).is_some() && !k.is_string()) {
        rest.sort_by(|a, b| {
            num_of(a)
                .map(N::f)
                .partial_cmp(&num_of(b).map(N::f))
                .unwrap_or(std::cmp::Ordering::Equal)
        });
    } else {
        return Err("TypeError: '<' not supported between instances of 'str' and 'int'".into());
    }
    let mut order = if has_c { vec![c, h] } else { vec![] };
    order.extend(rest);
    let mut out = String::new();
    for k in &order {
        if !is_dict(&f) && !order.is_empty() {
            return Err(format!(
                "AttributeError: '{}' object has no attribute 'get'",
                type_name(&f)
            ));
        }
        let Some(v) = k.as_str().and_then(|k| f.get(k)) else {
            continue;
        };
        if !truthy(v) {
            continue;
        }
        let one = num_of(v).is_some_and(|n| n.f() == 1.0) && !v.is_string();
        out += &py_str(k);
        if !one {
            out += &py_str(v);
        }
    }
    Ok(out)
}

fn mass_of(f: &Value) -> Result<N, String> {
    let terms = items(f)?
        .iter()
        .map(|(el, k)| Ok(N::F(mul_f(k, iso(el)?.1[0].0)?)))
        .collect::<Result<Vec<_>, String>>()?;
    py_sum(terms)
}

/// Port of `mass` (`peakwerk/ms/core.py:62`).
pub fn mass(f: Value) -> Result<Value, String> {
    mass_of(&f).map(N::val)
}

/// Port of `average_mass` (`peakwerk/ms/core.py:66`).
pub fn average_mass(f: Value) -> Result<Value, String> {
    py_sum(weights(&f)?.into_iter().map(|w| N::F(w.1))).map(N::val)
}

fn dbe_of(f: &Value) -> Result<f64, String> {
    let terms = items(f)?
        .iter()
        .map(|(el, k)| {
            let v = N::I(iso(el)?.2 - 2);
            mul(need(k, "*")?, v)
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(1.0 + div(py_sum(terms)?, N::I(2))?)
}

/// Port of `dbe` (`peakwerk/ms/core.py:70`).
pub fn dbe(f: Value) -> Result<Value, String> {
    dbe_of(&f).map(num)
}

fn adduct_of(name: &Value) -> Result<&'static Adduct, String> {
    ADDUCTS
        .iter()
        .find(|a| name.as_str() == Some(a.0))
        .ok_or_else(|| format!("KeyError: {}", repr(name)))
}

/// Port of `adduct` (`peakwerk/ms/core.py:74`).
pub fn adduct(name: Value) -> Result<Value, String> {
    let a = adduct_of(&name)?;
    let d: Map<String, Value> =
        a.1.iter()
            .map(|(el, k)| ((*el).to_string(), N::I(*k).val()))
            .collect();
    Ok(json!({"$tuple": [d, N::I(a.2).val()]}))
}

fn ion_of(f: &Value, name: &Value) -> Result<Value, String> {
    let a = adduct_of(name)?;
    let mut out = to_dict(f)?;
    for (el, k) in a.1 {
        let old = match out.get(*el) {
            None => N::I(0),
            Some(v) => need(v, "+")?,
        };
        out.insert((*el).to_string(), add(old, N::I(*k))?.val());
    }
    for v in out.values() {
        let n = num_of(v).ok_or_else(|| {
            format!(
                "TypeError: '<' not supported between instances of '{}' and 'int'",
                type_name(v)
            )
        })?;
        if n.f() < 0.0 {
            return Err(format!(
                "ValueError: {} nicht möglich für {}",
                py_str(name),
                hill(f.clone())?
            ));
        }
    }
    Ok(Value::Object(out))
}

/// Port of `ion` (`peakwerk/ms/core.py:81`).
pub fn ion(f: Value, name: Value) -> Result<Value, String> {
    ion_of(&f, &name)
}

fn mz_of(f: &Value, name: &Value) -> Result<f64, String> {
    let z = adduct_of(name)?.2;
    let m = mass_of(&ion_of(f, name)?)?;
    Ok((m.f() - z as f64 * ELECTRON) / z.abs() as f64)
}

/// Port of `mz` (`peakwerk/ms/core.py:91`).
pub fn mz(f: Value, name: Value) -> Result<Value, String> {
    mz_of(&f, &name).map(num)
}

fn ppm_of(found: &Value, calc: N) -> Result<f64, String> {
    Ok(div(sub(need(found, "-")?, calc)?, calc)? * 1e6)
}

/// Port of `ppm` (`peakwerk/ms/core.py:97`).
pub fn ppm(found: Value, calc: Value) -> Result<Value, String> {
    let c = need(&calc, "-")?;
    ppm_of(&found, c).map(num)
}

/// Port of `hrms_line` (`peakwerk/ms/core.py:101`).
pub fn hrms_line(
    f: Value,
    name: Value,
    found: Value,
    method: Option<Value>,
) -> Result<String, String> {
    let calc = mz_of(&f, &name)?;
    let method = method.map_or("ESI".into(), |m| py_str(&m));
    let s = format!(
        "HRMS ({method}): m/z {} calcd for {} {}",
        py_str(&name),
        hill(ion_of(&f, &name)?)?,
        fmt(calc, 4)
    );
    if !truthy(&found) {
        return Ok(s + ".");
    }
    let fs = fmt_f(&found, 4)?;
    Ok(format!(
        "{s}, found {fs} (Δ {} ppm).",
        fmt_signed(ppm_of(&found, N::F(calc))?)
    ))
}

// ------------------------------------------------------------------ Elementaranalyse

/// `re.fullmatch(r"(\d+(?:\.\d+)?(?:/\d+)?)?\s*([A-Za-z0-9]+)", s)`: (Anteil, Formel) in der Reihenfolge,
/// in der Pythons Rückverfolgung die Aufteilungen probiert.
fn solvate_match(s: &[char]) -> Option<(Option<String>, String)> {
    let digits = |from: usize| {
        (from..s.len())
            .take_while(|&i| digit(s[i]).is_some())
            .count()
    };
    let rest_ok = |from: usize| {
        let mut i = from;
        while i < s.len() && py_isspace(s[i]) {
            i += 1;
        }
        (i < s.len() && s[i..].iter().all(|c| c.is_ascii_alphanumeric()))
            .then(|| s[i..].iter().collect::<String>())
    };
    let mut ends = vec![];
    for a in (1..=digits(0)).rev() {
        let mut fracs = vec![];
        if s.get(a) == Some(&'.') {
            fracs.extend((1..=digits(a + 1)).rev().map(|b| a + 1 + b));
        }
        fracs.push(a);
        for e in fracs {
            if s.get(e) == Some(&'/') {
                ends.extend((1..=digits(e + 1)).rev().map(|c| e + 1 + c));
            }
            ends.push(e);
        }
    }
    for e in ends {
        if let Some(rest) = rest_ok(e) {
            return Some((Some(s[..e].iter().collect()), rest));
        }
    }
    rest_ok(0).map(|r| (None, r))
}

fn solvate_of(f: &Value, solvate: &Option<Value>) -> Result<Map<String, Value>, String> {
    let mut out = to_dict(f)?;
    let Some(sv) = solvate else { return Ok(out) };
    let s = py_strip(get_str(sv, "strip")?).replace(',', ".");
    if s.is_empty() {
        return Ok(out);
    }
    let chars: Vec<char> = s.chars().collect();
    let Some((n, formula)) = solvate_match(&chars) else {
        return Err(format!(
            "ValueError: Solvat nicht lesbar: {} (z. B. 0.5 H2O)",
            repr(sv)
        ));
    };
    let n = ascii_digits(&n.unwrap_or_else(|| "1".into()));
    let pf = |x: &str| {
        x.parse::<f64>()
            .map_err(|_| "ValueError: could not convert string to float".to_string())
    };
    let k = match n.split_once('/') {
        Some((a, b)) => div(N::F(pf(a)?), N::F(pf(b)?))?,
        None => pf(&n)?,
    };
    let parsed = parse_formula(Value::String(formula))?;
    for (el, c) in items(&parsed)? {
        let old = match out.get(el) {
            None => N::I(0),
            Some(v) => need(v, "+")?,
        };
        let c = need(c, "*")?;
        out.insert(el.clone(), add(old, N::F(k * c.f()))?.val());
    }
    Ok(out)
}

/// Port of `with_solvate` (`peakwerk/ms/core.py:113`).
pub fn with_solvate(f: Value, solvate: Option<Value>) -> Result<Value, String> {
    solvate_of(&f, &solvate).map(Value::Object)
}

fn composition_of(f: &Value) -> Result<Map<String, Value>, String> {
    let w = weights(f)?;
    let tot = py_sum(w.iter().map(|x| N::F(x.1)))?;
    w.into_iter()
        .map(|(el, v)| Ok((el, num(div(N::F(100.0 * v), tot)?))))
        .collect()
}

/// Port of `composition` (`peakwerk/ms/core.py:129`).
pub fn composition(f: Value) -> Result<Value, String> {
    composition_of(&f).map(Value::Object)
}

/// `e in found`.
fn contains(found: &Value, e: &str) -> Result<bool, String> {
    match found {
        Value::String(s) => Ok(s.contains(e)),
        Value::Array(_) => Ok(iterate(found)?.iter().any(|x| x.as_str() == Some(e))),
        Value::Object(o) if is_dict(found) => Ok(o.contains_key(e)),
        Value::Object(o) if o.contains_key("$tuple") || o.contains_key("$set") => {
            Ok(iterate(found)?.iter().any(|x| x.as_str() == Some(e)))
        }
        _ => Err(format!(
            "TypeError: argument of type '{}' is not iterable",
            type_name(found)
        )),
    }
}

fn comp_get(comp: &Map<String, Value>, e: &str) -> f64 {
    comp.get(e).and_then(float_of).unwrap_or(0.0)
}

/// Port of `ea_line` (`peakwerk/ms/core.py:136`).
pub fn ea_line(f: Value, found: Value, solvate: Option<Value>) -> Result<String, String> {
    let g = solvate_of(&f, &solvate)?;
    let comp = composition_of(&Value::Object(g.clone()))?;
    let mut els = vec![];
    for e in EA_ELEMENTS {
        if contains(&found, e)? {
            els.push(e);
        }
    }
    if els.is_empty() {
        els = EA_ELEMENTS
            .iter()
            .copied()
            .filter(|e| g.get(*e).is_some_and(truthy))
            .collect();
    }
    let sol = solvate
        .as_ref()
        .and_then(Value::as_str)
        .map(py_strip)
        .unwrap_or("");
    let name = hill(f)?
        + &(if sol.is_empty() {
            String::new()
        } else {
            format!("·{sol}")
        });
    let calc: Vec<String> = els
        .iter()
        .map(|e| format!("{e} {}", fmt(comp_get(&comp, e), 2)))
        .collect();
    let mut s = format!("Anal. calcd for {name}: {}.", calc.join(", "));
    if truthy(&found) {
        let mut parts = vec![];
        for e in &els {
            if contains(&found, e)? {
                parts.push(format!("{e} {}", fmt_f(&index(&found, &json!(e))?, 2)?));
            }
        }
        s += &format!(" Found: {}.", parts.join(", "));
    }
    Ok(s)
}

/// Port of `ea_check` (`peakwerk/ms/core.py:151`).
pub fn ea_check(f: Value, found: Value, solvate: Option<Value>) -> Result<Value, String> {
    let comp = composition_of(&Value::Object(solvate_of(&f, &solvate)?))?;
    let mut out = Map::new();
    for (e, v) in items(&found)? {
        let c = comp_get(&comp, e);
        let d = need(v, "-")?.f() - c;
        out.insert(
            e.clone(),
            json!({"$tuple": [num(c), num(d), d.abs() <= EA_TOL]}),
        );
    }
    Ok(Value::Object(out))
}

// ------------------------------------------------------------------ Isotopenmuster und Suche

/// `range(k)`: nur ganze Zahlen.
fn range_n(k: &Value) -> Result<i128, String> {
    match (k, num_of(k)) {
        (_, Some(N::I(i))) => Ok(i),
        _ => Err(format!(
            "TypeError: '{}' object cannot be interpreted as an integer",
            type_name(k)
        )),
    }
}

fn pattern(
    f: &Value,
    name: &Value,
    min_rel: &Value,
    merge: &Value,
) -> Result<Vec<(f64, f64)>, String> {
    let named = truthy(name);
    let g = if named {
        ion_of(f, name)?
    } else {
        Value::Object(to_dict(f)?)
    };
    let charge = if named { adduct_of(name)?.2 } else { 0 };
    let z = if named { charge.abs() } else { 1 };
    let mut dist = vec![(0.0, 1.0)];
    for (el, k) in items(&g)? {
        for _ in 0..range_n(k)?.max(0) {
            let mut keys: Vec<u64> = vec![];
            let mut new: Vec<[f64; 2]> = vec![];
            for &(m0, p0) in &dist {
                for &(m1, p1) in iso(el)?.1 {
                    let key = py_round(div(N::F(m0 + m1), need(merge, "/")?)?)?.to_bits();
                    let i = keys.iter().position(|&k| k == key).unwrap_or_else(|| {
                        keys.push(key);
                        new.push([0.0, 0.0]);
                        new.len() - 1
                    });
                    new[i][0] += (m0 + m1) * p0 * p1;
                    new[i][1] += p0 * p1;
                }
            }
            let top = py_max(new.iter().map(|e| e[1]))?;
            let thr = top * need(min_rel, "*")?.f() * 0.01;
            dist = new
                .iter()
                .filter(|e| e[1] > thr)
                .map(|e| Ok((div(N::F(e[0]), N::F(e[1]))?, e[1])))
                .collect::<Result<_, String>>()?;
        }
    }
    let top = py_max(dist.iter().map(|d| d.1))?;
    let e = ELECTRON * charge as f64;
    let mut out = vec![];
    for (m, p) in dist {
        let r = p / top;
        let lim = num_of(min_rel).ok_or_else(|| {
            format!(
                "TypeError: '>=' not supported between instances of 'float' and '{}'",
                type_name(min_rel)
            )
        })?;
        if r >= lim.f() {
            out.push(((m - e) / z as f64, r));
        }
    }
    out.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    Ok(out)
}

/// Pythons `max()` über Zahlen.
fn py_max(it: impl Iterator<Item = f64>) -> Result<f64, String> {
    let mut best: Option<f64> = None;
    for x in it {
        best = Some(match best {
            Some(b) if x.partial_cmp(&b) != Some(std::cmp::Ordering::Greater) => b,
            _ => x,
        });
    }
    best.ok_or_else(|| "ValueError: max() arg is an empty sequence".into())
}

fn tuples(p: &[(f64, f64)]) -> Vec<Value> {
    p.iter()
        .map(|(m, i)| json!({"$tuple": [num(*m), num(*i)]}))
        .collect()
}

/// Port of `isotope_pattern` (`peakwerk/ms/core.py:158`).
pub fn isotope_pattern(
    f: Value,
    name: Option<Value>,
    min_rel: Option<Value>,
    merge: Option<Value>,
) -> Result<Vec<Value>, String> {
    let p = pattern(
        &f,
        &name.unwrap_or(Value::Null),
        &min_rel.unwrap_or(json!(1e-4)),
        &merge.unwrap_or(json!(0.005)),
    )?;
    Ok(tuples(&p))
}

/// `_nominal`: M, M+1, M+2 nach ganzzahliger Masse.
fn nominal(p: &[(f64, f64)]) -> Result<[f64; 3], String> {
    let m0 = p.first().map_or(0.0, |x| x.0);
    let mut out = [0.0; 3];
    for &(m, i) in p {
        let k = py_round(m - m0)?;
        if (0.0..3.0).contains(&k) {
            out[k as usize] += i;
        }
    }
    let s = if out[0] != 0.0 { out[0] } else { 1.0 };
    Ok(out.map(|v| v / s))
}

/// `_observed_pattern`: gemessene relative Intensitäten bei M, M+1/z, M+2/z.
fn observed_pattern(peaks: &Value, found: N, z: i128) -> Result<[f64; 3], String> {
    let mut pairs = vec![];
    for e in iterate(peaks)? {
        let pair = match &e {
            Value::Array(_) | Value::String(_) => iterate(&e)?,
            Value::Object(o) if o.contains_key("$tuple") || is_dict(&e) => iterate(&e)?,
            _ => {
                return Err(format!(
                    "TypeError: cannot unpack non-iterable {} object",
                    type_name(&e)
                ));
            }
        };
        if pair.len() != 2 {
            return Err(format!(
                "ValueError: not enough values to unpack (expected 2, got {})",
                pair.len()
            ));
        }
        pairs.push((need(&pair[0], "-")?.f(), need(&pair[1], "/")?.f()));
    }
    let mut out = [0.0; 3];
    for (k, o) in out.iter_mut().enumerate() {
        let target = found.f() + k as f64 * 1.00336 / z as f64;
        *o = py_max(
            pairs
                .iter()
                .filter(|p| (p.0 - target).abs() < 0.02)
                .map(|p| p.1),
        )
        .unwrap_or(0.0);
    }
    let s = if out[0] != 0.0 { out[0] } else { 1.0 };
    Ok(out.map(|v| v / s))
}

/// Port of `search` (`peakwerk/ms/core.py:213`).
pub fn search(
    found: Value,
    name: Value,
    tol_ppm: Option<Value>,
    elements: Option<Value>,
    limits: Option<Value>,
    observed: Option<Value>,
    max_n: Option<Value>,
) -> Result<Vec<Value>, String> {
    let mut lim: Map<String, Value> = [
        ("C", 80),
        ("N", 8),
        ("O", 16),
        ("S", 3),
        ("P", 2),
        ("F", 10),
        ("Cl", 4),
        ("Br", 4),
        ("I", 3),
        ("Si", 2),
        ("Na", 1),
        ("K", 1),
    ]
    .iter()
    .map(|(k, v)| ((*k).to_string(), json!(v)))
    .collect();
    if let Some(l) = limits.as_ref().filter(|l| truthy(l)) {
        if !is_dict(l) {
            return Err(format!(
                "TypeError: unsupported operand type(s) for |: 'dict' and '{}'",
                type_name(l)
            ));
        }
        lim.extend(items(l)?.clone());
    }
    let a = adduct_of(&name)?;
    let (z, d) = (a.2, a.1);
    let d: Map<String, Value> = d
        .iter()
        .map(|(e, k)| ((*e).to_string(), json!(*k as i64)))
        .collect();
    let fz = mul(need(&found, "*")?, N::I(z.abs()))?;
    let target = add(fz, N::F(z as f64 * ELECTRON))?.f() - mass_of(&Value::Object(d))?.f();
    let parsed = parse_formula(elements.unwrap_or(json!("CHNO")))?;
    let els: Vec<String> = items(&parsed)?
        .keys()
        .filter(|e| *e != "H")
        .cloned()
        .collect();
    if !els.iter().any(|e| e == "C") {
        return Err("ValueError: Kohlenstoff muss erlaubt sein".into());
    }
    let tol = target * need(&tol_ppm.unwrap_or(json!(5.0)), "*")?.f() * 1e-6;
    let others: Vec<String> = els.into_iter().filter(|e| e != "C").collect();
    let ranges = others
        .iter()
        .map(|e| {
            let v = lim.get(e).cloned().unwrap_or(json!(4));
            match num_of(&v) {
                Some(N::I(i)) => Ok(i + 1),
                Some(N::F(_)) => {
                    Err("TypeError: 'float' object cannot be interpreted as an integer".to_string())
                }
                None => Err(type_err("+", &v)),
            }
        })
        .collect::<Result<Vec<i128>, String>>()?;
    let mut out: Vec<(Map<String, Value>, f64, f64, f64)> = vec![];
    let mut combo = vec![0i128; others.len()];
    let mut more = ranges.iter().all(|&r| r > 0);
    while more {
        let f0: Map<String, Value> = others
            .iter()
            .zip(&combo)
            .map(|(e, k)| (e.clone(), json!(*k as i64)))
            .collect();
        let m_rest = mass_of(&Value::Object(f0.clone()))?.f();
        if m_rest <= target {
            let cmax = range_n(&lim["C"]).map_err(|_| type_err("+", &lim["C"]))?;
            for c in 1..=cmax {
                let rem = target - m_rest - 12.0 * c as f64;
                if rem < -tol {
                    break;
                }
                let h = py_round(rem / ISOTOPES[0].1[0].0)?;
                if h < 0.0 {
                    continue;
                }
                let mut f = Map::new();
                f.insert("C".into(), json!(c as i64));
                f.insert("H".into(), json!(h as i64));
                f.extend(
                    f0.iter()
                        .filter(|(_, v)| truthy(v))
                        .map(|(k, v)| (k.clone(), v.clone())),
                );
                let fv = Value::Object(f.clone());
                if (mass_of(&fv)?.f() - target).abs() > tol {
                    continue;
                }
                let u = dbe_of(&fv)?;
                let hc = h / c as f64;
                let cnt = |e: &str| f.get(e).and_then(float_of).unwrap_or(0.0);
                if u < 0.0
                    || u != u.trunc()
                    || !(0.2..=3.1).contains(&hc)
                    || cnt("N") > 1.3 * c as f64
                    || cnt("O") > 1.2 * c as f64
                {
                    continue;
                }
                let calc = match mz_of(&fv, &name) {
                    Ok(x) => x,
                    Err(e) if e.starts_with("ValueError") => continue,
                    Err(e) => return Err(e),
                };
                out.push((f, calc, ppm_of(&found, N::F(calc))?, u));
            }
        }
        // itertools.product: die letzte Stelle läuft am schnellsten
        more = false;
        for i in (0..combo.len()).rev() {
            combo[i] += 1;
            if combo[i] < ranges[i] {
                more = true;
                break;
            }
            combo[i] = 0;
        }
    }
    let mut iso: Vec<Option<f64>> = vec![None; out.len()];
    if let Some(obs) = observed.as_ref().filter(|o| truthy(o)) {
        let obs = observed_pattern(obs, need(&found, "+")?, z.abs())?;
        for (k, c) in out.iter().enumerate() {
            let calc = nominal(&pattern(
                &Value::Object(c.0.clone()),
                &name,
                &json!(1e-4),
                &json!(0.005),
            )?)?;
            iso[k] = Some(np_sum(&[(obs[1] - calc[1]).abs(), (obs[2] - calc[2]).abs()]) / 2.0);
        }
    }
    let keys: Vec<f64> = (0..out.len())
        .map(|k| iso[k].unwrap_or(0.0) * 50.0 + out[k].2.abs())
        .collect();
    let mut order: Vec<usize> = (0..out.len()).collect();
    order.sort_by(|&a, &b| {
        keys[a]
            .partial_cmp(&keys[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let n = order.len() as i128;
    let stop = match max_n.unwrap_or(json!(30)) {
        Value::Null => n,
        v => {
            match num_of(&v) {
                Some(N::I(i)) if i < 0 => (n + i).max(0),
                Some(N::I(i)) => i.min(n),
                _ => {
                    return Err("TypeError: slice indices must be integers or None or have an __index__ method".into());
                }
            }
        }
    };
    Ok(order[..stop as usize]
        .iter()
        .map(|&k| {
            let (f, calc, ppm, u) = &out[k];
            peakwerk_common::object(
                "Candidate",
                &[
                    ("formula", Value::Object(f.clone())),
                    ("mz", num(*calc)),
                    ("ppm", num(*ppm)),
                    ("dbe", num(*u)),
                    ("iso", iso[k].map_or(Value::Null, num)),
                ],
            )
        })
        .collect())
}

// ------------------------------------------------------------------ Spektrum

fn sized(a: Arr) -> Result<Vec<f64>, String> {
    match a {
        Arr::Scalar => Err("TypeError: len() of unsized object".into()),
        Arr::List(v) => Ok(v),
    }
}

fn centroid(x: &[f64]) -> bool {
    if x.len() < 50 {
        return true;
    }
    let d: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let med = median(&d);
    let max = if d.iter().any(|v| v.is_nan()) {
        f64::NAN
    } else {
        d.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    };
    med > 0.0 && max > 50.0 * med && x.len() < 5000
}

/// Port of `is_centroid` (`peakwerk/ms/core.py:283`).
pub fn is_centroid(x: Value) -> Result<bool, String> {
    Ok(centroid(&sized(as_array(&x)?)?))
}

/// Port of `pick` (`peakwerk/ms/core.py:292`).
pub fn pick(x: Value, y: Value, rel: Option<Value>) -> Result<Vec<Value>, String> {
    let rel = rel.unwrap_or(json!(0.01));
    let (xa, ya) = (as_array(&x)?, as_array(&y)?);
    let y = sized(ya)?;
    let top = if y.is_empty() {
        0.0
    } else if y.iter().any(|v| v.is_nan()) {
        f64::NAN
    } else {
        y.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    };
    let x = sized(xa)?;
    let lim = || Ok::<f64, String>(need(&rel, "*")?.f() * top);
    let mut out = vec![];
    if centroid(&x) {
        for (&a, &b) in x.iter().zip(&y) {
            if b >= lim()? {
                out.push((a, b));
            }
        }
        return Ok(tuples(&out));
    }
    for i in 1..y.len().saturating_sub(1) {
        if y[i] >= lim()? && y[i] > y[i - 1] && y[i] >= y[i + 1] {
            let (mut lo, mut hi) = (i, i);
            while lo > 0 && y[lo - 1] > y[i] / 2.0 {
                lo -= 1;
            }
            while hi < y.len() - 1 && y[hi + 1] > y[i] / 2.0 {
                hi += 1;
            }
            let (xs, w) = (
                x.get(lo..=hi)
                    .ok_or("ValueError: Länge von x und y verschieden")?,
                &y[lo..=hi],
            );
            let scl = np_sum(w);
            if scl == 0.0 {
                return Err("ZeroDivisionError: Weights sum to zero, can't be normalized".into());
            }
            let xw: Vec<f64> = xs.iter().zip(w).map(|(a, b)| a * b).collect();
            out.push((np_sum(&xw) / scl, y[i]));
        }
    }
    Ok(tuples(&out))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formeln_und_massen() {
        let ibu = parse_formula(json!("C13H18O2")).unwrap_or_default();
        assert_eq!(hill(ibu.clone()).as_deref(), Ok("C13H18O2"));
        assert!(
            mass(ibu.clone()).is_ok_and(|m| (m.as_f64().unwrap_or(0.0) - 206.13068).abs() < 1e-5)
        );
        assert_eq!(dbe(ibu.clone()), Ok(json!(5.0)));
        assert_eq!(mass(json!({})), Ok(json!(0)));
        assert!(parse_formula(json!("C13Xy2")).is_err_and(|e| e.starts_with("ValueError")));
        assert!(hrms_line(ibu, json!("[M+Na]+"), json!(229.1201), None)
            .is_ok_and(|s| s == "HRMS (ESI): m/z [M+Na]+ calcd for C13H18NaO2 229.1199, found 229.1201 (Δ +0.9 ppm)."));
    }

    #[test]
    fn python_bausteine() {
        assert_eq!(float_repr(1e16), "1e+16");
        assert_eq!(float_repr(2.5), "2.5");
        assert_eq!(float_repr(1e-5), "1e-05");
        assert_eq!(py_round(2.5), Ok(2.0));
        assert_eq!(py_sum([N::F(0.1), N::F(0.2), N::F(0.3)]), Ok(N::F(0.6)));
        let s: Vec<char> = "12".chars().collect();
        assert_eq!(solvate_match(&s), Some((Some("1".into()), "2".into())));
        assert!(to_dict(&json!(["ab"])).is_ok_and(|d| d.get("a") == Some(&json!("b"))));
    }
}
