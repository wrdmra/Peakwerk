//! Rust-Port der Textteile von `aprogram/cif/core.py`: CIF und SHELX lesen, Schleifen, Absatz für den
//! Experimentalteil und das berechnete Pulverdiagramm. Strukturen mit numpy-Feldern bleiben in Python (ADR-011).

#![forbid(unsafe_code)]

use aprogram_common::{fmt, iterate, operand, py_str, py_strip, truthy, type_name};
use regex::Regex;
use serde_json::{Map, Value, json};
use std::f64::consts::PI;
use std::sync::LazyLock;

fn re(p: &str) -> Regex {
    Regex::new(p).unwrap_or_else(|_| unreachable!("fester, gültiger Ausdruck"))
}

// Pythons \s umfasst auch U+001C bis U+001F.
static NUMBER: LazyLock<Regex> =
    LazyLock::new(|| re(r"^[\s\x1c-\x1f]*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)"));
static DIGIT: LazyLock<Regex> = LazyLock::new(|| re(r"^\d$"));
static CCDC: LazyLock<Regex> = LazyLock::new(|| re(r"(?i)^ccdc[\s\x1c-\x1f]*"));
static DATA: LazyLock<Regex> = LazyLock::new(|| re(r"(?im)^[\s\x1c-\x1f]*data_"));
static SYMOP: LazyLock<Regex> =
    LazyLock::new(|| re(r"([+-]?)(?:(\d*\.?\d+)(?:/(\d+))?)?\*?([xyz]?)"));
// re.I: Python lässt i auch auf İ und ı passen
static TITL: LazyLock<Regex> = LazyLock::new(|| re(r"\b[iIİı][nN][\s\x1c-\x1f]+([^\s\x1c-\x1f]+)"));
static ALPHA12: LazyLock<Regex> = LazyLock::new(|| re(r"^[A-Za-z]{1,2}$"));
static ELEM: LazyLock<Regex> = LazyLock::new(|| re(r"^[A-Za-z]{1,2}"));
static INT: LazyLock<Regex> = LazyLock::new(|| re(r"^-?\d+$"));
static ATOM: LazyLock<Regex> = LazyLock::new(|| re(r"^[A-Za-z][\w'^]*$"));
static QPEAK: LazyLock<Regex> = LazyLock::new(|| re(r"^[qQ]\d+$"));
static REM: LazyLock<[(&str, Regex); 3]> = LazyLock::new(|| {
    [
        (
            "_refine_ls_r_factor_gt",
            re(r"R1[\s\x1c-\x1f]*=[\s\x1c-\x1f]*([\d.]+)"),
        ),
        (
            "_refine_ls_wr_factor_ref",
            re(r"wR2[\s\x1c-\x1f]*=[\s\x1c-\x1f]*([\d.]+)"),
        ),
        (
            "_refine_ls_goodness_of_fit_ref",
            re(r"GooF[\s\x1c-\x1f]*=[\s\x1c-\x1f]*S[\s\x1c-\x1f]*=[\s\x1c-\x1f]*([\d.]+)"),
        ),
    ]
});

const ELEMENTS: &str = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U";
const SHELX_CMDS: &str = "TITL CELL ZERR LATT SYMM SFAC DISP UNIT LAUE REM MORE TIME END HKLF OMIT SHEL BASF TWIN EXTI SWAT HOPE MERG SPEC RESI MOVE ANIS AFIX HFIX FRAG FEND EXYZ EADP EQIV CONN PART BIND FREE DFIX DANG BUMP SAME SADI CHIV FLAT DELU SIMU DEFS ISOR NCSY SUMP L.S. CGLS BLOC DAMP STIR WGHT FVAR BOND CONF MPLA RTAB HTAB LIST ACTA SIZE TEMP WPDB FMAP GRID PLAN MOLE NEUT ABIN ANSC ANSR NOTR XNPD RIGU WIGL STEP PRIG BEDT LONE";
const ANISO: [&str; 6] = ["11", "22", "33", "12", "13", "23"];

fn element_index(el: &str) -> Option<usize> {
    ELEMENTS.split(' ').position(|e| e == el)
}

// ------------------------------------------------------------------ Python-Bausteine

fn py_ws(c: char) -> bool {
    c.is_whitespace() || ('\x1c'..='\x1f').contains(&c)
}

/// `str.split()`.
fn split_ws(s: &str) -> Vec<&str> {
    s.split(py_ws).filter(|t| !t.is_empty()).collect()
}

/// `str.splitlines()`.
fn splitlines(s: &str) -> Vec<&str> {
    let mut out = vec![];
    let mut start = 0;
    let mut it = s.char_indices().peekable();
    while let Some((i, c)) = it.next() {
        if matches!(
            c,
            '\n' | '\r'
                | '\x0b'
                | '\x0c'
                | '\x1c'
                | '\x1d'
                | '\x1e'
                | '\u{85}'
                | '\u{2028}'
                | '\u{2029}'
        ) {
            out.push(&s[start..i]);
            let mut end = i + c.len_utf8();
            if c == '\r' && it.peek().is_some_and(|&(_, n)| n == '\n') {
                it.next();
                end += 1;
            }
            start = end;
        }
    }
    if start < s.len() {
        out.push(&s[start..]);
    }
    out
}

fn upper(s: &str) -> String {
    s.to_uppercase()
}

fn capitalize(s: &str) -> String {
    let mut c = s.chars();
    c.next()
        .map(|f| {
            f.to_uppercase()
                .chain(c.flat_map(char::to_lowercase))
                .collect()
        })
        .unwrap_or_default()
}

/// Dezimalziffern beliebiger Schrift als ASCII (Pythons `float` und `int` kennen alle).
fn ascii_digits(s: &str) -> String {
    s.chars()
        .map(|c| {
            if c.is_ascii() || !DIGIT.is_match(c.encode_utf8(&mut [0; 4])) {
                return c;
            }
            let is_nd = |cp: u32| {
                char::from_u32(cp).is_some_and(|d| DIGIT.is_match(d.encode_utf8(&mut [0; 4])))
            };
            let mut zero = c as u32;
            while zero > 0 && is_nd(zero - 1) {
                zero -= 1;
            }
            char::from_digit((c as u32 - zero) % 10, 10).unwrap_or(c)
        })
        .collect()
}

/// `float(s)` für Text.
fn py_float(s: &str) -> Result<f64, String> {
    let err = || format!("ValueError: could not convert string to float: '{s}'");
    let t = ascii_digits(py_strip(s));
    let bad_us = t.starts_with('_') || t.ends_with('_') || t.contains("__");
    let t = t.replace('_', "");
    let low = t.to_ascii_lowercase();
    let body = low.trim_start_matches(['+', '-']);
    if bad_us || body.is_empty() || low.len() - body.len() > 1 {
        return Err(err());
    }
    match body {
        "inf" | "infinity" | "nan" => {
            let v = if body == "nan" {
                f64::NAN
            } else {
                f64::INFINITY
            };
            return Ok(if low.starts_with('-') { -v } else { v });
        }
        _ => {}
    }
    if !body
        .chars()
        .all(|c| c.is_ascii_digit() || matches!(c, '.' | 'e' | '+' | '-'))
    {
        return Err(err());
    }
    t.parse::<f64>().map_err(|_| err())
}

/// `int(s)` für Text (Ganzzahl, Grenzen saturiert).
fn py_int(s: &str) -> Result<i128, String> {
    let t = ascii_digits(py_strip(s));
    let (neg, body) = match t.strip_prefix('-') {
        Some(b) => (true, b),
        None => (false, t.strip_prefix('+').unwrap_or(&t)),
    };
    let ok = !body.is_empty()
        && !body.starts_with('_')
        && !body.ends_with('_')
        && !body.contains("__")
        && body.chars().all(|c| c.is_ascii_digit() || c == '_');
    if !ok {
        return Err(format!(
            "ValueError: invalid literal for int() with base 10: '{s}'"
        ));
    }
    let v = body
        .chars()
        .filter(char::is_ascii_digit)
        .fold(0i128, |n, c| {
            n.saturating_mul(10)
                .saturating_add(i128::from(c as u8 - b'0'))
        });
    Ok(if neg { -v } else { v })
}

/// `int(x)` für einen float.
fn int_of(x: f64) -> Result<f64, String> {
    if x.is_nan() {
        return Err("ValueError: cannot convert float NaN to integer".into());
    }
    if x.is_infinite() {
        return Err("OverflowError: cannot convert float infinity to integer".into());
    }
    Ok(x.trunc())
}

/// `str(int(x))` für einen ganzzahligen float.
fn int_str(x: f64) -> String {
    format!("{:.0}", x + 0.0)
}

/// `repr(x)` eines floats.
fn py_repr(x: f64) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return (if x > 0.0 { "inf" } else { "-inf" }).into();
    }
    let e = format!("{x:e}");
    let (mant, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let (sign, mant) = mant.strip_prefix('-').map_or(("", mant), |m| ("-", m));
    let digits: String = mant.chars().filter(char::is_ascii_digit).collect();
    if (-4..16).contains(&exp) {
        let n = digits.len() as i32;
        let s = if exp >= 0 {
            if n > exp + 1 {
                format!(
                    "{}.{}",
                    &digits[..(exp + 1) as usize],
                    &digits[(exp + 1) as usize..]
                )
            } else {
                format!("{digits}{}.0", "0".repeat((exp + 1 - n) as usize))
            }
        } else {
            format!("0.{}{digits}", "0".repeat((-exp - 1) as usize))
        };
        format!("{sign}{s}")
    } else {
        let m = if digits.len() > 1 {
            format!("{}.{}", &digits[..1], &digits[1..])
        } else {
            digits
        };
        format!(
            "{sign}{m}e{}{:02}",
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        )
    }
}

/// `f"{x:g}"` (6 Stellen) bzw. `f"{x:+.4g}"`.
fn fmt_g(x: f64, prec: usize, plus: bool) -> String {
    let sign = if x.is_sign_negative() && !x.is_nan() {
        "-"
    } else if plus {
        "+"
    } else {
        ""
    };
    let a = x.abs();
    if a.is_nan() || a.is_infinite() {
        return format!("{sign}{}", if a.is_nan() { "nan" } else { "inf" });
    }
    let e = format!("{:.*e}", prec - 1, a);
    let (mant, exp) = e.split_once('e').unwrap_or((&e, "0"));
    let exp: i32 = exp.parse().unwrap_or(0);
    let strip = |s: String| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s
        }
    };
    if a == 0.0 {
        return format!("{sign}0");
    }
    if exp >= -4 && exp < prec as i32 {
        format!(
            "{sign}{}",
            strip(format!("{:.*}", (prec as i32 - 1 - exp) as usize, a))
        )
    } else {
        format!(
            "{sign}{}e{}{:02}",
            strip(mant.to_string()),
            if exp < 0 { '-' } else { '+' },
            exp.abs()
        )
    }
}

/// Python-Summe von floats (Neumaier wie CPython).
fn py_sum(a: &[f64]) -> f64 {
    let (mut s, mut c) = (0.0f64, 0.0f64);
    for &x in a {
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

/// `shlex.split(s)` (POSIX, ohne Kommentare); None bei offenem Anführungszeichen oder Escape am Ende.
fn shlex_split(s: &str) -> Option<Vec<String>> {
    let ws = |c: char| matches!(c, ' ' | '\t' | '\r' | '\n');
    let (mut out, mut tok, mut started) = (vec![], String::new(), false);
    let mut state = ' ';
    let mut esc_from = ' ';
    for c in s.chars() {
        match state {
            '\'' | '"' => {
                if c == state {
                    state = 'a';
                } else if state == '"' && c == '\\' {
                    esc_from = state;
                    state = '\\';
                } else {
                    tok.push(c);
                }
            }
            '\\' => {
                if esc_from == '"' && c != '"' && c != '\\' {
                    tok.push('\\');
                }
                tok.push(c);
                state = esc_from;
            }
            _ => {
                if ws(c) {
                    if started {
                        out.push(std::mem::take(&mut tok));
                        started = false;
                    }
                    state = ' ';
                } else if c == '\\' {
                    esc_from = 'a';
                    state = '\\';
                    started = true;
                } else if c == '\'' || c == '"' {
                    state = c;
                    started = true;
                } else {
                    tok.push(c);
                    started = true;
                    state = 'a';
                }
            }
        }
    }
    if matches!(state, '\'' | '"' | '\\') {
        return None;
    }
    if started {
        out.push(tok);
    }
    Some(out)
}

// ------------------------------------------------------------------ Werte aus dem dict

fn is_dict(v: &Value) -> bool {
    matches!(v, Value::Object(o) if !o.contains_key("$object") && !o.contains_key("$tuple")
        && !o.contains_key("$num") && !o.contains_key("$float") && !o.contains_key("$set"))
}

fn no_attr(v: &Value, attr: &str) -> String {
    format!(
        "AttributeError: '{}' object has no attribute '{attr}'",
        type_name(v)
    )
}

fn hashable(k: &Value) -> Result<(), String> {
    match k {
        Value::Array(_) => Err("TypeError: unhashable type: 'list'".into()),
        Value::Object(_) if is_dict(k) => Err("TypeError: unhashable type: 'dict'".into()),
        _ => Ok(()),
    }
}

/// `d.get(key, default)` mit Text-Schlüssel.
fn dget<'a>(d: &'a Value, key: &Value) -> Result<Option<&'a Value>, String> {
    if !is_dict(d) {
        return Err(no_attr(d, "get"));
    }
    hashable(key)?;
    Ok(match key {
        Value::String(k) => d.get(k.as_str()),
        _ => None,
    })
}

fn get_str(d: &Value, names: &[&str]) -> Result<String, String> {
    get(d.clone(), json!(names))
}

/// Port of `get` (`aprogram/cif/core.py:99`).
pub fn get(d: Value, names: Value) -> Result<String, String> {
    for n in iterate(&names)? {
        let v = match dget(&d, &n)? {
            None => String::new(),
            Some(Value::String(s)) => py_strip(s).to_string(),
            Some(v) => return Err(no_attr(v, "strip")),
        };
        if !v.is_empty() && v != "?" && v != "." {
            return Ok(v);
        }
    }
    Ok(String::new())
}

fn number_of(v: &str) -> Option<f64> {
    NUMBER
        .captures(v)
        .and_then(|m| m.get(1))
        .and_then(|g| ascii_digits(g.as_str()).parse::<f64>().ok())
}

/// Port of `number` (`aprogram/cif/core.py:114`).
pub fn number(v: String) -> Result<Option<f64>, String> {
    Ok(number_of(&v))
}

/// Port of `formula` (`aprogram/cif/core.py:120`).
pub fn formula(d: Value) -> Result<String, String> {
    Ok(get_str(&d, &["_chemical_formula_sum"])?.replace(' ', ""))
}

// ------------------------------------------------------------------ CIF lesen

/// Port of `parse` (`aprogram/cif/core.py:33`).
pub fn parse(text: String) -> Result<Value, String> {
    let lines = splitlines(&text);
    let mut blocks: Vec<Map<String, Value>> = vec![];
    let mut cur: Option<usize> = None;
    let mut i = 0;
    let mut in_loop = false;
    while i < lines.len() {
        let raw = lines[i];
        let line = py_strip(raw);
        i += 1;
        let low = line.to_lowercase();
        if low.starts_with("data_") {
            blocks.push(Map::new());
            cur = Some(blocks.len() - 1);
            in_loop = false;
            continue;
        }
        if low == "loop_" {
            in_loop = true;
            continue;
        }
        if raw.starts_with(';') {
            while i < lines.len() && !lines[i].starts_with(';') {
                i += 1;
            }
            i += 1;
            continue;
        }
        if line.is_empty() || line.starts_with('#') || !line.starts_with('_') {
            continue;
        }
        let parts: Vec<&str> = match line.find(py_ws) {
            Some(p) => vec![&line[..p], line[p..].trim_start_matches(py_ws)],
            None => vec![line],
        };
        if in_loop && parts.len() == 1 {
            continue;
        }
        in_loop = false;
        let key = parts[0].to_lowercase();
        let val = if parts.len() == 2 {
            parts[1].to_string()
        } else if i < lines.len() && lines[i].starts_with(';') {
            let mut j = i + 1;
            let mut buf = vec![];
            while j < lines.len() && !lines[j].starts_with(';') {
                buf.push(py_strip(lines[j]));
                j += 1;
            }
            i = j + 1;
            buf.join(" ")
        } else if i < lines.len() {
            i += 1;
            py_strip(lines[i - 1]).to_string()
        } else {
            String::new()
        };
        let val = if val.is_empty() || val.starts_with(['\'', '"']) {
            match shlex_split(&val) {
                Some(t) => t.join(" "),
                None => val.trim_matches(['\'', '"']).to_string(),
            }
        } else {
            val
        };
        let k = *cur.get_or_insert_with(|| {
            blocks.push(Map::new());
            blocks.len() - 1
        });
        blocks[k].insert(key, json!(val));
    }
    let found = blocks
        .iter()
        .position(|b| b.contains_key("_cell_length_a"))
        .or(if blocks.is_empty() { None } else { Some(0) });
    Ok(Value::Object(
        found.map(|k| blocks[k].clone()).unwrap_or_default(),
    ))
}

/// Port of `loops` (`aprogram/cif/core.py:278`).
pub fn loops(text: String) -> Result<Vec<Value>, String> {
    let blocks: Vec<&str> = DATA.split(&text).collect();
    let block = blocks
        .iter()
        .find(|b| b.to_lowercase().contains("_cell_length_a"))
        .or(blocks.last())
        .copied()
        .unwrap_or("");
    let lines = splitlines(block);
    let mut out = vec![];
    let mut i = 0;
    while i < lines.len() {
        if py_strip(lines[i]).to_lowercase() != "loop_" {
            i += 1;
            continue;
        }
        i += 1;
        let mut cols = vec![];
        while i < lines.len() && py_strip(lines[i]).starts_with('_') {
            cols.push(split_ws(py_strip(lines[i]))[0].to_lowercase());
            i += 1;
        }
        let mut vals: Vec<String> = vec![];
        while i < lines.len() {
            let s = py_strip(lines[i]);
            if s.is_empty() || s.starts_with('_') || s.to_lowercase() == "loop_" {
                break;
            }
            if !s.starts_with('#') {
                vals.extend(
                    shlex_split(s)
                        .unwrap_or_else(|| split_ws(s).into_iter().map(String::from).collect()),
                );
            }
            i += 1;
        }
        let rows = vals.len() / cols.len().max(1);
        let mut lp = Map::new();
        for (k, c) in cols.iter().enumerate() {
            let col: Vec<&String> = vals.iter().skip(k).step_by(cols.len()).take(rows).collect();
            lp.insert(c.clone(), json!(col));
        }
        out.push(Value::Object(lp));
    }
    Ok(out)
}

// ------------------------------------------------------------------ Absatz

/// Port of `paragraph` (`aprogram/cif/core.py:130`).
pub fn paragraph(d: Value, name: Option<Value>) -> Result<String, String> {
    let name = name.unwrap_or(json!(""));
    let g = |n: &[&str]| get_str(&d, n);
    let f = formula(d.clone())?;
    if f.is_empty() && g(&["_cell_length_a"])?.is_empty() {
        return Ok(String::new());
    }
    let mw = g(&["_chemical_formula_weight"])?;
    let inner: Vec<String> = [
        if truthy(&name) {
            f.clone()
        } else {
            String::new()
        },
        if mw.is_empty() {
            String::new()
        } else {
            format!("M = {mw} g/mol")
        },
    ]
    .into_iter()
    .filter(|x| !x.is_empty())
    .collect();
    let who = if truthy(&name) {
        py_str(&name)
    } else {
        f.clone()
    };
    let mut head = format!("Crystal data for {who}");
    if !inner.is_empty() {
        head += &format!(" ({})", inner.join(", "));
    }
    let sys = g(&["_space_group_crystal_system", "_symmetry_cell_setting"])?;
    let sg = g(&[
        "_space_group_name_h-m_alt",
        "_symmetry_space_group_name_h-m",
    ])?
    .replace(' ', "");
    let nr = g(&["_space_group_it_number", "_symmetry_int_tables_number"])?;
    let mut cell: Vec<String> = vec![];
    if !sys.is_empty() {
        cell.push(sys);
    }
    if !sg.is_empty() {
        cell.push(
            format!("space group {sg}")
                + &if nr.is_empty() {
                    String::new()
                } else {
                    format!(" (no. {nr})")
                },
        );
    }
    for (lab, key) in [
        ("a", "_cell_length_a"),
        ("b", "_cell_length_b"),
        ("c", "_cell_length_c"),
    ] {
        let v = g(&[key])?;
        if !v.is_empty() {
            cell.push(format!("{lab} = {v} Å"));
        }
    }
    for (lab, key) in [
        ("α", "_cell_angle_alpha"),
        ("β", "_cell_angle_beta"),
        ("γ", "_cell_angle_gamma"),
    ] {
        let v = g(&[key])?;
        if !v.is_empty() && number_of(&v).is_some_and(|x| (x - 90.0).abs() > 1e-6) {
            cell.push(format!("{lab} = {v}°"));
        }
    }
    let mut add = |key: &[&str], f: &dyn Fn(&str) -> String| -> Result<(), String> {
        let v = g(key)?;
        if !v.is_empty() {
            cell.push(f(&v));
        }
        Ok(())
    };
    add(&["_cell_volume"], &|v| format!("V = {v} Å3"))?;
    add(&["_cell_formula_units_z"], &|v| format!("Z = {v}"))?;
    add(
        &[
            "_diffrn_ambient_temperature",
            "_cell_measurement_temperature",
        ],
        &|v| format!("T = {v} K"),
    )?;
    let mu = g(&["_exptl_absorpt_coefficient_mu"])?;
    if !mu.is_empty() {
        let rad = g(&["_diffrn_radiation_type"])?
            .replace("\\a", "α")
            .replace("\\b", "β")
            .replace(' ', "");
        cell.push(if rad.is_empty() {
            format!("μ = {mu} mm−1")
        } else {
            format!("μ({rad}) = {mu} mm−1")
        });
    }
    let mut add = |key: &str, f: &dyn Fn(&str) -> String| -> Result<(), String> {
        let v = g(&[key])?;
        if !v.is_empty() {
            cell.push(f(&v));
        }
        Ok(())
    };
    add("_exptl_crystal_density_diffrn", &|v| {
        format!("Dcalc = {v} g/cm3")
    })?;
    add("_diffrn_reflns_number", &|v| {
        format!("{v} reflections measured")
    })?;
    let rint = g(&["_diffrn_reflns_av_r_equivalents"])?;
    add("_reflns_number_total", &|v| {
        format!("{v} unique")
            + &if rint.is_empty() {
                String::new()
            } else {
                format!(" (Rint = {rint})")
            }
    })?;
    let mut s = format!("{head}: {}.", cell.join(", "));
    let mut refs = vec![];
    for (key, f) in [
        ("_refine_ls_r_factor_gt", "R1 = {} (I > 2σ(I))"),
        ("_refine_ls_wr_factor_ref", "wR2 = {} (all data)"),
        ("_refine_ls_goodness_of_fit_ref", "GooF = {}"),
        ("_refine_ls_abs_structure_flack", "Flack parameter = {}"),
    ] {
        let v = g(&[key])?;
        if !v.is_empty() {
            refs.push(f.replace("{}", &v));
        }
    }
    if !refs.is_empty() {
        s += &format!(" Final {}.", refs.join(", "));
    }
    let ccdc = CCDC
        .replace(&g(&["_database_code_depnum_ccdc_archive"])?, "")
        .to_string();
    if !ccdc.is_empty() {
        s += &format!(" CCDC {ccdc}.");
    }
    Ok(s)
}

fn cell_of(d: &Value) -> Result<[f64; 6], String> {
    let mut out = [0.0; 6];
    let keys = [
        "_cell_length_a",
        "_cell_length_b",
        "_cell_length_c",
        "_cell_angle_alpha",
        "_cell_angle_beta",
        "_cell_angle_gamma",
    ];
    for (o, k) in out.iter_mut().zip(keys) {
        *o = number_of(&get_str(d, &[k])?)
            .filter(|x| *x != 0.0)
            .unwrap_or(0.0);
    }
    Ok(out)
}

/// Port of `cell` (`aprogram/cif/core.py:375`).
pub fn cell(d: Value) -> Result<Value, String> {
    Ok(json!({"$tuple": cell_of(&d)?.iter().map(|&x| float_val(x)).collect::<Vec<_>>()}))
}

/// float für die Bindings (auch ganzzahlige Werte bleiben float).
fn float_val(x: f64) -> Value {
    if x.is_finite() && !(x == 0.0 && x.is_sign_negative()) {
        json!({"$float": py_repr(x)})
    } else {
        aprogram_common::num(x)
    }
}

// ------------------------------------------------------------------ Schleifen auswerten

/// `next((lp for lp in lps if key in lp), {})`.
fn find_loop(lps: &[Value], key: &str) -> Result<Value, String> {
    for lp in lps {
        let hit = match lp {
            Value::String(s) => s.contains(key),
            Value::Array(a) => a.iter().any(|v| v.as_str() == Some(key)),
            _ if is_dict(lp) => lp.get(key).is_some(),
            Value::Object(o) if o.contains_key("$tuple") => {
                iterate(lp)?.iter().any(|v| v.as_str() == Some(key))
            }
            _ => {
                return Err(format!(
                    "TypeError: argument of type '{}' is not iterable",
                    type_name(lp)
                ));
            }
        };
        if hit {
            return Ok(lp.clone());
        }
    }
    Ok(json!({}))
}

fn lget(lp: &Value, key: &str) -> Result<Option<Value>, String> {
    if !is_dict(lp) {
        return Err(no_attr(lp, "get"));
    }
    Ok(lp.get(key).cloned())
}

type Op = ([[f64; 3]; 3], [f64; 3]);

fn text_of(v: &Value, attr: &str) -> Result<String, String> {
    match v {
        Value::String(s) => Ok(s.clone()),
        _ => Err(no_attr(v, attr)),
    }
}

fn symops_of(lps: &[Value]) -> Result<Vec<Op>, String> {
    let mut lp = find_loop(lps, "_space_group_symop_operation_xyz")?;
    if !truthy(&lp) {
        lp = find_loop(lps, "_symmetry_equiv_pos_as_xyz")?;
    }
    let mut ops = lget(&lp, "_space_group_symop_operation_xyz")?.filter(truthy);
    if ops.is_none() {
        ops = lget(&lp, "_symmetry_equiv_pos_as_xyz")?.filter(truthy);
    }
    let ops = ops.unwrap_or(json!(["x,y,z"]));
    let mut out = vec![];
    for op in iterate(&ops)? {
        let (mut m, mut t) = ([[0.0; 3]; 3], [0.0; 3]);
        let s = text_of(&op, "lower")?.to_lowercase().replace(' ', "");
        for (r, part) in s.split(',').take(3).enumerate() {
            for c in SYMOP.captures_iter(part) {
                let txt = |k: usize| c.get(k).map_or("", |x| x.as_str());
                let (sign, num, den, var) = (txt(1), txt(2), txt(3), txt(4));
                if num.is_empty() && var.is_empty() {
                    continue;
                }
                let mut v = if num.is_empty() {
                    1.0
                } else {
                    let d = if den.is_empty() { 1.0 } else { py_float(den)? };
                    if d == 0.0 {
                        return Err("ZeroDivisionError: float division by zero".into());
                    }
                    py_float(num)? / d
                };
                if sign == "-" {
                    v = -v;
                }
                match var {
                    "x" => m[r][0] += v,
                    "y" => m[r][1] += v,
                    "z" => m[r][2] += v,
                    _ => t[r] += v,
                }
            }
        }
        out.push((m, t));
    }
    Ok(out)
}

/// `lst[k]` einer Spalte (Liste, Tupel oder Text).
fn item(col: &Value, k: usize) -> Result<Value, String> {
    match col {
        Value::Array(a) => a
            .get(k)
            .cloned()
            .ok_or_else(|| "IndexError: list index out of range".into()),
        Value::String(s) => s
            .chars()
            .nth(k)
            .map(|c| json!(c.to_string()))
            .ok_or_else(|| "IndexError: string index out of range".into()),
        _ if col.get("$tuple").is_some() => item(&col["$tuple"], k),
        _ => Err(format!(
            "TypeError: '{}' object is not subscriptable",
            type_name(col)
        )),
    }
}

fn number_val(v: &Value) -> Result<Option<f64>, String> {
    match v {
        Value::String(s) => Ok(number_of(s)),
        _ => Err("TypeError: expected string or bytes-like object".into()),
    }
}

/// (Ordnungszahl, Lage, Besetzung, Uiso) je Atom wie `atoms`.
/// (Ordnungszahl, Lage, Besetzung, Uiso).
type Site = (f64, [f64; 3], f64, f64);

fn atoms_of(lps: &[Value]) -> Result<Vec<Site>, String> {
    let lp = find_loop(lps, "_atom_site_label")?;
    let labels = lget(&lp, "_atom_site_label")?.unwrap_or(json!([]));
    let mut out = vec![];
    for (k, label) in iterate(&labels)?.into_iter().enumerate() {
        let col = |key: &str, dflt: Value| -> Result<Value, String> {
            let c = lget(&lp, key)?.unwrap_or_else(|| json!(vec![dflt; k + 1]));
            item(&c, k)
        };
        let sym = col("_atom_site_type_symbol", label.clone())?;
        let sym = match &sym {
            Value::String(s) => s.clone(),
            _ => return Err("TypeError: expected string or bytes-like object".into()),
        };
        let mut el = ELEM
            .find(&sym)
            .map(|m| capitalize(m.as_str()))
            .unwrap_or_default();
        if element_index(&el).is_none() {
            el = el.chars().take(1).collect();
        }
        let Some(z) = element_index(&el) else {
            continue;
        };
        let mut xyz = [0.0; 3];
        let mut skip = false;
        for (c, x) in ["x", "y", "z"].iter().zip(xyz.iter_mut()) {
            match lget(&lp, &format!("_atom_site_fract_{c}"))? {
                None => skip = true,
                Some(colv) => match item(&colv, k)? {
                    Value::String(s) => *x = number_of(&s).unwrap_or(f64::NAN),
                    _ => skip = true,
                },
            }
            if skip {
                break;
            }
        }
        if skip {
            continue;
        }
        let occ = number_val(&col("_atom_site_occupancy", json!("1"))?)?
            .filter(|v| *v != 0.0)
            .unwrap_or(1.0);
        let u = number_val(&col("_atom_site_u_iso_or_equiv", json!("0.02"))?)?
            .filter(|v| *v != 0.0)
            .unwrap_or(0.02);
        if let Some(p) = number_val(&col("_atom_site_disorder_group", json!("."))?)? {
            int_of(p)?;
        }
        out.push(((z + 1) as f64, xyz, occ, u));
    }
    Ok(out)
}

// ------------------------------------------------------------------ Pulverdiagramm

/// numpy `x % 1.0`.
fn mod1(a: f64) -> f64 {
    let m = a % 1.0;
    if m != 0.0 {
        if m < 0.0 { m + 1.0 } else { m }
    } else {
        0.0
    }
}

/// `np.linalg.inv` einer 3×3-Matrix (LU mit Spaltenpivotsuche).
fn inv3(g: [[f64; 3]; 3]) -> Result<[[f64; 3]; 3], String> {
    let mut a = g;
    let mut b = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for c in 0..3 {
        let p = (c..3).fold(c, |p, r| if a[r][c].abs() > a[p][c].abs() { r } else { p });
        if a[p][c] == 0.0 {
            return Err("LinAlgError: Singular matrix".into());
        }
        a.swap(c, p);
        b.swap(c, p);
        for r in c + 1..3 {
            let f = a[r][c] / a[c][c];
            for k in 0..3 {
                a[r][k] -= f * a[c][k];
                b[r][k] -= f * b[c][k];
            }
        }
    }
    for c in (0..3).rev() {
        let piv = a[c][c];
        for x in b[c].iter_mut() {
            *x /= piv;
        }
        for r in 0..c {
            let f = a[r][c];
            for k in 0..3 {
                b[r][k] -= f * b[c][k];
            }
        }
    }
    Ok(b)
}

fn ceil_int(x: f64) -> Result<i64, String> {
    Ok(int_of(x.ceil())? as i64)
}

/// Port of `powder` (`aprogram/cif/core.py:380`).
pub fn powder(
    d: Value,
    lps: Value,
    wavelength: Value,
    tt_max: Option<Value>,
    min_rel: Option<Value>,
) -> Result<Vec<Value>, String> {
    let (tt_max, min_rel) = (tt_max.unwrap_or(json!(60.0)), min_rel.unwrap_or(json!(0.5)));
    let [a, b, c, al, be, ga] = cell_of(&d)?;
    if a == 0.0 || b == 0.0 || c == 0.0 {
        return Ok(vec![]);
    }
    let rad = |x: f64| (if x == 0.0 { 90.0 } else { x }) * (PI / 180.0);
    let (ca, cb, cg) = (rad(al).cos(), rad(be).cos(), rad(ga).cos());
    let g = [
        [a * a, a * b * cg, a * c * cb],
        [a * b * cg, b * b, b * c * ca],
        [a * c * cb, b * c * ca, c * c],
    ];
    let gs = inv3(g)?;
    let lps = iterate(&lps)?;
    let ops = symops_of(&lps)?;
    let (mut pos, mut zs, mut occ, mut us) = (vec![], vec![], vec![], vec![]);
    for (z, xyz, o, u) in atoms_of(&lps)? {
        let mut seen: Vec<[f64; 3]> = vec![];
        for (m, t) in &ops {
            let p: [f64; 3] = std::array::from_fn(|r| {
                mod1(m[r][0] * xyz[0] + m[r][1] * xyz[1] + m[r][2] * xyz[2] + t[r])
            });
            let dup = seen
                .iter()
                .any(|q| (0..3).all(|k| (mod1(p[k] - q[k] + 0.5) - 0.5).abs() < 1e-3));
            if !dup {
                seen.push(p);
            }
        }
        for p in seen {
            pos.push(p);
            zs.push(z);
            occ.push(o);
            us.push(u);
        }
    }
    if pos.is_empty() {
        return Ok(vec![]);
    }
    let wl = operand(&wavelength, "/")?;
    let tt = operand(&tt_max, "/")?;
    let dmin = wl / (2.0 * (tt / 2.0 * (PI / 180.0)).sin());
    let hmax = [
        ceil_int(a / dmin)?,
        ceil_int(b / dmin)?,
        ceil_int(c / dmin)?,
    ];
    let lim = 1.0 / (dmin * dmin);
    let mut hkl: Vec<[i64; 3]> = vec![];
    let mut inv_d2 = vec![];
    for h in -hmax[0]..=hmax[0] {
        for k in -hmax[1]..=hmax[1] {
            for l in -hmax[2]..=hmax[2] {
                if h == 0 && k == 0 && l == 0 {
                    continue;
                }
                let v = [h as f64, k as f64, l as f64];
                let mut s = 0.0;
                for j in 0..3 {
                    for m in 0..3 {
                        s += v[j] * gs[j][m] * v[m];
                    }
                }
                if s <= lim {
                    hkl.push([h, k, l]);
                    inv_d2.push(s);
                }
            }
        }
    }
    let n = hkl.len();
    let mut inten = vec![0.0; n];
    let (mut dd, mut th) = (vec![0.0; n], vec![0.0; n]);
    for r in 0..n {
        let s2 = inv_d2[r] / 4.0;
        let (mut re_s, mut im_s) = (0.0, 0.0);
        for k in 0..pos.len() {
            let f = zs[k]
                * (-13.0 * zs[k].powf(-0.3) * s2).exp()
                * occ[k]
                * (-8.0 * PI * PI * us[k] * s2).exp();
            let x = hkl[r][0] as f64 * pos[k][0]
                + hkl[r][1] as f64 * pos[k][1]
                + hkl[r][2] as f64 * pos[k][2];
            let ph = 2.0 * PI * x;
            re_s += f * ph.cos();
            im_s += f * ph.sin();
        }
        let amp = re_s.hypot(im_s);
        dd[r] = 1.0 / inv_d2[r].sqrt();
        th[r] = (wl / (2.0 * dd[r])).clamp(0.0, 1.0).asin();
        let t = th[r];
        let c2 = (2.0 * t).cos();
        inten[r] = amp * amp * (1.0 + c2 * c2) / (t.sin() * t.sin() * t.cos());
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| dd[j].total_cmp(&dd[i]));
    let mut groups: Vec<Vec<usize>> = vec![];
    for k in order {
        match groups.last_mut() {
            Some(gr) if (dd[gr[0]] - dd[k]).abs() < 1e-4 => gr.push(k),
            _ => groups.push(vec![k]),
        }
    }
    let refl: Vec<(f64, f64, f64, [i64; 3])> = groups
        .iter()
        .map(|gr| {
            let tot = gr.iter().map(|&k| inten[k]).sum::<f64>();
            let best = gr.iter().copied().max_by_key(|&k| hkl[k]).unwrap_or(gr[0]);
            ((2.0 * th[gr[0]]) * (180.0 / PI), dd[gr[0]], tot, hkl[best])
        })
        .collect();
    let top = refl.iter().map(|r| r.2).fold(f64::NEG_INFINITY, f64::max);
    let top = if refl.is_empty() || top == 0.0 {
        1.0
    } else {
        top
    };
    if refl.is_empty() {
        return Ok(vec![]);
    }
    let mr = operand(&min_rel, ">=")?;
    let floor = if mr > 1e-6 || mr.is_nan() { mr } else { 1e-6 };
    Ok(refl
        .into_iter()
        .filter(|r| 100.0 * r.2 / top >= floor)
        .map(|(t, dv, i, h)| json!({"$tuple": [float_val(t), float_val(dv), float_val(100.0 * i / top), {"$tuple": h}]}))
        .collect())
}

// ------------------------------------------------------------------ SHELX

/// SHELX-Kodierung 10·m + p.
fn fv(v: f64, fvars: &[f64]) -> Result<f64, String> {
    let a = v.abs();
    let m = if a >= 5.0 {
        int_of((a / 10.0).round_ties_even())?
    } else {
        0.0
    };
    let p = a - 10.0 * m;
    if m == 0.0 {
        return Ok(v);
    }
    if m == 1.0 {
        return Ok(if v > 0.0 { p } else { -p });
    }
    let f = if m - 1.0 < fvars.len() as f64 {
        fvars[(m - 1.0) as usize]
    } else {
        1.0
    };
    Ok(if v > 0.0 { p * f } else { p * (1.0 - f) })
}

fn xyz_op(m: &[[f64; 3]; 3], t: &[f64; 3]) -> String {
    let mut parts = vec![];
    for r in 0..3 {
        let mut s: String = (0..3)
            .filter(|&c| m[r][c] != 0.0)
            .map(|c| {
                format!(
                    "{}{}",
                    if m[r][c] > 0.0 { '+' } else { '-' },
                    ['x', 'y', 'z'][c]
                )
            })
            .collect();
        if t[r] != 0.0 {
            s += &fmt_g(t[r], 4, true);
        }
        let s = s.trim_start_matches('+').to_string();
        parts.push(if s.is_empty() { "0".into() } else { s });
    }
    parts.join(",")
}

/// SFAC-Nummer, Lage, Besetzung und U-Werte einer Atomzeile.
type AtomLine = (i128, [f64; 3], f64, Vec<f64>);

/// Port of `shelx` (`aprogram/cif/core.py:471`).
pub fn shelx(text: String) -> Result<Value, String> {
    let mut lines: Vec<String> = vec![];
    for ln in splitlines(&text) {
        match lines.last_mut() {
            Some(last) if last.ends_with('=') => {
                last.pop();
                *last += " ";
                *last += py_strip(ln);
            }
            _ => lines.push(ln.trim_end_matches(py_ws).to_string()),
        }
    }
    let mut d = Map::new();
    let (mut sfac, mut unit): (Vec<String>, Vec<f64>) = (vec![], vec![]);
    let mut fvars = vec![1.0];
    let mut latt = 1.0;
    let mut ops: Vec<Op> = vec![(
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        [0.0; 3],
    )];
    let at_keys = [
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
        "_atom_site_occupancy",
        "_atom_site_u_iso_or_equiv",
        "_atom_site_disorder_group",
    ];
    let mut at: Vec<Vec<String>> = vec![vec![]; 8];
    let mut an: Vec<Vec<String>> = vec![vec![]; 7];
    let mut part = 0.0;
    let mut after = false;
    let cmds: Vec<&str> = SHELX_CMDS.split(' ').collect();
    for ln in &lines {
        let tok = split_ws(ln);
        if tok.is_empty() || ln.starts_with(' ') {
            continue;
        }
        let cmd = upper(tok[0]);
        if cmd == "END" {
            break;
        }
        if cmd == "HKLF" {
            after = true;
        } else if after && cmd != "REM" {
            continue;
        } else if cmd == "TITL" && TITL.is_match(ln) {
            let g = TITL
                .captures(ln)
                .and_then(|m| m.get(1))
                .map_or("", |x| x.as_str());
            d.insert(
                "_symmetry_space_group_name_h-m".into(),
                json!(g.replace(['(', ')'], "")),
            );
        } else if cmd == "CELL" && tok.len() >= 8 {
            d.insert("_diffrn_radiation_wavelength".into(), json!(tok[1]));
            for (k, v) in ["a", "b", "c"].iter().zip(&tok[2..5]) {
                d.insert(format!("_cell_length_{k}"), json!(v));
            }
            for (k, v) in ["alpha", "beta", "gamma"].iter().zip(&tok[5..8]) {
                d.insert(format!("_cell_angle_{k}"), json!(v));
            }
        } else if cmd == "ZERR" && tok.len() > 1 {
            d.insert("_cell_formula_units_z".into(), json!(tok[1]));
        } else if cmd == "LATT" && tok.len() > 1 {
            latt = int_of(py_float(tok[1])?)?;
        } else if cmd == "SYMM" {
            ops.extend(symops_of(&[
                json!({"_symmetry_equiv_pos_as_xyz": [tok[1..].join(" ")]}),
            ])?);
        } else if cmd == "SFAC" {
            sfac.extend(
                tok[1..]
                    .iter()
                    .filter(|x| ALPHA12.is_match(x))
                    .map(|x| capitalize(x)),
            );
        } else if cmd == "UNIT" {
            unit = tok[1..]
                .iter()
                .map(|x| py_float(x))
                .collect::<Result<_, _>>()?;
        } else if cmd == "FVAR" {
            fvars = tok[1..]
                .iter()
                .map(|x| py_float(x))
                .collect::<Result<_, _>>()?;
            if fvars.is_empty() {
                fvars = vec![1.0];
            }
        } else if cmd == "PART" {
            part = if tok.len() > 1 && INT.is_match(tok[1]) {
                int_of(py_float(tok[1])?)?
            } else {
                0.0
            };
        } else if cmd == "REM" {
            for (key, pat) in REM.iter() {
                if !d.contains_key(*key)
                    && let Some(g) = pat.captures(ln).and_then(|m| m.get(1))
                {
                    d.insert((*key).into(), json!(g.as_str()));
                }
            }
        } else if !cmds.contains(&cmd.as_str())
            && tok.len() >= 5
            && ATOM.is_match(tok[0])
            && !QPEAK.is_match(tok[0])
        {
            let parsed = (|| -> Result<Option<AtomLine>, String> {
                let Ok(n) = py_int(tok[1]) else {
                    return Ok(None);
                };
                let mut xyz = [0.0; 3];
                for (x, v) in xyz.iter_mut().zip(&tok[2..5]) {
                    let Ok(f) = py_float(v) else { return Ok(None) };
                    *x = fv(f, &fvars)?;
                }
                let sof = match tok.get(5) {
                    Some(v) => {
                        let Ok(f) = py_float(v) else { return Ok(None) };
                        fv(f, &fvars)?
                    }
                    None => 1.0,
                };
                let mut us = vec![];
                for v in tok.iter().skip(6).take(6) {
                    let Ok(f) = py_float(v) else { return Ok(None) };
                    us.push(f);
                }
                Ok(Some((n, xyz, sof, us)))
            })()?;
            let Some((n, xyz, sof, us)) = parsed else {
                continue;
            };
            if !(1 <= n && n <= sfac.len() as i128) {
                continue;
            }
            let u = if us.is_empty() {
                0.02
            } else if us.len() >= 6 {
                py_sum(&us[..3]) / 3.0
            } else {
                us[0]
            };
            let vals = [
                tok[0].to_string(),
                sfac[(n - 1) as usize].clone(),
                py_repr(xyz[0]),
                py_repr(xyz[1]),
                py_repr(xyz[2]),
                py_repr(sof),
                py_repr(if u > 0.0 { u } else { 0.03 }),
                int_str(part),
            ];
            for (col, v) in at.iter_mut().zip(vals) {
                col.push(v);
            }
            if us.len() >= 6 {
                an[0].push(tok[0].to_string());
                // SHELX-Reihenfolge U11 U22 U33 U23 U13 U12 -> Spalten 11 22 33 12 13 23
                for (col, k) in [1, 2, 3, 6, 5, 4].iter().zip(0..6) {
                    an[*col].push(py_repr(us[k]));
                }
            }
        }
    }
    if latt > 0.0 {
        let neg: Vec<Op> = ops
            .iter()
            .map(|(m, t)| (m.map(|r| r.map(|x| -x)), t.map(|x| -x)))
            .collect();
        ops.extend(neg);
    }
    let centring: &[[f64; 3]] = match latt.abs() as i64 {
        2 => &[[0.5, 0.5, 0.5]],
        3 => &[
            [2.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
            [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        ],
        4 => &[[0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]],
        5 => &[[0.0, 0.5, 0.5]],
        6 => &[[0.5, 0.0, 0.5]],
        7 => &[[0.5, 0.5, 0.0]],
        _ => &[],
    };
    let base = ops.clone();
    for cv in centring {
        for (m, t) in &base {
            ops.push((*m, [t[0] + cv[0], t[1] + cv[1], t[2] + cv[2]]));
        }
    }
    let dv = Value::Object(d.clone());
    let z = d
        .get("_cell_formula_units_z")
        .and_then(Value::as_str)
        .and_then(number_of)
        .filter(|z| *z != 0.0)
        .unwrap_or(0.0);
    if !sfac.is_empty() && unit.len() == sfac.len() && z != 0.0 {
        let f: Vec<String> = sfac
            .iter()
            .zip(&unit)
            .filter(|(_, n)| **n != 0.0)
            .map(|(e, n)| {
                if n / z != 1.0 {
                    format!("{e}{}", fmt_g(n / z, 6, false))
                } else {
                    e.clone()
                }
            })
            .collect();
        d.insert("_chemical_formula_sum".into(), json!(f.join(" ")));
    }
    let [a, b, c, al, be, ga] = cell_of(&dv)?;
    if a != 0.0 && b != 0.0 && c != 0.0 {
        let r = PI / 180.0;
        let (ca, cb, cg) = ((al * r).cos(), (be * r).cos(), (ga * r).cos());
        let v = a * b * c * (1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg).sqrt();
        d.insert("_cell_volume".into(), json!(fmt(v, 1)));
    }
    let sym = json!({"_space_group_symop_operation_xyz": ops.iter().map(|(m, t)| xyz_op(m, t)).collect::<Vec<_>>()});
    let mut atm = Map::new();
    for (k, col) in at_keys.iter().zip(at) {
        atm.insert((*k).into(), json!(col));
    }
    let mut ani = Map::new();
    ani.insert("_atom_site_aniso_label".into(), json!(an[0]));
    for (ij, col) in ANISO.iter().zip(an.into_iter().skip(1)) {
        ani.insert(format!("_atom_site_aniso_u_{ij}"), json!(col));
    }
    Ok(json!({"$tuple": [Value::Object(d), [sym, atm, ani]]}))
}

/// Port of `major` (`aprogram/cif/core.py:667`).
pub fn major(occ: f64, part: i64) -> Result<bool, String> {
    Ok(part == 0 || occ > 0.5 + 1e-6 || ((occ - 0.5).abs() < 1e-6 && part.rem_euclid(2) == 1))
}

/// Port of `pretty` (`aprogram/cif/core.py:910`).
pub fn pretty(label: String, el: String) -> Result<String, String> {
    let n = el.chars().count();
    let head: String = label.chars().take(n).collect();
    Ok(if head.to_uppercase() == el.to_uppercase() {
        el + &label.chars().skip(n).collect::<String>()
    } else {
        label
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bausteine() {
        assert_eq!(py_repr(1e-5), "1e-05");
        assert_eq!(py_repr(0.1), "0.1");
        assert_eq!(py_repr(1e16), "1e+16");
        assert_eq!(py_repr(3.0), "3.0");
        assert_eq!(fmt_g(1.0 / 3.0, 4, true), "+0.3333");
        assert_eq!(fmt_g(123456.0, 6, false), "123456");
        assert_eq!(
            shlex_split("'C1''x' \"a b\""),
            Some(vec!["C1x".to_string(), "a b".to_string()])
        );
        assert_eq!(shlex_split("'offen"), None);
        assert_eq!(number("10.123(4)".into()).unwrap_or_default(), Some(10.123));
        assert_eq!(
            pretty("AG16".into(), "Ag".into()).unwrap_or_default(),
            "Ag16"
        );
    }

    #[test]
    fn cif_lesen() {
        let d = parse("data_x\n_cell_length_a 5.0(1)\n_x 'a b'\n".into()).unwrap_or_default();
        assert_eq!(d["_cell_length_a"], "5.0(1)");
        assert_eq!(d["_x"], "a b");
        let l =
            loops("data_x\n_cell_length_a 1\nloop_\n_a\n_b\n1 2\n3 4\n".into()).unwrap_or_default();
        assert_eq!(l[0]["_a"], json!(["1", "3"]));
    }
}
