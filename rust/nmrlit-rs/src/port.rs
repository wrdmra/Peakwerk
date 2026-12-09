//! Rust-Port von `parse` aus `aprogram/nmr/literature.py`: Literaturangaben wie
//! `δ 7.21 (d, J = 8.1 Hz, 2H)` in Signale zerlegen. Der Abgleich mit dem Spektrum bleibt Python.

#![forbid(unsafe_code)]

use aprogram_common::{num, object, py_strip};
use regex::Regex;
use serde_json::{Value, json};
use std::sync::LazyLock;

fn re(p: &str) -> Regex {
    Regex::new(p).unwrap_or_else(|_| unreachable!("fester, gültiger Ausdruck"))
}

// Pythons \s umfasst auch U+001C bis U+001F.
static ENTRY: LazyLock<Regex> = LazyLock::new(|| {
    re(
        r"(\d{1,3}[.,]\d+)[\s\x1c-\x1f]*(?:[–—−-][\s\x1c-\x1f]*(\d{1,3}[.,]\d+))?[\s\x1c-\x1f]*(?:\(([^()]*)\))?",
    )
});
static KIND: LazyLock<Regex> = LazyLock::new(|| {
    re(r"(?i)^(?:br\.?[\s\x1c-\x1f]*)?(?:s|d|t|q|p|m|quint|sext|sept|hept|[dtq]{2,4})\b")
});
static COUNT: LazyLock<Regex> = LazyLock::new(|| re(r"(\d+(?:\.\d+)?)[\s\x1c-\x1f]*[HC]\b"));
static NUMBER: LazyLock<Regex> = LazyLock::new(|| re(r"\d+(?:\.\d+)?"));
static DIGIT: LazyLock<Regex> = LazyLock::new(|| re(r"^\d$"));

/// `float(s)` für einen Text aus `\d` und Punkt: Ziffern jeder Schrift zählen.
fn py_float(s: &str) -> f64 {
    let is_nd =
        |cp: u32| char::from_u32(cp).is_some_and(|d| DIGIT.is_match(d.encode_utf8(&mut [0; 4])));
    let ascii: String = s
        .chars()
        .map(|c| {
            if c.is_ascii() {
                return c;
            }
            let mut zero = c as u32;
            while zero > 0 && is_nd(zero - 1) {
                zero -= 1;
            }
            char::from_digit((c as u32 - zero) % 10, 10).unwrap_or(c)
        })
        .collect();
    ascii.parse().unwrap_or(f64::NAN)
}

/// Port of `parse` (`aprogram/nmr/literature.py:41`).
pub fn parse(text: String) -> Result<Vec<Value>, String> {
    let mut text = text.as_str();
    for mark in ["δ", "delta", "ppm:"] {
        if let Some((_, rest)) = text.split_once(mark) {
            text = rest;
            break;
        }
    }
    let mut out = vec![];
    for m in ENTRY.captures_iter(text) {
        let a = py_float(&m[1].replace(',', "."));
        let b = m
            .get(2)
            .map_or(a, |g| py_float(&g.as_str().replace(',', ".")));
        let inner = m.get(3).map_or("", |g| g.as_str());
        if inner.contains("MHz") {
            continue;
        }
        let first = py_strip(inner.split(',').next().unwrap_or(""));
        let kind = if KIND.is_match(first) { first } else { "" };
        let n = COUNT
            .captures(inner)
            .map_or(Value::Null, |c| num(py_float(&c[1])));
        let js: Vec<Value> = match inner.split_once('J') {
            Some((_, after)) => {
                let cleaned = COUNT.replace_all(after, "");
                let seg = cleaned.split("Hz").next().unwrap_or("");
                NUMBER
                    .find_iter(seg)
                    .map(|x| num(py_float(x.as_str())))
                    .collect()
            }
            None => vec![],
        };
        out.push(object(
            "LitSignal",
            &[
                ("lo", num(if b < a { b } else { a })),
                ("hi", num(if a < b { b } else { a })),
                ("kind", json!(kind)),
                ("js", json!(js)),
                ("n", n),
                ("found", json!(false)),
                ("found_ppm", Value::Null),
                ("measured_n", Value::Null),
            ],
        ));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signale() {
        let s =
            parse("1H NMR (400 MHz, CDCl3) δ 7.21 (d, J = 8.1 Hz, 2H), 3.45–3.40 (m, 1H)".into())
                .unwrap_or_default();
        assert_eq!(s.len(), 2);
        assert_eq!(s[0]["attrs"]["kind"], "d");
        assert_eq!(s[1]["attrs"]["lo"], json!(3.4));
        assert_eq!(py_float("٧.٢١"), 7.21);
    }
}
