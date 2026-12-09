//! Rust-Port von `aprogram/ir/structure.py`: aus einem SMILES erwartete funktionelle Gruppen und Abgleich mit
//! den im Spektrum gefundenen Gruppen. Der SMILES-Leser liegt in `rust/common` (Port von `chem.parse_smiles`).

#![forbid(unsafe_code)]

use aprogram_common::smiles::{Atom, parse_smiles, resolve};
use aprogram_common::{float_of, iterate, type_name};
use serde_json::{Map, Value, json};

/// Gruppen in der Reihenfolge der Tabelle.
const KEYS: [&str; 8] = ["C=O", "O–H", "N–H", "C≡N", "C≡C", "Aromat", "C–O", "NO2"];

/// Modellgruppe (irlib) -> grobe Gruppen, die sie belegt (wie `_FOUND` im Original).
const FOUND: [(&str, &[&str]); 23] = [
    ("Aldehyd/Keton/Ester/Säure (C=O)", &["C=O"]),
    ("Aldehyd", &["C=O"]),
    ("Keton", &["C=O"]),
    ("Amid", &["C=O", "N–H"]),
    ("Carbonsäure", &["C=O", "O–H", "C–O"]),
    ("Ester/Lacton", &["C=O", "C–O"]),
    ("Anhydrid", &["C=O", "C–O"]),
    ("Säurehalogenid", &["C=O"]),
    ("Carbonat", &["C=O", "C–O"]),
    ("Alkohol (O-H)", &["O–H", "C–O"]),
    ("Phenol (O-H)", &["O–H", "C–O"]),
    ("O-H oder N-H", &["X–H"]),
    ("Amin primär (NH2)", &["N–H"]),
    ("Amin sekundär (NH)", &["N–H"]),
    ("Ammoniumsalz (Amin·HX)", &["N–H"]),
    ("Nitril", &["C≡N"]),
    ("Alkin (C≡C)", &["C≡C"]),
    ("Benzolring", &["Aromat"]),
    ("Heteroaromat", &["Aromat"]),
    ("Ether aliphatisch", &["C–O"]),
    ("Aryl-Ether", &["C–O"]),
    ("Epoxid", &["C–O"]),
    ("Nitro", &["NO2"]),
];

fn expected_map(smiles: &Value) -> Result<Map<String, Value>, String> {
    let Value::String(s) = smiles else {
        return Err(format!(
            "AttributeError: '{}' object has no attribute 'strip'",
            type_name(smiles)
        ));
    };
    let at = parse_smiles(s)?;
    let mut out = Map::new();
    let mut put = |k: &str, v: &str| {
        out.insert(k.into(), json!(v));
    };
    for a in &at {
        let nb: Vec<(&Atom, f64)> = a
            .nbrs
            .iter()
            .map(|&(j, o)| resolve(at.len(), j).map(|j| (&at[j], o)))
            .collect::<Result<_, _>>()?;
        let has = |el: &str, o: f64| nb.iter().any(|(b, bo)| b.el == el && *bo == o);
        if a.arom {
            put("Aromat", "Aromat");
        }
        if a.el == "C" {
            if has("O", 2.0) {
                let oh: Vec<&Atom> = nb
                    .iter()
                    .filter(|(b, o)| b.el == "O" && *o == 1.0)
                    .map(|(b, _)| *b)
                    .collect();
                let kind = if oh.iter().any(|b| b.h != 0) {
                    "Säure"
                } else if !oh.is_empty() {
                    "Ester"
                } else if nb.iter().any(|(b, _)| b.el == "N") {
                    "Amid"
                } else if a.h != 0 {
                    "Aldehyd"
                } else {
                    "Keton"
                };
                put("C=O", kind);
            }
            if has("N", 3.0) {
                put("C≡N", "Nitril");
            }
            if has("C", 3.0) {
                put("C≡C", "Alkin");
            }
            if has("O", 1.0) {
                put("C–O", "Alkohol/Ether/Ester");
            }
        } else if a.el == "O" && a.h != 0 {
            put("O–H", "Alkohol/Säure/Phenol");
        } else if a.el == "N" {
            if nb.iter().filter(|(b, _)| b.el == "O").count() >= 2 {
                put("NO2", "Nitro");
            } else if a.h != 0 {
                put("N–H", "Amin/Amid");
            }
        }
    }
    Ok(out)
}

/// Port of `expected` (`aprogram/ir/structure.py:23`).
pub fn expected(smiles: Value) -> Result<Value, String> {
    expected_map(&smiles).map(Value::Object)
}

/// `g[key]` für ein dict wie Python, mit dessen Fehlern.
fn item<'a>(g: &'a Value, key: &str) -> Result<&'a Value, String> {
    match g {
        Value::Object(o) if !o.contains_key("$object") && float_of(g).is_none() => {
            o.get(key).ok_or_else(|| format!("KeyError: '{key}'"))
        }
        Value::String(_) => Err("TypeError: string indices must be integers, not 'str'".into()),
        Value::Array(_) => {
            Err("TypeError: list indices must be integers or slices, not str".into())
        }
        _ => Err(format!(
            "TypeError: '{}' object is not subscriptable",
            type_name(g)
        )),
    }
}

/// `a >= b` für Zahlen oder zwei Texte.
fn ge(a: &Value, b: &Value) -> Result<bool, String> {
    let num = |v: &Value| match v {
        Value::Bool(x) => Some(f64::from(u8::from(*x))),
        _ => float_of(v),
    };
    match (num(a), num(b), a, b) {
        (Some(x), Some(y), _, _) => Ok(x >= y),
        (_, _, Value::String(x), Value::String(y)) => Ok(x >= y),
        _ => Err(format!(
            "TypeError: '>=' not supported between instances of '{}' and '{}'",
            type_name(a),
            type_name(b)
        )),
    }
}

/// Port of `compare` (`aprogram/ir/structure.py:53`).
pub fn compare(smiles: Value, groups: Value, pmin: Option<Value>) -> Result<Vec<Value>, String> {
    let pmin = pmin.unwrap_or(json!(0.5));
    let exp = expected_map(&smiles)?;
    let mut found: Vec<&str> = vec![];
    for g in iterate(&groups)? {
        if !ge(item(&g, "p")?, &pmin)? {
            continue;
        }
        match item(&g, "group")? {
            Value::String(name) => {
                if let Some((_, ks)) = FOUND.iter().find(|(n, _)| n == name) {
                    found.extend(ks.iter());
                }
            }
            v @ (Value::Array(_) | Value::Object(_))
                if float_of(v).is_none() && v.get("$tuple").is_none() =>
            {
                return Err(format!("TypeError: unhashable type: '{}'", type_name(v)));
            }
            _ => {}
        }
    }
    let has = |k: &str| found.contains(&k);
    let xh = has("X–H");
    let mut rows = vec![];
    for k in KEYS {
        if let Some(d) = exp.get(k) {
            let ok = has(k) || (xh && (k == "O–H" || k == "N–H"));
            let status = if ok {
                "erwartet + gefunden"
            } else {
                "erwartet, aber fehlt"
            };
            rows.push(json!({"group": k, "detail": d, "status": status}));
        } else if has(k) {
            // C≡N und C≡C liegen beide bei 2100–2260 cm⁻¹: ist der Partner erwartet und gefunden, kein Befund
            let twin = match k {
                "C≡C" => Some("C≡N"),
                "C≡N" => Some("C≡C"),
                _ => None,
            };
            if twin.is_some_and(|t| exp.contains_key(t) && has(t)) {
                continue;
            }
            rows.push(json!({"group": k, "detail": "", "status": "unerwartet"}));
        }
    }
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erwartete_gruppen() {
        let e = expected(json!("CC(=O)O")).unwrap_or_default();
        assert_eq!(e["C=O"], "Säure");
        let e = expected(json!("CC(=O)N")).unwrap_or_default();
        assert_eq!(e["C=O"], "Amid");
        assert!(expected(json!("C(C")).is_err());
    }

    #[test]
    fn abgleich_mit_zwilling() {
        let g = json!([{"group": "Nitril", "p": 0.9}, {"group": "Alkin (C≡C)", "p": 0.9}]);
        let rows = compare(json!("N#Cc1ccccc1"), g, None).unwrap_or_default();
        assert!(rows.iter().all(|r| r["status"] != "unerwartet"));
        assert_eq!(rows.len(), 2);
    }
}
