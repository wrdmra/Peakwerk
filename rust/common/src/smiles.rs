//! Port von `peakwerk/chem.py::parse_smiles` (ohne Äquivalenzklassen): gleiche Zerlegung per Regex, gleiche
//! Fehler, negative Indizes wie Python-Listen.

use regex::Regex;
use std::sync::LazyLock;

static ATOM: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"\[(\d*)([A-Z][a-z]?|[cnops])(@*)(?:H(\d*))?([+-]+\d*)?(?::\d+)?\]|Cl|Br|[BCNOPSFI]|[cnops]|%\d\d|\d|[-=#:/\().]")
        .unwrap_or_else(|_| unreachable!("fester, gültiger Ausdruck"))
});

static DIGIT: LazyLock<Regex> = LazyLock::new(|| {
    Regex::new(r"^\d$").unwrap_or_else(|_| unreachable!("fester, gültiger Ausdruck"))
});

const VALENCE: [(&str, &[i64]); 10] = [
    ("B", &[3]),
    ("C", &[4]),
    ("N", &[3, 5]),
    ("O", &[2]),
    ("P", &[3, 5]),
    ("S", &[2, 4, 6]),
    ("F", &[1]),
    ("Cl", &[1]),
    ("Br", &[1]),
    ("I", &[1]),
];

#[derive(Clone, Debug, PartialEq)]
pub struct Atom {
    pub el: String,
    pub arom: bool,
    pub h: i64,
    pub explicit_h: Option<i64>,
    /// (Index wie gespeichert, auch -1; Bindungsordnung, aromatisch 1.5)
    pub nbrs: Vec<(isize, f64)>,
}

/// Python-Listenindex: -1 ist das letzte Element.
pub fn resolve(len: usize, i: isize) -> Result<usize, String> {
    let r = if i < 0 { len as isize + i } else { i };
    if r < 0 || r as usize >= len {
        return Err("IndexError: list index out of range".into());
    }
    Ok(r as usize)
}

fn valence(el: &str) -> Option<&'static [i64]> {
    VALENCE.iter().find(|(e, _)| *e == el).map(|(_, v)| *v)
}

/// `int("…")` für Dezimalziffern beliebiger Schrift (Pythons `\d` und `int` kennen alle).
fn py_int(s: &str) -> i64 {
    let digit = |c: char| -> i64 {
        if let Some(d) = c.to_digit(10) {
            return i64::from(d);
        }
        let is_nd = |cp: u32| {
            char::from_u32(cp).is_some_and(|c| DIGIT.is_match(c.encode_utf8(&mut [0; 4])))
        };
        let mut first = c as u32;
        while first > 0 && is_nd(first - 1) {
            first -= 1;
        }
        i64::from((c as u32 - first) % 10)
    };
    s.chars().fold(0, |n, c| n * 10 + digit(c))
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

/// Für Fehlermeldungen; shortcut: ohne Pythons Escape-Regeln, verglichen wird nur die Fehlerklasse.
fn repr(s: &str) -> String {
    format!("'{s}'")
}

pub fn parse_smiles(smiles: &str) -> Result<Vec<Atom>, String> {
    let s = crate::py_strip(smiles);
    let toks: Vec<regex::Captures> = ATOM.captures_iter(s).collect();
    if s.is_empty()
        || toks
            .iter()
            .map(|m| m.get(0).map_or("", |x| x.as_str()))
            .collect::<String>()
            != s
    {
        return Err(format!("ValueError: SMILES nicht lesbar: {}", repr(smiles)));
    }
    let mut atoms: Vec<Atom> = vec![];
    let mut stack: Vec<isize> = vec![];
    let mut rings: Vec<(String, isize, Option<f64>)> = vec![];
    let (mut prev, mut bond): (isize, Option<f64>) = (-1, None);
    let link =
        |atoms: &mut Vec<Atom>, a: isize, b: isize, order: Option<f64>| -> Result<(), String> {
            let (ia, ib) = (resolve(atoms.len(), a)?, resolve(atoms.len(), b)?);
            let o = order.unwrap_or(if atoms[ia].arom && atoms[ib].arom {
                1.5
            } else {
                1.0
            });
            atoms[ia].nbrs.push((b, o));
            atoms[ib].nbrs.push((a, o));
            Ok(())
        };
    for m in &toks {
        let t = m.get(0).map_or("", |x| x.as_str());
        match t {
            "-" | "=" | "#" | ":" => {
                bond = Some(match t {
                    "-" => 1.0,
                    "=" => 2.0,
                    "#" => 3.0,
                    _ => 1.5,
                });
            }
            "/" | "\\" => {}
            "." => prev = -1,
            "(" => stack.push(prev),
            ")" => prev = stack.pop().ok_or("IndexError: pop from empty list")?,
            _ if t.starts_with('%') || t.starts_with(|c: char| c.is_ascii_digit()) => {
                if let Some(k) = rings.iter().position(|r| r.0 == t) {
                    let (_, j, ob) = rings.remove(k);
                    link(&mut atoms, prev, j, bond.or(ob))?;
                } else {
                    rings.push((t.to_string(), prev, bond));
                }
                bond = None;
            }
            _ => {
                let a = if t.starts_with('[') {
                    let sym = m.get(2).map_or("", |x| x.as_str());
                    let h = m.get(4).map(|x| {
                        if x.as_str().is_empty() {
                            1
                        } else {
                            py_int(x.as_str())
                        }
                    });
                    Atom {
                        el: capitalize(sym),
                        arom: sym.chars().all(|c| c.is_lowercase()),
                        h: 0,
                        explicit_h: Some(h.unwrap_or(0)),
                        nbrs: vec![],
                    }
                } else {
                    let lower =
                        t.chars().any(char::is_lowercase) && !t.chars().any(char::is_uppercase);
                    Atom {
                        el: capitalize(t),
                        arom: lower,
                        h: 0,
                        explicit_h: None,
                        nbrs: vec![],
                    }
                };
                if valence(&a.el).is_none() {
                    return Err(format!("ValueError: Element nicht unterstützt: {}", a.el));
                }
                atoms.push(a);
                let last = atoms.len() as isize - 1;
                if prev >= 0 {
                    link(&mut atoms, prev, last, bond)?;
                }
                (prev, bond) = (last, None);
            }
        }
    }
    if !rings.is_empty() || !stack.is_empty() || atoms.is_empty() {
        return Err(format!(
            "ValueError: SMILES nicht lesbar (Ring/Klammer offen): {}",
            repr(smiles)
        ));
    }
    for a in &mut atoms {
        a.h = match a.explicit_h {
            Some(h) => h,
            None => {
                let used = a.nbrs.iter().map(|n| n.1).sum::<f64>() as i64;
                let vals = valence(&a.el).unwrap_or(&[0]);
                let v = vals
                    .iter()
                    .copied()
                    .find(|&v| v >= used)
                    .unwrap_or(vals[vals.len() - 1]);
                (v - used).max(0)
            }
        };
    }
    Ok(atoms)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn essigsaeure_und_benzol() {
        let a = parse_smiles("CC(=O)O").unwrap_or_default();
        assert_eq!(a.iter().map(|x| x.h).collect::<Vec<_>>(), vec![3, 0, 0, 1]);
        let b = parse_smiles("c1ccccc1").unwrap_or_default();
        assert!(b.iter().all(|x| x.arom && x.h == 1));
        assert!(
            parse_smiles("C(C").is_err()
                && parse_smiles("C)C").is_err()
                && parse_smiles("").is_err()
        );
        assert_eq!(py_int("٣٤"), 34);
    }
}
