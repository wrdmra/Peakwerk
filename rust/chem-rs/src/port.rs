//! Rust-Port von `aprogram/chem.py`: SMILES lesen (Leser in `rust/common`), Äquivalenzklassen, Summenformel, DBE
//! und erwartete 1H-/13C-Bereiche je Umgebung. Mol, Atom und Env kreuzen als `$object`-Dicts.

#![forbid(unsafe_code)]

use aprogram_common::smiles::{Atom as SAtom, parse_smiles as read_smiles, resolve};
use aprogram_common::{float_of, num, object, py_sort, truthy, type_name};
use serde_json::{Value, json};
use std::collections::BTreeMap;

const HALOGEN: [(&str, f64); 4] = [("F", 3.3), ("Cl", 2.2), ("Br", 1.9), ("I", 1.5)];

/// Atom, wie es aus einem Mol gelesen wird.
struct At {
    el: String,
    arom: bool,
    h: i64,
    nbrs: Vec<(usize, f64)>,
}

struct Mol {
    atoms: Vec<At>,
    classes: Vec<i64>,
}

fn attr<'a>(v: &'a Value, name: &str) -> Result<&'a Value, String> {
    v.get("$object")
        .and(v.get("attrs"))
        .and_then(|a| a.get(name))
        .ok_or_else(|| {
            format!(
                "AttributeError: '{}' object has no attribute '{name}'",
                type_name(v)
            )
        })
}

fn list(v: &Value) -> Result<&Vec<Value>, String> {
    match v {
        Value::Array(a) => Ok(a),
        Value::Object(o) => match o.get("$tuple") {
            Some(Value::Array(a)) => Ok(a),
            _ => Err(format!(
                "TypeError: '{}' object is not iterable",
                type_name(v)
            )),
        },
        _ => Err(format!(
            "TypeError: '{}' object is not iterable",
            type_name(v)
        )),
    }
}

fn int(v: &Value) -> Result<i64, String> {
    match v {
        Value::Bool(b) => Ok(i64::from(*b)),
        _ => v
            .as_i64()
            .ok_or_else(|| format!("TypeError: expected int, got '{}'", type_name(v))),
    }
}

fn read_mol(mol: &Value, need_classes: bool) -> Result<Mol, String> {
    let raw = list(attr(mol, "atoms")?)?;
    let n = raw.len();
    let mut atoms = vec![];
    for a in raw {
        let el = match attr(a, "el")? {
            Value::String(s) => s.clone(),
            v => {
                return Err(format!(
                    "TypeError: element must be str, not '{}'",
                    type_name(v)
                ));
            }
        };
        let mut nbrs = vec![];
        for p in list(attr(a, "nbrs")?)? {
            let p = list(p)?;
            let j = resolve(n, int(&p[0])? as isize)?;
            nbrs.push((j, float_of(&p[1]).unwrap_or(f64::NAN)));
        }
        atoms.push(At {
            el,
            arom: truthy(attr(a, "arom")?),
            h: int(attr(a, "h")?)?,
            nbrs,
        });
    }
    let classes = if need_classes {
        list(attr(mol, "classes")?)?
            .iter()
            .map(int)
            .collect::<Result<_, _>>()?
    } else {
        vec![]
    };
    Ok(Mol { atoms, classes })
}

// ------------------------------------------------------------------ SMILES und Klassen

/// `repr` eines floats, wie er als Bindungsordnung vorkommt.
fn frepr(x: f64) -> String {
    if x == x.trunc() && x.abs() < 1e16 {
        format!("{x:.1}")
    } else {
        format!("{x}")
    }
}

/// `_relabel`: Klasse = Rang des Schlüssels nach `repr`.
fn relabel(keys: &[String]) -> Vec<i64> {
    let ids: BTreeMap<&String, i64> = {
        let mut u: Vec<&String> = keys.iter().collect();
        u.sort();
        u.dedup();
        u.into_iter()
            .enumerate()
            .map(|(n, k)| (k, n as i64))
            .collect()
    };
    keys.iter().map(|k| ids[k]).collect()
}

fn count_distinct(v: &[i64]) -> usize {
    let mut s = v.to_vec();
    s.sort_unstable();
    s.dedup();
    s.len()
}

fn classes(atoms: &[SAtom]) -> Result<Vec<i64>, String> {
    let n = atoms.len();
    let key: Vec<String> = atoms
        .iter()
        .map(|a| {
            format!(
                "('{}', {}, {}, {})",
                a.el,
                if a.arom { "True" } else { "False" },
                a.h,
                a.nbrs.len()
            )
        })
        .collect();
    let mut cls = relabel(&key);
    loop {
        let mut keys = vec![];
        for (i, a) in atoms.iter().enumerate() {
            let mut nb: Vec<(f64, i64)> = vec![];
            for &(j, o) in &a.nbrs {
                nb.push((o, cls[resolve(n, j)?]));
            }
            nb.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            let items: Vec<String> = nb
                .iter()
                .map(|(o, c)| format!("({}, {c})", frepr(*o)))
                .collect();
            let tup = match items.len() {
                0 => "()".to_string(),
                1 => format!("({},)", items[0]),
                _ => format!("({})", items.join(", ")),
            };
            keys.push(format!("({}, {tup})", cls[i]));
        }
        let new = relabel(&keys);
        if count_distinct(&new) == count_distinct(&cls) {
            return Ok(cls);
        }
        cls = new;
    }
}

/// Port of `parse_smiles` (`aprogram/chem.py:34`).
pub fn parse_smiles(smiles: Value) -> Result<Value, String> {
    let Value::String(s) = &smiles else {
        return Err(format!(
            "AttributeError: '{}' object has no attribute 'strip'",
            type_name(&smiles)
        ));
    };
    let atoms = read_smiles(s)?;
    let cls = classes(&atoms)?;
    let out: Vec<Value> = atoms
        .iter()
        .map(|a| {
            let nbrs: Vec<Value> = a
                .nbrs
                .iter()
                .map(|&(j, o)| json!({"$tuple": [j, num(o)]}))
                .collect();
            object(
                "Atom",
                &[
                    ("el", json!(a.el)),
                    ("arom", json!(a.arom)),
                    ("h", json!(a.h)),
                    ("explicit_h", a.explicit_h.map_or(Value::Null, |h| json!(h))),
                    ("nbrs", json!(nbrs)),
                ],
            )
        })
        .collect();
    Ok(object(
        "Mol",
        &[("atoms", json!(out)), ("classes", json!(cls))],
    ))
}

// ------------------------------------------------------------------ Formel und Zählungen

/// Port of `formula` (`aprogram/chem.py:106`).
pub fn formula(mol: Value) -> Result<String, String> {
    let m = read_mol(&mol, false)?;
    let mut n: Vec<(String, i64)> = vec![];
    let mut add = |k: &str, v: i64| match n.iter_mut().find(|e| e.0 == k) {
        Some(e) => e.1 += v,
        None => n.push((k.to_string(), v)),
    };
    for a in &m.atoms {
        add(&a.el, 1);
        add("H", a.h);
    }
    let has_c = n.iter().any(|e| e.0 == "C");
    let mut rest: Vec<&(String, i64)> = n
        .iter()
        .filter(|e| !has_c || (e.0 != "C" && e.0 != "H"))
        .collect();
    rest.sort_by(|a, b| a.0.cmp(&b.0));
    let mut order: Vec<&(String, i64)> = vec![];
    if has_c {
        order.extend(n.iter().filter(|e| e.0 == "C"));
        order.extend(n.iter().filter(|e| e.0 == "H"));
    }
    order.extend(rest);
    Ok(order
        .iter()
        .filter(|e| e.1 != 0)
        .map(|(k, v)| if *v > 1 { format!("{k}{v}") } else { k.clone() })
        .collect())
}

fn count_in(m: &Mol, el: &Value) -> i64 {
    let is_h = el.as_str() == Some("H");
    m.atoms
        .iter()
        .map(|a| {
            if is_h {
                a.h
            } else {
                i64::from(el.as_str() == Some(a.el.as_str()))
            }
        })
        .sum()
}

/// Port of `count` (`aprogram/chem.py:116`).
pub fn count(mol: Value, el: Value) -> Result<i64, String> {
    Ok(count_in(&read_mol(&mol, false)?, &el))
}

/// Port of `visible_h` (`aprogram/chem.py:120`).
pub fn visible_h(mol: Value, exchange: Value) -> Result<i64, String> {
    let m = read_mol(&mol, false)?;
    let ex = truthy(&exchange);
    Ok(m.atoms
        .iter()
        .filter(|a| !(ex && matches!(a.el.as_str(), "O" | "N" | "S")))
        .map(|a| a.h)
        .sum())
}

/// Port of `dbe` (`aprogram/chem.py:126`).
pub fn dbe(mol: Value) -> Result<f64, String> {
    let m = read_mol(&mol, false)?;
    let c = |e: &str| count_in(&m, &json!(e));
    let x: i64 = HALOGEN.iter().map(|(e, _)| c(e)).sum();
    Ok((c("C") + 1) as f64 + (c("N") + c("P")) as f64 / 2.0 - (c("H") + x) as f64 / 2.0)
}

// ------------------------------------------------------------------ Umgebungen

/// Zahl, die in Python int oder float ist.
#[derive(Clone, Copy)]
enum N {
    I(i64),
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
            N::I(i) => json!(i),
            N::F(x) => json!({"$float": format!("{x:?}")}),
        }
    }
}

fn carbonyl(m: &Mol, i: usize) -> bool {
    m.atoms[i]
        .nbrs
        .iter()
        .any(|&(j, o)| m.atoms[j].el == "O" && o == 2.0)
}

fn label(m: &Mol, i: usize, nbrs: bool) -> String {
    let a = &m.atoms[i];
    let g = if a.arom && a.el == "C" {
        (if a.h != 0 { "ArCH" } else { "ArC" }).to_string()
    } else if a.el == "C" && carbonyl(m, i) {
        "C=O".into()
    } else if a.h != 0 {
        format!(
            "{}H{}",
            a.el,
            if a.h > 1 {
                a.h.to_string()
            } else {
                String::new()
            }
        )
    } else {
        a.el.clone()
    };
    if !nbrs {
        return g;
    }
    let mut others: Vec<String> = a.nbrs.iter().map(|&(j, _)| label(m, j, false)).collect();
    others.sort();
    others.dedup();
    if others.is_empty() {
        g
    } else {
        format!("{g} an {}", others.join(", "))
    }
}

fn effects(m: &Mol, i: usize) -> Vec<String> {
    let mut out = vec![];
    for &(j, _) in &m.atoms[i].nbrs {
        let b = &m.atoms[j];
        if b.el != "C" {
            out.push(b.el.clone());
        } else if b.arom {
            out.push("Ar".into());
        } else if carbonyl(m, j) {
            out.push("C=O".into());
        } else if b.nbrs.iter().any(|&(_, o)| o >= 2.0) {
            out.push("C=C".into());
        }
    }
    out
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

fn range_h(m: &Mol, i: usize) -> (N, N) {
    let a = &m.atoms[i];
    let hetero = a.arom
        && a.nbrs
            .iter()
            .any(|&(j, _)| m.atoms[j].arom && m.atoms[j].el != "C");
    if a.arom {
        return if hetero {
            (N::F(7.0), N::F(9.2))
        } else {
            (N::F(6.3), N::F(8.4))
        };
    }
    if carbonyl(m, i) {
        return (N::F(9.4), N::F(10.2));
    }
    if a.nbrs.iter().any(|&(_, o)| o == 3.0) {
        return (N::F(1.7), N::F(3.1));
    }
    if a.nbrs.iter().any(|&(_, o)| o == 2.0) {
        return (N::F(4.5), N::F(7.2));
    }
    let eff = effects(m, i);
    let inc = |e: &str| match e {
        "O" => 2.5,
        "N" => 1.5,
        "S" => 1.2,
        "Ar" => 1.3,
        "C=O" => 1.0,
        "C=C" => 0.8,
        _ => HALOGEN.iter().find(|h| h.0 == e).map_or(0.5, |h| h.1),
    };
    let base = match a.h {
        1 => 1.0,
        2 => 1.3,
        _ => 1.6,
    };
    let mid = base + py_sum(&eff.iter().map(|e| inc(e)).collect::<Vec<_>>());
    let tol = 0.7 + 0.2 * (eff.len() as f64 - 1.0).max(0.0);
    (N::F(mid - tol), N::F(mid + tol))
}

fn range_c(m: &Mol, i: usize) -> (N, N) {
    let a = &m.atoms[i];
    let i2 = |x: i64, y: i64| (N::I(x), N::I(y));
    if a.arom {
        return if a.h != 0 { i2(105, 160) } else { i2(118, 165) };
    }
    if carbonyl(m, i) {
        if a.nbrs
            .iter()
            .any(|&(j, o)| matches!(m.atoms[j].el.as_str(), "O" | "N") && o == 1.0)
        {
            return i2(155, 185);
        }
        return if a.h != 0 { i2(190, 205) } else { i2(195, 220) };
    }
    if a.nbrs.iter().any(|&(_, o)| o == 3.0) {
        return if a.nbrs.iter().any(|&(j, _)| m.atoms[j].el == "N") {
            i2(112, 125)
        } else {
            i2(65, 95)
        };
    }
    if a.nbrs.iter().any(|&(_, o)| o == 2.0) {
        return i2(100, 150);
    }
    let eff = effects(m, i);
    let inc = |e: &str| match e {
        "O" => 40,
        "N" => 28,
        "S" => 18,
        "F" => 65,
        "Cl" => 25,
        "Br" => 12,
        "I" => -10,
        "Ar" => 10,
        "C=O" | "C=C" => 5,
        _ => 0,
    };
    let nc = a
        .nbrs
        .iter()
        .filter(|&&(j, _)| m.atoms[j].el == "C")
        .count() as i64;
    let mid = 5 + 9 * nc + eff.iter().map(|e| inc(e)).sum::<i64>();
    let tol = 12 + 3 * eff.len() as i64;
    i2(mid - tol, mid + tol)
}

fn range_xh(m: &Mol, i: usize) -> (N, N) {
    let a = &m.atoms[i];
    let co = a.nbrs.iter().any(|&(j, _)| carbonyl(m, j));
    let arom = a.nbrs.iter().any(|&(j, _)| m.atoms[j].arom);
    let r = match a.el.as_str() {
        "O" if co => (9.0, 13.5),
        "O" if arom => (4.0, 8.0),
        "O" => (0.5, 5.5),
        "N" if co || a.arom => (5.0, 9.5),
        "N" => (0.5, 5.0),
        _ => (1.0, 4.0),
    };
    (N::F(r.0), N::F(r.1))
}

/// Port of `environments` (`aprogram/chem.py:230`).
pub fn environments(mol: Value, nucleus: Value) -> Result<Vec<Value>, String> {
    let mut m = read_mol(&mol, false)?;
    // `mol.classes` erst beim ersten passenden Atom, wie im Original
    if m.atoms.iter().any(|a| {
        if nucleus.as_str() == Some("13C") {
            a.el == "C"
        } else {
            a.h > 0
        }
    }) {
        m.classes = read_mol(&mol, true)?.classes;
    }
    let c13 = nucleus.as_str() == Some("13C");
    let mut groups: Vec<(i64, Vec<usize>)> = vec![];
    for (i, a) in m.atoms.iter().enumerate() {
        let take = if c13 { a.el == "C" } else { a.h > 0 };
        if take {
            let k = *m
                .classes
                .get(i)
                .ok_or("IndexError: list index out of range")?;
            match groups.iter_mut().find(|g| g.0 == k) {
                Some(g) => g.1.push(i),
                None => groups.push((k, vec![i])),
            }
        }
    }
    let mut out: Vec<(f64, Value)> = vec![];
    for (_, idx) in groups {
        let (i, a) = (idx[0], &m.atoms[idx[0]]);
        let (nuc, (lo, hi), n, nb, ex) = if c13 {
            ("13C", range_c(&m, i), idx.len() as i64, Value::Null, false)
        } else if a.el == "C" {
            let nb: i64 = a
                .nbrs
                .iter()
                .filter(|&&(j, _)| m.atoms[j].el == "C" && m.classes[j] != m.classes[i])
                .map(|&(j, _)| m.atoms[j].h)
                .sum();
            (
                "1H",
                range_h(&m, i),
                a.h * idx.len() as i64,
                json!(nb),
                false,
            )
        } else {
            (
                "1H",
                range_xh(&m, i),
                a.h * idx.len() as i64,
                Value::Null,
                true,
            )
        };
        let env = object(
            "Env",
            &[
                ("nucleus", json!(nuc)),
                ("label", json!(label(&m, i, true))),
                ("n", json!(n)),
                ("lo", lo.val()),
                ("hi", hi.val()),
                ("nb", nb),
                ("exchangeable", json!(ex)),
                ("atoms", json!({"$tuple": idx})),
            ],
        );
        out.push((-(lo.f() + hi.f()), env));
    }
    let order = py_sort(&out.iter().map(|e| e.0).collect::<Vec<_>>());
    Ok(order.into_iter().map(|k| out[k].1.clone()).collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ibuprofen() {
        let m = parse_smiles(json!("CC(C)Cc1ccc(cc1)C(C)C(=O)O")).unwrap_or_default();
        assert_eq!(formula(m.clone()).unwrap_or_default(), "C13H18O2");
        assert_eq!(dbe(m.clone()).unwrap_or_default(), 5.0);
        assert!(!environments(m, json!("13C")).unwrap_or_default().is_empty());
    }
}
