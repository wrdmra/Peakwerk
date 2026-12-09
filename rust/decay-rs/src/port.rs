//! Rust-Port von `aprogram/decay/core.py`: Raten kr/knr, Experimentalzeilen für Lebensdauer und Stern–Volmer.
//! `fit` und `stern_volmer` bleiben Python (numpy-Felder, ADR-011; scipys TRF-Endpunkt siehe Bericht).

#![forbid(unsafe_code)]

use aprogram_common::{float_of, fmt, iterate, num, py_str, py_strip, truthy, type_name};
use serde_json::{Value, json};

/// Zahl in einer Python-Rechnung (bool zählt als int).
fn pynum(v: &Value) -> Option<f64> {
    match v {
        Value::Bool(b) => Some(f64::from(u8::from(*b))),
        _ => float_of(v),
    }
}

fn need(v: &Value, op: &str) -> Result<f64, String> {
    pynum(v).ok_or_else(|| {
        format!(
            "TypeError: unsupported operand type(s) for {op}: '{}' and 'float'",
            type_name(v)
        )
    })
}

/// `UNITS[unit]`.
fn unit_factor(unit: &Value) -> Result<f64, String> {
    match unit {
        Value::String(s) => match s.as_str() {
            "ps" => Ok(1e-12),
            "ns" => Ok(1e-9),
            "µs" => Ok(1e-6),
            "ms" => Ok(1e-3),
            _ => Err(format!("KeyError: '{s}'")),
        },
        Value::Array(_) => Err("TypeError: unhashable type: 'list'".into()),
        Value::Object(o) if !o.contains_key("$tuple") && float_of(unit).is_none() => {
            Err(format!("TypeError: unhashable type: '{}'", type_name(unit)))
        }
        _ => Err(format!("KeyError: {}", py_str(unit))),
    }
}

fn div(a: f64, b: f64) -> Result<f64, String> {
    if b == 0.0 {
        Err("ZeroDivisionError: float division by zero".into())
    } else {
        Ok(a / b)
    }
}

fn rates_f(tau: &Value, phi: &Value, unit: &Value) -> Result<(f64, f64), String> {
    let f = unit_factor(unit)?;
    let s = need(tau, "*")? * f;
    let phi = need(phi, "/")?;
    Ok((div(phi, s)?, div(1.0 - phi, s)?))
}

/// Port of `rates` (`aprogram/decay/core.py:121`).
pub fn rates(tau: Value, phi: Value, unit: Option<Value>) -> Result<Value, String> {
    let (kr, knr) = rates_f(&tau, &phi, &unit.unwrap_or(json!("ns")))?;
    Ok(json!({"$tuple": [num(kr), num(knr)]}))
}

/// Pythons `f"{x:.{p}g}"`.
fn fmt_g(x: f64, p: usize) -> String {
    if x.is_nan() {
        return "nan".into();
    }
    if x.is_infinite() {
        return (if x > 0.0 { "inf" } else { "-inf" }).into();
    }
    if x == 0.0 {
        return (if x.is_sign_negative() { "-0" } else { "0" }).into();
    }
    let p = p.max(1);
    let s = format!("{x:.*e}", p - 1);
    let (m, ex) = s.split_once('e').unwrap_or((&s, "0"));
    let ex: i32 = ex.parse().unwrap_or(0);
    let strip = |t: &str| {
        if t.contains('.') {
            t.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            t.to_string()
        }
    };
    if ex >= -4 && ex < p as i32 {
        strip(&format!("{x:.*}", (p as i32 - 1 - ex) as usize))
    } else {
        format!(
            "{}e{}{:02}",
            strip(m),
            if ex < 0 { '-' } else { '+' },
            ex.abs()
        )
    }
}

/// `f"{v:<spec>}"` für Zahlen: str → ValueError, None und andere → TypeError.
fn format_num(v: &Value, code: char) -> Result<f64, String> {
    match v {
        Value::String(_) => Err(format!(
            "ValueError: Unknown format code '{code}' for object of type 'str'"
        )),
        _ => pynum(v).ok_or_else(|| {
            format!(
                "TypeError: unsupported format string passed to {}.__format__",
                type_name(v)
            )
        }),
    }
}

/// `_sci`: '2.5 × 10^2'.
fn sci(x: f64) -> Result<String, String> {
    let e: i64 = if x == 0.0 {
        0
    } else {
        let l = x.abs().log10().floor();
        if l.is_nan() {
            return Err("ValueError: cannot convert float NaN to integer".into());
        }
        if l.is_infinite() {
            return Err("OverflowError: cannot convert float infinity to integer".into());
        }
        l as i64
    };
    // 10**e: ganze Zahl (exakt nach float) bzw. C-pow für negative e
    let p = if e >= 0 {
        format!("1e{e}").parse::<f64>().unwrap_or(f64::INFINITY)
    } else {
        10f64.powf(e as f64)
    };
    Ok(format!("{} × 10^{e}", fmt(div(x, p)?, 1)))
}

/// `obj.<name>`.
fn attr(p: &Value, name: &str) -> Result<Value, String> {
    p.get("$object")
        .and(p.get("attrs"))
        .and_then(|a| a.get(name))
        .map(|v| {
            if v.get("$undefined").is_some() {
                Value::Null
            } else {
                v.clone()
            }
        })
        .ok_or_else(|| {
            format!(
                "AttributeError: '{}' object has no attribute '{name}'",
                type_name(p)
            )
        })
}

/// `sum(...)` über floats: CPython (ab 3.12) addiert mit Neumaier-Kompensation.
fn py_sum(xs: &[f64]) -> f64 {
    let (mut s, mut c) = (0.0f64, 0.0f64);
    for &x in xs {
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

fn nums(v: &Value) -> Result<Vec<f64>, String> {
    iterate(v)?.iter().map(|x| need(x, "*")).collect()
}

/// `f.taus`, `f.amps`, `f.fractions`, `f.tau_amp` der Datenklasse Fit.
fn fit_parts(f: &Value) -> Result<(Vec<Value>, Vec<f64>, f64), String> {
    let taus_v = iterate(&attr(f, "taus")?)?;
    let amps_v = attr(f, "amps")?;
    let (amps, taus) = (nums(&amps_v)?, nums(&json!(taus_v))?);
    let at: Vec<f64> = amps.iter().zip(&taus).map(|(a, t)| a * t).collect();
    let s = py_sum(&at);
    let fr = at
        .iter()
        .map(|x| if s != 0.0 { x / s } else { 0.0 })
        .collect();
    let sa = py_sum(&amps);
    let den = if sa.is_nan() || sa >= 1e-300 {
        sa
    } else {
        1e-300
    };
    Ok((taus_v, fr, div(s, den)?))
}

/// Port of `exp_line` (`aprogram/decay/core.py:134`).
pub fn exp_line(
    f: Option<Value>,
    unit: Option<Value>,
    lam_ex: Option<Value>,
    lam_em: Option<Value>,
    solvent: Option<Value>,
    phi: Option<Value>,
) -> Result<String, String> {
    let f = f.unwrap_or(Value::Null);
    if f.is_null() {
        return Ok(String::new());
    }
    let unit = unit.unwrap_or(json!("ns"));
    let (lam_ex, lam_em) = (lam_ex.unwrap_or(json!(0.0)), lam_em.unwrap_or(json!(0.0)));
    let solvent = solvent.unwrap_or(json!(""));
    let phi = phi.unwrap_or(Value::Null);
    let lam = |v: &Value, name: &str| -> Result<String, String> {
        Ok(if truthy(v) {
            format!("{name} = {} nm", fmt(format_num(v, 'f')?, 0))
        } else {
            String::new()
        })
    };
    let Value::String(sol) = &solvent else {
        lam(&lam_ex, "")?;
        lam(&lam_em, "")?;
        return Err(format!(
            "AttributeError: '{}' object has no attribute 'strip'",
            type_name(&solvent)
        ));
    };
    let cond: Vec<String> = [
        lam(&lam_ex, "λex")?,
        lam(&lam_em, "λem")?,
        py_strip(sol).to_string(),
    ]
    .into_iter()
    .filter(|x| !x.is_empty())
    .collect();
    let u = py_str(&unit);
    let taus = iterate(&attr(&f, "taus")?)?;
    let mut s = if taus.len() == 1 {
        format!("τ = {} {u}", fmt_g(format_num(&taus[0], 'g')?, 3))
    } else {
        let (taus, fr, tau_amp) = fit_parts(&f)?;
        let mut parts = vec![];
        for (k, (t, fr)) in taus.iter().zip(fr).enumerate() {
            parts.push(format!(
                "τ{} = {} {u} ({}%)",
                k + 1,
                fmt_g(format_num(t, 'g')?, 3),
                fmt(100.0 * fr, 0)
            ));
        }
        format!("{}, τav = {} {u}", parts.join(", "), fmt_g(tau_amp, 3))
    };
    if !cond.is_empty() {
        s += &format!(" ({})", cond.join(", "));
    }
    if truthy(&phi) {
        let (_, _, tau_amp) = fit_parts(&f)?;
        let (kr, knr) = rates_f(&num(tau_amp), &phi, &unit)?;
        s += &format!("; kr = {} s−1, knr = {} s−1", sci(kr)?, sci(knr)?);
    }
    Ok(s)
}

/// Port of `sv_line` (`aprogram/decay/core.py:180`).
pub fn sv_line(
    sv: Option<Value>,
    tau0: Option<Value>,
    unit: Option<Value>,
    dynamic: Option<Value>,
) -> Result<String, String> {
    let sv = sv.unwrap_or(Value::Null);
    if sv.is_null() {
        return Ok(String::new());
    }
    let tau0 = tau0.unwrap_or(Value::Null);
    let unit = unit.unwrap_or(json!("ns"));
    let ksv_v = attr(&sv, "ksv")?;
    let ksv = need(&ksv_v, "/")?;
    let mut s = format!("KSV = {} M−1", sci(ksv)?);
    if truthy(&tau0) {
        let d = need(&tau0, "*")? * unit_factor(&unit)?;
        s += &format!(", kq = {} M−1 s−1", sci(div(ksv, d)?)?);
    }
    let kind = if truthy(&dynamic.unwrap_or(json!(false))) {
        "τ0/τ"
    } else {
        "I0/I"
    };
    Ok(s + &format!(" (Stern–Volmer, {kind})"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formate_wie_python() {
        assert_eq!(fmt_g(3.04567, 3), "3.05");
        assert_eq!(fmt_g(1234.0, 3), "1.23e+03");
        assert_eq!(fmt_g(0.5, 3), "0.5");
        assert_eq!(sci(250.0).as_deref(), Ok("2.5 × 10^2"));
        assert_eq!(sci(5e10).as_deref(), Ok("5.0 × 10^10"));
        assert_eq!(py_sum(&[0.1, 0.2, 0.3]), 0.6);
    }

    #[test]
    fn zeile_mit_raten() {
        let f = json!({"$object": "Fit", "attrs": {"taus": [4.0], "amps": [1.0]}});
        let line = exp_line(
            Some(f),
            None,
            Some(json!(375)),
            None,
            None,
            Some(json!(0.4)),
        );
        assert_eq!(
            line.as_deref(),
            Ok("τ = 4 ns (λex = 375 nm); kr = 1.0 × 10^8 s−1, knr = 1.5 × 10^8 s−1")
        );
    }
}
