//! Rust-Port von `experiment_type` aus `aprogram/nmr/core2d.py`: 2D-Experimenttyp aus dem Pulsprogramm.
//! Laden, Projektionen und Kreuzpeaks arbeiten auf numpy-Feldern und bleiben Python.

#![forbid(unsafe_code)]

const KEYS: [(&str, &str); 9] = [
    ("cosy", "COSY"),
    ("tocsy", "TOCSY"),
    ("mlev", "TOCSY"),
    ("dipsi", "TOCSY"),
    ("noesy", "NOESY"),
    ("roesy", "ROESY"),
    ("hmbc", "HMBC"),
    ("hsqc", "HSQC"),
    ("hmqc", "HMQC"),
];

/// Port of `experiment_type` (`aprogram/nmr/core2d.py:19`).
pub fn experiment_type(pulprog: String, f1: String, f2: String) -> Result<String, String> {
    let p = pulprog.to_lowercase();
    if let Some((_, name)) = KEYS.iter().find(|(k, _)| p.contains(k)) {
        return Ok((*name).into());
    }
    Ok(if f1 != f2 {
        if p.contains("lr") || p.contains("lplrnd") {
            "HMBC"
        } else {
            "HSQC"
        }
    } else {
        "2D"
    }
    .into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn typen() {
        let t = |p: &str, a: &str, b: &str| {
            experiment_type(p.into(), a.into(), b.into()).unwrap_or_default()
        };
        assert_eq!(t("hsqcedetgpsisp2.3", "13C", "1H"), "HSQC");
        assert_eq!(t("inv4gplplrndqf", "13C", "1H"), "HMBC");
        assert_eq!(t("zg", "1H", "1H"), "2D");
    }
}
