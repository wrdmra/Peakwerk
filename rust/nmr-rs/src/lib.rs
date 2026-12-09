//! Python bindings for `aprogram/nmr/core.py`: generated from the signatures in `port.rs` by rust-anything.
//! Regenerate with `rust-anything refresh` after changing them.

#![allow(clippy::too_many_arguments)]
// Without the module (a front door links the crate as a plain library) nothing calls these.
#![cfg_attr(not(feature = "python-module"), allow(dead_code, unused_imports))]

use pyo3::prelude::*;

pub mod js;
pub mod port;
pub mod pyconv;
pub mod pynum;

#[allow(unused_imports)]
use pynum::Num;

fn error(message: String) -> PyErr {
    use pyo3::exceptions as e;
    const ORIGINAL_PACKAGES: &[&str] = &["aprogram"];
    /// The subclass that prints the message, made once per original class and kept, so every raise
    /// of the class gives the same type. It pickles through `_unpickled_error`, since pickle looks the
    /// name up and finds the original.
    fn printing<'py>(
        py: Python<'py>,
        class: &Bound<'py, pyo3::types::PyType>,
        base_str: &Bound<'py, PyAny>,
    ) -> Option<Bound<'py, pyo3::types::PyType>> {
        static MADE: pyo3::sync::PyOnceLock<Py<pyo3::types::PyDict>> =
            pyo3::sync::PyOnceLock::new();
        let made = MADE
            .get_or_init(py, || pyo3::types::PyDict::new(py).unbind())
            .bind(py);
        if let Ok(Some(found)) = made.get_item(class) {
            return found.cast_into().ok();
        }
        let attrs = pyo3::types::PyDict::new(py);
        attrs.set_item("__str__", base_str).ok()?;
        for key in ["__module__", "__qualname__", "__doc__"] {
            attrs.set_item(key, class.getattr(key).ok()?).ok()?;
        }
        static REDUCE: pyo3::sync::PyOnceLock<Option<Py<PyAny>>> = pyo3::sync::PyOnceLock::new();
        let reduce = REDUCE.get_or_init(py, || {
            let rebuild = NATIVE.get(py)?.bind(py).getattr("_unpickled_error").ok()?;
            let globals = pyo3::types::PyDict::new(py);
            py.run(
                cr"
def make(rebuild):
    def __reduce__(self):
        kind = f'{type(self).__module__}.{type(self).__name__}'
        state = getattr(self, '__dict__', None)
        return (rebuild, (kind, str(self)), state) if state else (rebuild, (kind, str(self)))
    return __reduce__
",
                Some(&globals),
                None,
            )
            .ok()?;
            Some(
                globals
                    .get_item("make")
                    .ok()??
                    .call1((rebuild,))
                    .ok()?
                    .unbind(),
            )
        });
        if let Some(reduce) = reduce {
            attrs.set_item("__reduce__", reduce.bind(py)).ok()?;
        }
        let built = py
            .import("builtins")
            .ok()?
            .getattr("type")
            .ok()?
            .call1((class.name().ok()?, (class,), attrs))
            .ok()?;
        let kept = made
            .call_method1("setdefault", (class, &built))
            .unwrap_or(built);
        kept.cast_into().ok()
    }
    /// The class made without running its `__init__`, for a constructor that takes other arguments
    /// than the message (or none): `__new__` keeps the message as the exception's `args`. A class
    /// whose own `__str__` reads what its `__init__` would have set is raised through a subclass of
    /// the same name and module that prints the message, so `except` on the class still catches it.
    fn without_init<'py>(
        py: Python<'py>,
        class: &Bound<'py, pyo3::types::PyType>,
        text: &str,
    ) -> Option<Bound<'py, PyAny>> {
        let builtins = py.import("builtins").ok()?;
        let base_str = builtins
            .getattr("BaseException")
            .ok()?
            .getattr("__str__")
            .ok()?;
        let target = if class.getattr("__str__").ok()?.is(&base_str) {
            class.clone()
        } else {
            printing(py, class, &base_str)?
        };
        let value = target.call_method1("__new__", (&target, text)).ok()?;
        // A `__new__` of the class's own may hand back another object: leave that one alone.
        if !value.is_instance(class).ok()? {
            return None;
        }
        // It may also drop its arguments: the message goes in `args` either way, through
        // `BaseException.args` itself, since the class may override `__setattr__`.
        builtins
            .getattr("BaseException")
            .ok()?
            .getattr("args")
            .ok()?
            .call_method1("__set__", (&value, (text,)))
            .ok()?;
        Some(value)
    }
    /// `Err("Kind: text")` for a `Kind` the match below does not know: a built-in exception's name or
    /// `package.module.Class`, called with the text, or made without its `__init__` when that takes
    /// other arguments. None when it names no `Exception` subclass or no instance can be made.
    fn named_error(kind: &str, text: &str) -> Option<PyErr> {
        Python::attach(|py| {
            // Each dotted part must be a Python identifier, by Python's own rules (`str.isidentifier`).
            let identifier = |part: &str| {
                pyo3::types::PyString::new(py, part)
                    .call_method0("isidentifier")
                    .and_then(|ok| ok.extract::<bool>())
                    .unwrap_or(false)
            };
            if !kind.split('.').all(identifier) {
                return None;
            }
            let (module, name) = kind.rsplit_once('.').unwrap_or(("builtins", kind));
            let target_mod = if module == "builtins" {
                py.import("builtins").ok()?.into_any()
            } else {
                let sys_modules = py.import("sys").ok()?.getattr("modules").ok()?;
                let top = module.split('.').next().unwrap_or(module);
                match sys_modules.get_item(module) {
                    Ok(loaded) => loaded,
                    Err(_) if ORIGINAL_PACKAGES.contains(&top) => {
                        py.import(module).ok()?.into_any()
                    }
                    Err(_) => return None,
                }
            };
            let class = target_mod.getattr(name).ok()?;
            let class = class.cast_into::<pyo3::types::PyType>().ok()?;
            if !class
                .is_subclass_of::<pyo3::exceptions::PyException>()
                .ok()?
            {
                return None;
            }
            let value = match class.call1((text,)) {
                Ok(value) if value.is_instance(&class).ok()? => value,
                _ => without_init(py, &class, text)?,
            };
            Some(PyErr::from_value(value))
        })
    }
    let (kind, text) = message.split_once(": ").unwrap_or(("", message.as_str()));
    let text = text.to_string();
    match kind {
        "TypeError" => e::PyTypeError::new_err(text),
        "KeyError" => e::PyKeyError::new_err(text),
        "IndexError" => e::PyIndexError::new_err(text),
        "OverflowError" => e::PyOverflowError::new_err(text),
        "ZeroDivisionError" => e::PyZeroDivisionError::new_err(text),
        "AttributeError" => e::PyAttributeError::new_err(text),
        "RuntimeError" => e::PyRuntimeError::new_err(text),
        "NotImplementedError" => e::PyNotImplementedError::new_err(text),
        "LookupError" => e::PyLookupError::new_err(text),
        "ArithmeticError" => e::PyArithmeticError::new_err(text),
        "UnicodeError" => e::PyUnicodeError::new_err(text),
        "ValueError" => e::PyValueError::new_err(text),
        _ => named_error(kind, &text).unwrap_or_else(|| e::PyValueError::new_err(message)),
    }
}

/// The native module, kept so `error()` can name `_unpickled_error` for pickle.
static NATIVE: pyo3::sync::PyOnceLock<Py<PyModule>> = pyo3::sync::PyOnceLock::new();

/// What unpickling (or copying) an error of an original class calls: the error `error()` raises
/// for `kind: text`.
#[pyfunction]
#[pyo3(name = "_unpickled_error")]
fn unpickled_error(py: Python<'_>, kind: &str, text: &str) -> Py<PyAny> {
    error(format!("{kind}: {text}"))
        .value(py)
        .clone()
        .into_any()
        .unbind()
}

mod py_str {
    use pyo3::prelude::*;
    use pyo3::types::PyString;

    fn lone(obj: &Bound<'_, PyAny>) -> bool {
        obj.is_instance_of::<PyString>() && obj.extract::<String>().is_err()
    }

    fn refused(name: &str) -> PyErr {
        pyo3::exceptions::PyTypeError::new_err(format!(
            "argument '{name}': str holds a lone surrogate, which a Rust String cannot hold"
        ))
    }

    #[allow(dead_code)]
    fn one(obj: &Bound<'_, PyAny>, name: &str) -> PyResult<String> {
        obj.extract::<String>()
            .map_err(|e| if lone(obj) { refused(name) } else { e })
    }

    #[allow(dead_code)]
    fn optional(obj: &Bound<'_, PyAny>, name: &str) -> PyResult<Option<String>> {
        if obj.is_none() {
            Ok(None)
        } else {
            one(obj, name).map(Some)
        }
    }

    #[allow(dead_code)]
    fn list(obj: &Bound<'_, PyAny>, name: &str) -> PyResult<Vec<String>> {
        obj.extract::<Vec<String>>().map_err(|e| {
            let holds_lone = !obj.is_instance_of::<PyString>()
                && obj
                    .try_iter()
                    .is_ok_and(|items| items.flatten().any(|x| lone(&x)));
            if holds_lone { refused(name) } else { e }
        })
    }

    pub fn optional_name(obj: &Bound<'_, PyAny>) -> PyResult<Option<String>> {
        optional(obj, "name")
    }
}

fn solvent_key_inner(name: Option<String>) -> Result<Option<String>, String> {
    let out = port::solvent_key(name)?;
    Ok(out)
}

/// `solvent_key`.
#[pyfunction]
#[pyo3(name = "solvent_key", signature = (name))]
fn solvent_key(
    #[pyo3(from_py_with = crate::py_str::optional_name)] name: Option<String>,
) -> PyResult<Option<String>> {
    solvent_key_inner(name).map_err(error)
}

fn qnmr_content_inner(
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
    let out = port::qnmr_content(i_a, n_a, mw_a, w_a, i_s, n_s, mw_s, w_s, p_s)?;
    Ok(out)
}

/// `qnmr_content`.
#[pyfunction]
#[pyo3(name = "qnmr_content", signature = (i_a, n_a, mw_a, w_a, i_s, n_s, mw_s, w_s, p_s=100.0))]
fn qnmr_content(
    i_a: f64,
    n_a: f64,
    mw_a: f64,
    w_a: f64,
    i_s: f64,
    n_s: f64,
    mw_s: f64,
    w_s: f64,
    p_s: f64,
) -> PyResult<f64> {
    qnmr_content_inner(i_a, n_a, mw_a, w_a, i_s, n_s, mw_s, w_s, p_s).map_err(error)
}

fn stick_lines_inner(m: Bound<'_, PyAny>) -> Result<Vec<serde_json::Value>, String> {
    let m: serde_json::Value = crate::pyconv::FromPy::from_py(&m)?;
    let out = port::stick_lines(m)?;
    Ok(out)
}

/// `stick_lines`.
#[pyfunction]
#[pyo3(name = "stick_lines", signature = (m))]
fn stick_lines(py: Python<'_>, m: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    stick_lines_inner(m)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn saturation_loss_inner(
    flip_deg: f64,
    tr: Bound<'_, PyAny>,
    t1_slow: Option<Bound<'_, PyAny>>,
    t1_fast: Option<Bound<'_, PyAny>>,
) -> Result<f64, String> {
    let tr: serde_json::Value = crate::pyconv::FromPy::from_py(&tr)?;
    let t1_slow: Option<serde_json::Value> = match &t1_slow {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let t1_fast: Option<serde_json::Value> = match &t1_fast {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::saturation_loss(flip_deg, tr, t1_slow, t1_fast)?;
    Ok(out)
}

/// `saturation_loss`.
#[pyfunction]
#[pyo3(name = "saturation_loss", signature = (flip_deg, tr, t1_slow=None, t1_fast=None))]
fn saturation_loss(
    flip_deg: f64,
    tr: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] t1_slow: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] t1_fast: Option<Bound<'_, PyAny>>,
) -> PyResult<f64> {
    saturation_loss_inner(flip_deg, tr, t1_slow, t1_fast).map_err(error)
}

fn proton_unit_inner(integrals: Vec<f64>, total_h: Option<i64>) -> Result<f64, String> {
    let out = port::proton_unit(integrals, total_h)?;
    Ok(out)
}

/// `proton_unit`.
#[pyfunction]
#[pyo3(name = "proton_unit", signature = (integrals, total_h=None))]
fn proton_unit(integrals: Vec<f64>, total_h: Option<i64>) -> PyResult<f64> {
    proton_unit_inner(integrals, total_h).map_err(error)
}

#[cfg(feature = "python-module")]
#[pymodule]
#[pyo3(name = "_native")]
fn native_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let _ = crate::NATIVE.set(m.py(), m.clone().unbind());
    m.add_function(wrap_pyfunction!(crate::unpickled_error, m)?)?;
    m.add_function(wrap_pyfunction!(crate::solvent_key, m)?)?;
    m.add_function(wrap_pyfunction!(crate::qnmr_content, m)?)?;
    m.add_function(wrap_pyfunction!(crate::stick_lines, m)?)?;
    m.add_function(wrap_pyfunction!(crate::saturation_loss, m)?)?;
    m.add_function(wrap_pyfunction!(crate::proton_unit, m)?)?;
    Ok(())
}
