//! Python bindings for `aprogram/decay/`: generated from the signatures in `port.rs` by rust-anything.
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

fn rates_inner(
    tau: Bound<'_, PyAny>,
    phi: Bound<'_, PyAny>,
    unit: Option<Bound<'_, PyAny>>,
) -> Result<serde_json::Value, String> {
    let tau: serde_json::Value = crate::pyconv::FromPy::from_py(&tau)?;
    let phi: serde_json::Value = crate::pyconv::FromPy::from_py(&phi)?;
    let unit: Option<serde_json::Value> = match &unit {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::rates(tau, phi, unit)?;
    Ok(out)
}

/// `rates`.
#[pyfunction]
#[pyo3(name = "rates", signature = (tau, phi, unit=None))]
fn rates(
    py: Python<'_>,
    tau: Bound<'_, PyAny>,
    phi: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] unit: Option<Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    rates_inner(tau, phi, unit)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn exp_line_inner(
    f: Option<Bound<'_, PyAny>>,
    unit: Option<Bound<'_, PyAny>>,
    lam_ex: Option<Bound<'_, PyAny>>,
    lam_em: Option<Bound<'_, PyAny>>,
    solvent: Option<Bound<'_, PyAny>>,
    phi: Option<Bound<'_, PyAny>>,
) -> Result<String, String> {
    let f: Option<serde_json::Value> = match &f {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let unit: Option<serde_json::Value> = match &unit {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let lam_ex: Option<serde_json::Value> = match &lam_ex {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let lam_em: Option<serde_json::Value> = match &lam_em {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let solvent: Option<serde_json::Value> = match &solvent {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let phi: Option<serde_json::Value> = match &phi {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::exp_line(f, unit, lam_ex, lam_em, solvent, phi)?;
    Ok(out)
}

/// `exp_line`.
#[pyfunction]
#[pyo3(name = "exp_line", signature = (f, unit=None, lam_ex=None, lam_em=None, solvent=None, phi=None))]
fn exp_line(
    f: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] unit: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] lam_ex: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] lam_em: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] solvent: Option<Bound<'_, PyAny>>,
    phi: Option<Bound<'_, PyAny>>,
) -> PyResult<String> {
    exp_line_inner(f, unit, lam_ex, lam_em, solvent, phi).map_err(error)
}

fn sv_line_inner(
    sv: Option<Bound<'_, PyAny>>,
    tau0: Option<Bound<'_, PyAny>>,
    unit: Option<Bound<'_, PyAny>>,
    dynamic: Option<Bound<'_, PyAny>>,
) -> Result<String, String> {
    let sv: Option<serde_json::Value> = match &sv {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let tau0: Option<serde_json::Value> = match &tau0 {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let unit: Option<serde_json::Value> = match &unit {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let dynamic: Option<serde_json::Value> = match &dynamic {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::sv_line(sv, tau0, unit, dynamic)?;
    Ok(out)
}

/// `sv_line`.
#[pyfunction]
#[pyo3(name = "sv_line", signature = (sv, tau0=None, unit=None, dynamic=None))]
fn sv_line(
    sv: Option<Bound<'_, PyAny>>,
    tau0: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] unit: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] dynamic: Option<Bound<'_, PyAny>>,
) -> PyResult<String> {
    sv_line_inner(sv, tau0, unit, dynamic).map_err(error)
}

#[cfg(feature = "python-module")]
#[pymodule]
#[pyo3(name = "_native")]
fn native_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let _ = crate::NATIVE.set(m.py(), m.clone().unbind());
    m.add_function(wrap_pyfunction!(crate::unpickled_error, m)?)?;
    m.add_function(wrap_pyfunction!(crate::rates, m)?)?;
    m.add_function(wrap_pyfunction!(crate::exp_line, m)?)?;
    m.add_function(wrap_pyfunction!(crate::sv_line, m)?)?;
    Ok(())
}
