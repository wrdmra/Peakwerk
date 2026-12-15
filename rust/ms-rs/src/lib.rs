//! Python bindings for `peakwerk/ms/`: generated from the signatures in `port.rs` by rust-anything.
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
    const ORIGINAL_PACKAGES: &[&str] = &["peakwerk"];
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

fn parse_formula_inner(text: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let text: serde_json::Value = crate::pyconv::FromPy::from_py(&text)?;
    let out = port::parse_formula(text)?;
    Ok(out)
}

/// `parse_formula`.
#[pyfunction]
#[pyo3(name = "parse_formula", signature = (text))]
fn parse_formula(py: Python<'_>, text: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    parse_formula_inner(text)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn hill_inner(f: Bound<'_, PyAny>) -> Result<String, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let out = port::hill(f)?;
    Ok(out)
}

/// `hill`.
#[pyfunction]
#[pyo3(name = "hill", signature = (f))]
fn hill(f: Bound<'_, PyAny>) -> PyResult<String> {
    hill_inner(f).map_err(error)
}

fn mass_inner(f: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let out = port::mass(f)?;
    Ok(out)
}

/// `mass`.
#[pyfunction]
#[pyo3(name = "mass", signature = (f))]
fn mass(py: Python<'_>, f: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    mass_inner(f)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn average_mass_inner(f: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let out = port::average_mass(f)?;
    Ok(out)
}

/// `average_mass`.
#[pyfunction]
#[pyo3(name = "average_mass", signature = (f))]
fn average_mass(py: Python<'_>, f: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    average_mass_inner(f)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn dbe_inner(f: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let out = port::dbe(f)?;
    Ok(out)
}

/// `dbe`.
#[pyfunction]
#[pyo3(name = "dbe", signature = (f))]
fn dbe(py: Python<'_>, f: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    dbe_inner(f)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn adduct_inner(name: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let name: serde_json::Value = crate::pyconv::FromPy::from_py(&name)?;
    let out = port::adduct(name)?;
    Ok(out)
}

/// `adduct`.
#[pyfunction]
#[pyo3(name = "adduct", signature = (name))]
fn adduct(py: Python<'_>, name: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    adduct_inner(name)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn ion_inner(f: Bound<'_, PyAny>, name: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let name: serde_json::Value = crate::pyconv::FromPy::from_py(&name)?;
    let out = port::ion(f, name)?;
    Ok(out)
}

/// `ion`.
#[pyfunction]
#[pyo3(name = "ion", signature = (f, name))]
fn ion(py: Python<'_>, f: Bound<'_, PyAny>, name: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    ion_inner(f, name)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn mz_inner(f: Bound<'_, PyAny>, name: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let name: serde_json::Value = crate::pyconv::FromPy::from_py(&name)?;
    let out = port::mz(f, name)?;
    Ok(out)
}

/// `mz`.
#[pyfunction]
#[pyo3(name = "mz", signature = (f, name))]
fn mz(py: Python<'_>, f: Bound<'_, PyAny>, name: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    mz_inner(f, name)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn ppm_inner(found: Bound<'_, PyAny>, calc: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let found: serde_json::Value = crate::pyconv::FromPy::from_py(&found)?;
    let calc: serde_json::Value = crate::pyconv::FromPy::from_py(&calc)?;
    let out = port::ppm(found, calc)?;
    Ok(out)
}

/// `ppm`.
#[pyfunction]
#[pyo3(name = "ppm", signature = (found, calc))]
fn ppm(py: Python<'_>, found: Bound<'_, PyAny>, calc: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    ppm_inner(found, calc)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn hrms_line_inner(
    f: Bound<'_, PyAny>,
    name: Bound<'_, PyAny>,
    found: Bound<'_, PyAny>,
    method: Option<Bound<'_, PyAny>>,
) -> Result<String, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let name: serde_json::Value = crate::pyconv::FromPy::from_py(&name)?;
    let found: serde_json::Value = crate::pyconv::FromPy::from_py(&found)?;
    let method: Option<serde_json::Value> = match &method {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::hrms_line(f, name, found, method)?;
    Ok(out)
}

/// `hrms_line`.
#[pyfunction]
#[pyo3(name = "hrms_line", signature = (f, name, found, method=None))]
fn hrms_line(
    f: Bound<'_, PyAny>,
    name: Bound<'_, PyAny>,
    found: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] method: Option<Bound<'_, PyAny>>,
) -> PyResult<String> {
    hrms_line_inner(f, name, found, method).map_err(error)
}

fn with_solvate_inner(
    f: Bound<'_, PyAny>,
    solvate: Option<Bound<'_, PyAny>>,
) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let solvate: Option<serde_json::Value> = match &solvate {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::with_solvate(f, solvate)?;
    Ok(out)
}

/// `with_solvate`.
#[pyfunction]
#[pyo3(name = "with_solvate", signature = (f, solvate=None))]
fn with_solvate(
    py: Python<'_>,
    f: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] solvate: Option<Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    with_solvate_inner(f, solvate)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn composition_inner(f: Bound<'_, PyAny>) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let out = port::composition(f)?;
    Ok(out)
}

/// `composition`.
#[pyfunction]
#[pyo3(name = "composition", signature = (f))]
fn composition(py: Python<'_>, f: Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
    composition_inner(f)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn ea_line_inner(
    f: Bound<'_, PyAny>,
    found: Bound<'_, PyAny>,
    solvate: Option<Bound<'_, PyAny>>,
) -> Result<String, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let found: serde_json::Value = crate::pyconv::FromPy::from_py(&found)?;
    let solvate: Option<serde_json::Value> = match &solvate {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::ea_line(f, found, solvate)?;
    Ok(out)
}

/// `ea_line`.
#[pyfunction]
#[pyo3(name = "ea_line", signature = (f, found, solvate=None))]
fn ea_line(
    f: Bound<'_, PyAny>,
    found: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] solvate: Option<Bound<'_, PyAny>>,
) -> PyResult<String> {
    ea_line_inner(f, found, solvate).map_err(error)
}

fn ea_check_inner(
    f: Bound<'_, PyAny>,
    found: Bound<'_, PyAny>,
    solvate: Option<Bound<'_, PyAny>>,
) -> Result<serde_json::Value, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let found: serde_json::Value = crate::pyconv::FromPy::from_py(&found)?;
    let solvate: Option<serde_json::Value> = match &solvate {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::ea_check(f, found, solvate)?;
    Ok(out)
}

/// `ea_check`.
#[pyfunction]
#[pyo3(name = "ea_check", signature = (f, found, solvate=None))]
fn ea_check(
    py: Python<'_>,
    f: Bound<'_, PyAny>,
    found: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] solvate: Option<Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    ea_check_inner(f, found, solvate)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn isotope_pattern_inner(
    f: Bound<'_, PyAny>,
    name: Option<Bound<'_, PyAny>>,
    min_rel: Option<Bound<'_, PyAny>>,
    merge: Option<Bound<'_, PyAny>>,
) -> Result<Vec<serde_json::Value>, String> {
    let f: serde_json::Value = crate::pyconv::FromPy::from_py(&f)?;
    let name: Option<serde_json::Value> = match &name {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let min_rel: Option<serde_json::Value> = match &min_rel {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let merge: Option<serde_json::Value> = match &merge {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::isotope_pattern(f, name, min_rel, merge)?;
    Ok(out)
}

/// `isotope_pattern`.
#[pyfunction]
#[pyo3(name = "isotope_pattern", signature = (f, name=None, min_rel=None, merge=None))]
fn isotope_pattern(
    py: Python<'_>,
    f: Bound<'_, PyAny>,
    name: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] min_rel: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] merge: Option<Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    isotope_pattern_inner(f, name, min_rel, merge)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn search_inner(
    found: Bound<'_, PyAny>,
    name: Bound<'_, PyAny>,
    tol_ppm: Option<Bound<'_, PyAny>>,
    elements: Option<Bound<'_, PyAny>>,
    limits: Option<Bound<'_, PyAny>>,
    observed: Option<Bound<'_, PyAny>>,
    max_n: Option<Bound<'_, PyAny>>,
) -> Result<Vec<serde_json::Value>, String> {
    let found: serde_json::Value = crate::pyconv::FromPy::from_py(&found)?;
    let name: serde_json::Value = crate::pyconv::FromPy::from_py(&name)?;
    let tol_ppm: Option<serde_json::Value> = match &tol_ppm {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let elements: Option<serde_json::Value> = match &elements {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let limits: Option<serde_json::Value> = match &limits {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let observed: Option<serde_json::Value> = match &observed {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let max_n: Option<serde_json::Value> = match &max_n {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::search(found, name, tol_ppm, elements, limits, observed, max_n)?;
    Ok(out)
}

/// `search`.
#[pyfunction]
#[pyo3(name = "search", signature = (found, name, tol_ppm=None, elements=None, limits=None, observed=None, max_n=None))]
fn search(
    py: Python<'_>,
    found: Bound<'_, PyAny>,
    name: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] tol_ppm: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] elements: Option<Bound<'_, PyAny>>,
    limits: Option<Bound<'_, PyAny>>,
    observed: Option<Bound<'_, PyAny>>,
    #[pyo3(from_py_with = crate::pyconv::given)] max_n: Option<Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    search_inner(found, name, tol_ppm, elements, limits, observed, max_n)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

fn is_centroid_inner(x: Bound<'_, PyAny>) -> Result<bool, String> {
    let x: serde_json::Value = crate::pyconv::FromPy::from_py(&x)?;
    let out = port::is_centroid(x)?;
    Ok(out)
}

/// `is_centroid`.
#[pyfunction]
#[pyo3(name = "is_centroid", signature = (x))]
fn is_centroid(x: Bound<'_, PyAny>) -> PyResult<bool> {
    is_centroid_inner(x).map_err(error)
}

fn pick_inner(
    x: Bound<'_, PyAny>,
    y: Bound<'_, PyAny>,
    rel: Option<Bound<'_, PyAny>>,
) -> Result<Vec<serde_json::Value>, String> {
    let x: serde_json::Value = crate::pyconv::FromPy::from_py(&x)?;
    let y: serde_json::Value = crate::pyconv::FromPy::from_py(&y)?;
    let rel: Option<serde_json::Value> = match &rel {
        None => None,
        Some(v) => Some(crate::pyconv::FromPy::from_py(v)?),
    };
    let out = port::pick(x, y, rel)?;
    Ok(out)
}

/// `pick`.
#[pyfunction]
#[pyo3(name = "pick", signature = (x, y, rel=None))]
fn pick(
    py: Python<'_>,
    x: Bound<'_, PyAny>,
    y: Bound<'_, PyAny>,
    #[pyo3(from_py_with = crate::pyconv::given)] rel: Option<Bound<'_, PyAny>>,
) -> PyResult<Py<PyAny>> {
    pick_inner(x, y, rel)
        .map_err(error)
        .and_then(|v| crate::pyconv::ToPy::into_py(v, py))
}

#[cfg(feature = "python-module")]
#[pymodule]
#[pyo3(name = "_native")]
fn native_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    let _ = crate::NATIVE.set(m.py(), m.clone().unbind());
    m.add_function(wrap_pyfunction!(crate::unpickled_error, m)?)?;
    m.add_function(wrap_pyfunction!(crate::parse_formula, m)?)?;
    m.add_function(wrap_pyfunction!(crate::hill, m)?)?;
    m.add_function(wrap_pyfunction!(crate::mass, m)?)?;
    m.add_function(wrap_pyfunction!(crate::average_mass, m)?)?;
    m.add_function(wrap_pyfunction!(crate::dbe, m)?)?;
    m.add_function(wrap_pyfunction!(crate::adduct, m)?)?;
    m.add_function(wrap_pyfunction!(crate::ion, m)?)?;
    m.add_function(wrap_pyfunction!(crate::mz, m)?)?;
    m.add_function(wrap_pyfunction!(crate::ppm, m)?)?;
    m.add_function(wrap_pyfunction!(crate::hrms_line, m)?)?;
    m.add_function(wrap_pyfunction!(crate::with_solvate, m)?)?;
    m.add_function(wrap_pyfunction!(crate::composition, m)?)?;
    m.add_function(wrap_pyfunction!(crate::ea_line, m)?)?;
    m.add_function(wrap_pyfunction!(crate::ea_check, m)?)?;
    m.add_function(wrap_pyfunction!(crate::isotope_pattern, m)?)?;
    m.add_function(wrap_pyfunction!(crate::search, m)?)?;
    m.add_function(wrap_pyfunction!(crate::is_centroid, m)?)?;
    m.add_function(wrap_pyfunction!(crate::pick, m)?)?;
    Ok(())
}
