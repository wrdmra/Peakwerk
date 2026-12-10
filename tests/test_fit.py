"""Decay-Fit mit dem Rust-Löser (rust/fit-rs) gegen scipy least_squares.

Regel (vom Nutzer so festgelegt): scipy hält bei überbestimmten Fits bis 1e-3 relativ vor dem Optimum an, darum
zählt nicht scipys Endpunkt, sondern χ² darf nicht schlechter sein (1e-9 relativ) und jeder Parameter liegt
innerhalb max(1e-5 relativ, 1 % seiner Unsicherheit aus der Kovarianz von scipys Jacobi-Matrix)."""

import numpy as np
import pytest
import scipy.optimize

from aprogram.decay import core
from test_decay import T, _decay, _irf

pytestmark = pytest.mark.skipif(core._fit_rs is None, reason="fit_rs nicht gebaut")

CASES = {
    "mono-tail": (_decay([1], [3.0]), 1, dict(lo=6.0)),
    "bi-reconv": (_decay([0.6, 0.4], [0.5, 4.0]), 2, dict(irf=_irf(), lo=3.0, hi=40.0)),
    "mono-auf-bi": (_decay([0.6, 0.4], [0.5, 4.0]), 1, dict(irf=_irf(), lo=3.0, hi=40.0)),
    "tri-tail": (_decay([0.5, 0.3, 0.2], [0.3, 2.0, 8.0], seed=3), 3, dict(lo=5.5)),
    "bi-auf-mono": (_decay([1], [3.0]), 2, dict(irf=_irf(), lo=3.0, hi=40.0)),
    "tri-auf-bi": (_decay([0.6, 0.4], [0.5, 4.0]), 3, dict(lo=5.5)),
    "mono-ohne-grenzen": (_decay([1], [1.2], bg=50, peak=500, seed=7), 1, {}),
    "bi-reconv-verschoben": (_decay([0.7, 0.3], [0.8, 6.0], seed=5), 2, dict(irf=np.roll(_irf(), 8), lo=2.0)),
}


@pytest.mark.parametrize("name", CASES)
def test_rust_fit_nach_regel(name, monkeypatch):
    y, n, kw = CASES[name]
    rust = core.fit(T, y, n, **kw)
    seen = {}

    def capture(*a, **k):
        seen["r"] = r = least_squares(*a, **k)
        return r

    least_squares = scipy.optimize.least_squares
    monkeypatch.setattr(core, "_fit_rs", None)
    monkeypatch.setattr(scipy.optimize, "least_squares", capture)  # fit() importiert es erst beim Aufruf
    ref = core.fit(T, y, n, **kw)
    assert rust.chi2 <= ref.chi2 * (1 + 1e-9)
    if rust.chi2 < ref.chi2 * (1 - 1e-9):
        # Rust fand ein klar besseres χ² (scipy bleibt am Knick der verschobenen IRF hängen): dann zählt scipy,
        # gestartet am Rust-Ergebnis mit strengen Toleranzen – es darf dort nichts Besseres mehr finden
        start = np.r_[rust.amps, rust.taus, rust.bg, [] if rust.tail else [rust.shift]]

        def restart(fun, x0, **k):
            seen["r"] = r = least_squares(fun, start, **{**k, "ftol": 1e-15, "xtol": 1e-15, "gtol": 1e-15})
            return r

        monkeypatch.setattr(scipy.optimize, "least_squares", restart)
        ref = core.fit(T, y, n, **kw)
        assert ref.chi2 >= rust.chi2 * (1 - 1e-9)
    jac = seen["r"].jac
    sd = np.sqrt(np.diag(np.linalg.pinv(jac.T @ jac)) * ref.chi2)
    order = np.argsort(seen["r"].x[n:2 * n])
    pairs = [(rust.taus[k], ref.taus[k], sd[n + i]) for k, i in enumerate(order)]
    pairs += [(rust.amps[k], ref.amps[k], sd[i]) for k, i in enumerate(order)]
    pairs += [(rust.bg, ref.bg, sd[2 * n])] + ([] if ref.tail else [(rust.shift, ref.shift, sd[2 * n + 1])])
    for a, b, s in pairs:
        assert abs(a - b) <= max(1e-5 * abs(b), 0.01 * s), (name, a, b, s)
    assert rust.warnings == ref.warnings
