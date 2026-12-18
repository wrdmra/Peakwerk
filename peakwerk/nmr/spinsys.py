"""Exakte Linienberechnung für Spin-1/2-Systeme (Hamilton im Produktraum, ohne GUI).

H = sum_i nu_i Iz_i + sum_{i<j} J_ij (Ix Ix + Iy Iy + Iz Iz), nu im rotierenden System in Hz.
"""
from __future__ import annotations

import numpy as np

MAX_SPINS = 8  # shortcut: 2^8 = 256 Zustände je volle Diagonalisierung, größere Systeme brauchen Symmetrie-Faktorisierung


def lines(shifts_hz: np.ndarray, J: np.ndarray, min_rel: float = 1e-3) -> list[tuple[float, float]]:
    """Linien (Frequenz in Hz, relative Intensität) eines Spinsystems.

    Intensität: |<f|Fx|i>|^2, so skaliert, dass die Summe aller Linien gleich der Spinzahl ist
    (A2 = ein Singulett der Intensität 2). Linien mit Intensität < min_rel * Maximum entfallen.
    Nahe Linien werden nicht zusammengefasst.
    """
    nu = np.asarray(shifts_hz, float).ravel()
    n = nu.size
    J = np.asarray(J, float)
    if n == 0:
        return []
    if n > MAX_SPINS:
        raise ValueError(f"Höchstens {MAX_SPINS} Spins, übergeben: {n}")
    if J.shape != (n, n):
        raise ValueError("J muss (n, n) sein")
    J = (J + J.T) / 2
    np.fill_diagonal(J, 0.0)

    dim = 1 << n
    bits = (np.arange(dim)[:, None] >> np.arange(n)[None, :]) & 1
    m = 0.5 - bits  # Bit 0 = alpha (+1/2)
    mz2 = np.rint(m.sum(axis=1) * 2).astype(int)  # 2*Mz
    H = np.diag(m @ nu + 0.5 * np.einsum("si,ij,sj->s", m, J, m))
    for i in range(n):
        for j in range(i + 1, n):
            if J[i, j] == 0.0:
                continue
            for s in np.nonzero(bits[:, i] != bits[:, j])[0]:
                H[s ^ (1 << i) ^ (1 << j), s] += J[i, j] / 2  # Flip-Flop

    blocks = {}
    for k in np.unique(mz2):
        idx = np.nonzero(mz2 == k)[0]
        e, v = np.linalg.eigh(H[np.ix_(idx, idx)])
        blocks[int(k)] = (idx, e, v)

    freq, inten = [], []
    for k, (idx, e, v) in blocks.items():
        if k + 2 not in blocks:
            continue
        idx2, e2, v2 = blocks[k + 2]
        pos2 = {int(s): a for a, s in enumerate(idx2)}
        F = np.zeros((len(idx2), len(idx)))
        for b, s in enumerate(idx):
            for i in range(n):
                a = pos2.get(int(s) ^ (1 << i))
                if a is not None:
                    F[a, b] += 0.5
        T = (v2.T @ F @ v) ** 2
        freq.append((e2[:, None] - e[None, :]).ravel())
        inten.append(T.ravel())
    if not freq:
        return []
    freq = np.concatenate(freq)
    inten = np.concatenate(inten)
    total = inten.sum()
    if total <= 0:
        return []
    inten = inten * (n / total)
    keep = inten >= min_rel * inten.max()
    order = np.argsort(freq[keep])
    return [(float(f), float(i)) for f, i in zip(freq[keep][order], inten[keep][order])]
