"""Ungewichtete Fourier-Karten aus SHELX-Reflexen und dem geöffneten Modell."""
from dataclasses import dataclass
from math import prod

import gemmi
import numpy as np

from . import core


def _hkl(text):
    for line_no, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        try:
            try:
                hkl = tuple(int(line[i:i+4]) for i in (0, 4, 8))
                if hkl == (0, 0, 0):
                    break
                intensity = float(line[12:20])
                float(line[20:28])
            except ValueError:
                fields = line.split()
                hkl = tuple(map(int, fields[:3]))
                if hkl == (0, 0, 0):
                    break
                intensity = float(fields[3])
                float(fields[4])
            yield (*hkl, intensity, None, None)
        except (IndexError, ValueError) as exc:
            raise ValueError(f"HKLF 4 erwartet. Fehler in Zeile {line_no}.") from exc


def _fcf(text, cell):
    block = gemmi.cif.read_string(text).sole_block()
    for key, value in zip(("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"), cell):
        raw = block.find_value("_cell_" + key)
        if raw and not np.isclose(gemmi.cif.as_number(raw), value, rtol=.002, atol=.005):
            raise ValueError("Die Elementarzelle der FCF-Datei passt nicht zur Struktur.")
    rows = block.find("_refln_", ["index_h", "index_k", "index_l", "F_squared_meas",
                                  "?F_calc", "?phase_calc", "?F_squared_calc", "?status", "?observed_status"])
    if not rows:
        raise ValueError("FCF benötigt h, k, l und F_squared_meas (LIST 4 oder 6).")
    for row in rows:
        present = {i for i in range(3, 9) if row.has(i) and row[i] not in (".", "?")}
        if any(row[i].lower() == "x" for i in present & {7, 8}):
            continue
        if 3 not in present:
            continue
        amp = gemmi.cif.as_number(row[4]) if 4 in present else None
        if amp is None and 6 in present:
            amp = np.sqrt(max(gemmi.cif.as_number(row[6]), 0))
        phase = gemmi.cif.as_number(row[5]) if 5 in present else None
        yield (*(int(row[i]) for i in range(3)), gemmi.cif.as_number(row[3]), amp, phase)


def _model(cell, group, loops, shelx):
    model = gemmi.SmallStructure()
    model.cell = cell
    model.spacegroup = group
    model.setup_cell_images()
    tensors = core.adps(loops)
    for label, element, xyz, occ, u, _ in core._sites(loops):
        if not occ:
            continue
        site = gemmi.SmallStructure.Site()
        site.label = label
        site.element = gemmi.Element(element)
        site.fract = gemmi.Fractional(*xyz)
        site.occ = occ
        site.u_iso = u
        if label in tensors:
            site.aniso = gemmi.SMat33d(*tensors[label][[0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]])
        model.add_site(site)
    if not model.sites:
        raise ValueError("Phasen fehlen. Bitte eine Struktur mit Atomkoordinaten öffnen.")
    if not shelx:
        model.change_occupancies_to_crystallographic()
    return model


@dataclass
class Reflections:
    cell: gemmi.UnitCell
    group: gemmi.SpaceGroup
    indices: np.ndarray
    fo: np.ndarray
    fc: np.ndarray
    phase: np.ndarray
    source: str

    def grid(self, difference):
        values = (self.fo - self.fc if difference else self.fo) * self.phase
        data = gemmi.ComplexAsuData(self.cell, self.group, self.indices, values.astype(np.complex64))
        size = data.get_size_for_hkl(min_size=[32]*3, sample_rate=3)
        if prod(size) > 16_000_000 or max(size) > 2048:
            raise ValueError("Fourier-Gitter zu groß. Bitte Auflösung begrenzen.")
        return data.transform_f_phi_to_map(exact_size=size)


def load(path, d, loops, shelx=False):
    params = core.cell(d)
    cell = gemmi.UnitCell(*params)
    if not all(params) or not np.isfinite(cell.volume) or cell.volume <= 0:
        raise ValueError("Vollständige Elementarzelle erforderlich.")
    keys = ("_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz")
    ops = next((lp[k] for lp in loops for k in keys if lp.get(k)), [])
    group = gemmi.find_spacegroup_by_ops(gemmi.GroupOps([gemmi.Op(x) for x in ops])) if ops else None
    if not group or len(group.operations()) != len(ops) or not cell.is_compatible_with_spacegroup(group):
        raise ValueError("Symmetrieoperationen fehlen oder passen nicht zur Zelle.")
    if path.stat().st_size > 32_000_000:
        raise ValueError("Reflexdatei größer als 32 MB.")
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    # COD und IUCr verteilen auch CIF-Reflextabellen mit der Endung .hkl.
    first = next((line.strip() for line in text.splitlines()
                  if line.strip() and not line.lstrip().startswith("#")), "")
    hkl = path.suffix.lower() == ".hkl" and not first.lower().startswith("data_")
    rows = _hkl(text) if hkl else _fcf(text, params)
    model = None
    indices, obs, factors = [], [], []
    sym = group.operations()
    for h, k, ell, intensity, amp, angle in rows:
        index = (h, k, ell)
        if max(map(abs, index)) > 512 or not np.isfinite(intensity):
            raise ValueError("Ungültige Intensität oder zu große Reflexindizes.")
        if not any(index) or sym.is_systematically_absent(index):
            continue
        if len(indices) >= 300_000:
            raise ValueError("Mehr als 300 000 Reflexe. Bitte Auflösung begrenzen.")
        if amp is None or angle is None:
            if model is None:
                model = _model(cell, group, loops, shelx)
                calc = gemmi.StructureFactorCalculatorX(model.cell)
            value = calc.calculate_sf_from_small_structure(model, index)
            if abs(value) < 1e-8 and angle is None:
                continue
            if amp is None:
                amp = abs(value)
            if angle is None:
                angle = np.angle(value, deg=True)
        if not np.isfinite(amp) or amp < 0 or not np.isfinite(angle):
            raise ValueError("Ungültige Amplitude oder Phase.")
        indices.append(index)
        obs.append(intensity)
        factors.append(amp * np.exp(1j * np.deg2rad(angle)))
    if not indices:
        raise ValueError("Keine verwendbaren Reflexe.")
    # Vor dem Mitteln auch die Phasen symmetrieäquivalenter Reflexe transformieren.
    data = gemmi.ComplexAsuData(cell, group, np.array(indices, np.int32), np.array(factors, np.complex64))
    data.ensure_asu()
    unique, inv, counts = np.unique(data.miller_array, axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    fo = np.sqrt(np.maximum(np.bincount(inv, obs) / counts, 0))
    z = np.zeros(len(unique), complex)
    np.add.at(z, inv, data.value_array)
    z /= counts
    fc = np.abs(z)
    source = "Modellphasen ergänzt" if model else "FCF-Phasen"
    if hkl:
        if not np.any(fo) or not np.any(fc):
            raise ValueError("Keine Skalierung der HKL-Intensitäten möglich.")
        scale = np.dot(fo, fc) / np.dot(fo, fo)
        if not scale > 0:
            raise ValueError("Reflexe und Modell lassen sich nicht skalieren.")
        fo *= scale
        source += f" · Fo-Skala {scale:.5g}"
    return Reflections(cell, group, unique, fo, fc, np.exp(1j*np.angle(z)), source)


def write_grid(grid, path):
    output = gemmi.Ccp4Map()
    output.grid = grid
    output.update_ccp4_header()
    output.write_ccp4_map(str(path))


def density(grid, point):
    """Dichte (e/Å³) an einem Bruchpunkt, trilinear interpoliert; das Gitter ist periodisch."""
    return float(grid.interpolate_value(gemmi.Fractional(*map(float, point))))


def section_index(grid, point, axis):
    """Schnitt des Gitters, der dem Bruchpunkt entlang ``axis`` (0, 1, 2 = x, y, z) am nächsten liegt."""
    n = grid.array.shape[axis]
    return int(round(float(point[axis]) % 1.0 * n)) % n


def neighbours(point, lps, cell_m, limit=3.5, count=6):
    """Nächste Atome eines Bruchpunkts über alle Symmetrieoperationen und Nachbarzellen: [(Label, Abstand Å)].
    Je Atom zählt das nächste Symmetriebild; Abstände kartesisch, also auch in schiefwinkligen Zellen richtig."""
    sites = core._sites(lps)
    if not sites:
        return []
    p = np.asarray(point, float)
    frac = np.array([s[2] for s in sites])
    shifts = np.array(list(np.ndindex(3, 3, 3))) - 1
    best = np.full(len(sites), np.inf)
    for m, t in core.symops(lps):
        d = frac @ m.T + t - p
        d -= np.round(d)  # nächste Zelle, danach Nachbarzellen prüfen (schiefe Zellen)
        for sh in shifts:
            best = np.minimum(best, np.linalg.norm((d + sh) @ cell_m.T, axis=1))
    order = [i for i in np.argsort(best, kind="stable") if best[i] <= limit][:count]
    return [(sites[i][0], float(best[i])) for i in order]


def sigma(grid):
    """Standardabweichung der Karte (e/Å³), Maßstab für Konturen in Vielfachen von σ."""
    return float(np.std(grid.array))


def extrema(grid, count=5):
    """Lokale Maxima (M+) und Minima (M−) der berechneten Karte, periodisch, stärkste zuerst:
    [(Name, Bruchkoordinaten, Dichte e/Å³)]. Symmetrieäquivalente Stellen (Raumgruppe der Karte, Abstand
    unter einem Gitterschritt) zählen einmal."""
    from scipy import ndimage

    a = grid.array
    shape = np.array(a.shape)
    ops = list(grid.spacegroup.operations()) if grid.spacegroup else []
    rot = np.array([op.rot for op in ops] or [np.eye(3) * 24], float) / 24
    tran = np.array([op.tran for op in ops] or [np.zeros(3)], float) / 24
    out = []
    for sign, tag in ((1, "M+"), (-1, "M−")):
        b = sign * a
        peak = (b == ndimage.maximum_filter(b, size=3, mode="wrap")) & (b > 0)
        kept = []
        for i in np.argwhere(peak)[np.argsort(-b[peak], kind="stable")]:  # argwhere und b[peak]: gleiche Reihenfolge
            images = rot @ (i / shape) + tran
            if not any((np.abs((images - f + .5) % 1 - .5) * shape <= 1).all(axis=1).any() for f in kept):
                kept.append(i / shape)
                out.append((f"{tag}{len(kept)}", i / shape, float(a[tuple(i)])))
                if len(kept) == count:
                    break
    return out


def isosurface(grid, level, lo=(0, 0, 0), hi=(1, 1, 1)):
    """Isofläche der Karte im Bruchkoordinaten-Quader lo…hi (Vorgabe: eine Elementarzelle), periodisch
    fortgesetzt: (Eckpunkte in Bruchkoordinaten (n, 3), Dreiecke (m, 3)).
    shortcut: Quader auf 8 Mio. Gitterpunkte begrenzt (sonst nur die Zelle), bei großen Packungen eigens zerlegen."""
    import pyqtgraph as pg

    shape = np.array(grid.array.shape)
    start, stop = np.floor(np.asarray(lo) * shape).astype(int), np.ceil(np.asarray(hi) * shape).astype(int) + 1
    if np.prod(stop - start) > 8_000_000:
        start, stop = np.zeros(3, int), shape + 1
    a = grid.array.take(np.arange(start[0], stop[0]), 0, mode="wrap")
    a = a.take(np.arange(start[1], stop[1]), 1, mode="wrap").take(np.arange(start[2], stop[2]), 2, mode="wrap")
    verts, faces = pg.isosurface(np.ascontiguousarray(a, np.float32), float(level))
    return (np.asarray(verts, float) + start) / shape, np.asarray(faces, int).reshape(-1, 3)
