"""Exposure, post-exposure bake and positive-tone dissolution."""

import time

import numpy as np
import skfmm
from scipy.ndimage import gaussian_filter

if __package__:
    from .optics import Settings, aerial_bulk


def development_rate(peb, p):
    m = np.clip(peb, 0, 1)
    x = 1 - m
    if p.model == "ENHANCED MACK":
        return (
            p.r_base * (1 + p.k_enh * x**p.exponent) / (1 + p.k_inh * m**p.inhibition)
        )
    n = p.exponent if p.model == "MACK" else p.notch
    a = (n + 1) / (n - 1) * (1 - p.threshold) ** n
    g = x**n
    if p.model == "MACK":
        return p.r_max * (a + 1) * g / (a + g) + p.r_min
    baseline = p.r_min * p.S**x if p.model == "ENHANCED NORCH" else p.r_min
    return p.r_max * x**p.exponent * (a + 1) * g / (a + g) + baseline


def fmm3d_develop(rate, spacing, limit=None):
    """First-order isotropic Eikonal solve with an exposed z=0 seed plane."""
    if not np.isfinite(rate).all() or rate.min() <= 0:
        raise ValueError("显影速率须为正且有限")
    if limit is not None and (not np.isfinite(limit) or limit < 0):
        raise ValueError("显影时间须为有限非负数")
    # scikit-fmm interprets narrow=0 as unlimited, so handle t=0 separately.
    if limit == 0:
        arrival = np.full(rate.shape, np.inf)
        arrival[0] = 0.0
        return arrival
    # The entire top plane is seeded. A constant lateral axis cannot
    # supply an earlier neighbor, so solve one copy with the same stencil.
    shape = rate.shape
    if rate.ndim == 3 and len(rate) > 1:
        for axis in (1, 2):
            section = rate[:, :1, :] if axis == 1 else rate[:, :, :1]
            if np.all(rate[1] == section[1]) and np.all(rate == section):
                rate = section
    rate = np.ascontiguousarray(rate)
    seed = np.ones_like(rate)
    seed[0] = 0
    times = skfmm.travel_time(
        seed, rate, dx=list(spacing), order=1, narrow=limit or 0.0
    )
    arrival = np.ma.filled(times, np.inf)
    if arrival.shape != shape:
        return np.broadcast_to(arrival, shape).copy()
    return arrival


def _front_estimates(arrival, rate, spacing, upper, found):
    """One causal upwind update at first retained points for height interpolation.

    Use only neighbors reached at the cutoff. Trial times never propagate.
    """
    y, x = np.nonzero(found)
    z = upper[y, x]
    pos = [z, y, x]
    neighbors = []
    for axis, n in enumerate(arrival.shape):
        pair = []
        for sign in (-1, 1):
            idx = pos.copy()
            j = pos[axis] + sign
            idx[axis] = j.clip(0, n - 1)
            pair.append(np.where((j >= 0) & (j < n), arrival[tuple(idx)], np.inf))
        neighbors.append(np.minimum(*pair))
    a = np.stack(neighbors, axis=1)
    order = a.argsort(axis=1)
    a = np.take_along_axis(a, order, axis=1)
    w = (1 / np.square(spacing))[order]
    mean = a[:, 0].copy()
    weight = w[:, 0].copy()
    residual = 1 / rate[z, y, x] ** 2
    root = mean + np.sqrt(residual / weight)
    for k in (1, 2):
        use = root > a[:, k]
        gap = a[use, k] - mean[use]
        wk = w[use, k]
        total = weight[use] + wk
        residual[use] -= gap**2 * weight[use] * wk / total
        mean[use] += gap * wk / total
        weight[use] = total
        root[use] = mean[use] + np.sqrt(np.maximum(0, residual[use] / total))
    return root


def remaining_profile(arrival, z, seconds, rate=None, spacing=None):
    """First retained point in each column, with linear sub-voxel interpolation."""
    remaining = arrival > seconds
    upper = remaining.argmax(axis=0)
    lower = np.maximum(0, upper - 1)

    def sample(index):
        return np.take_along_axis(arrival, index[None], axis=0)[0]

    a, b = sample(lower), sample(upper)
    found = remaining.any(axis=0)
    if rate is not None and found.any():
        b[found] = _front_estimates(arrival, rate, spacing, upper, found)
    fraction = np.divide(seconds - a, b - a, out=np.zeros_like(a), where=b > a)
    surface = z[lower] + fraction * (z[upper] - z[lower])
    return remaining, np.where(found, z[-1] - surface, 0)


PROCESS_FIELDS = {
    "model",
    "r_base",
    "k_enh",
    "k_inh",
    "inhibition",
    "dose",
    "C",
    "diffusion",
    "r_max",
    "r_min",
    "threshold",
    "exponent",
    "notch",
    "S",
    "seconds",
    "full_development",
}


def simulate(p=None, progress=lambda *_: None, *, dense=False, previous=None):
    """Volumes are (z,y,x) in nm. previous is a read-only (Settings, result) pair."""
    started = time.perf_counter()
    if p is None:
        p = Settings()
    p.validate()
    changed = set()
    if previous is not None and "z_edges" not in previous[1]:
        previous = None
    if previous is not None:
        old, results = previous
        changed = {key for key in vars(p) if getattr(old, key) != getattr(p, key)}
    if previous is None or not changed.issubset(PROCESS_FIELDS):
        stage = "Abbe 标量成像" if p.imaging == "scalar" else "矢量成像"
        data = aerial_bulk(p, lambda i, total: progress(stage, i, total), dense=dense)
    else:
        data = results.copy()
    # Interleave physical cell faces and centers on a uniform half-step mesh.
    z = np.linspace(0, data["z_edges"][-1], 2 * len(data["z"]) + 1)
    spacing = (z[1], p.dx, p.dx)

    def mesh(key):
        values = np.empty((len(z), p.N, p.N))
        values[::2], values[1::2] = data[key + "_edges"], data[key]
        return values

    def save(key, values):
        data[key], data[key + "_edges"] = values[1::2], values[::2]

    if "latent" not in data or changed & {"C", "dose"}:
        progress("曝光潜像", 0, 1)
        save("latent", np.exp(-p.C * p.dose * mesh("bulk")))
    if "peb" not in data or changed & {"C", "dose", "diffusion"}:
        progress("曝光后烘烤", 0, 1)
        sigma = p.diffusion / np.array(spacing)
        save(
            "peb",
            gaussian_filter(
                mesh("latent"),
                sigma,
                mode="reflect",
                radius=np.ceil(3 * sigma).astype(int),
            ),
        )
    if "rate" not in data or changed - {"seconds", "full_development"}:
        save("rate", development_rate(mesh("peb"), p))
    limit = None if p.full_development else p.seconds
    rate = mesh("rate")
    if (
        "arrival" not in data
        or changed - {"seconds"}
        or (not p.full_development and "seconds" in changed)
    ):
        progress("全量显影" if p.full_development else "限时显影", 0, 1)
        save("arrival", fmm3d_develop(rate, spacing, limit))
    remaining, data["height"] = remaining_profile(
        mesh("arrival"),
        z,
        p.seconds,
        None if p.full_development else rate,
        spacing,
    )
    save("remaining", remaining)
    data["solver"] = "scikit-fmm order 1"
    data["timeLimit"] = np.inf if limit is None else limit
    data["elapsed"] = time.perf_counter() - started
    return data


def fit_profile(x, height, index, thickness):
    """Trace one ridge or opening from its half-height crossings. Units are nm."""
    x, h = np.asarray(x), np.asarray(height)
    if not 0 <= index < len(x):
        raise ValueError("截线位置越界")
    ridge = bool(h[index] >= thickness / 2)
    inside = (h >= thickness / 2) == ridge
    edges = np.flatnonzero(inside[1:] != inside[:-1])
    j = np.searchsorted(edges, index)
    if not 0 < j < len(edges):
        return None
    # Stop before the neighbouring feature, including in a periodic pattern.
    lo = edges[j - 2] + 1 if j >= 2 else 0
    hi = edges[j + 1] + 1 if j + 1 < len(edges) else len(x)
    a, b = edges[j - 1] + 1, edges[j] + 1
    sign = 1 if ridge else -1
    peak = a + np.argmax(sign * h[a:b])
    levels = thickness * np.arange(1, 10) / 10
    sides = []
    for ids in (np.arange(peak, lo - 1, -1), np.arange(peak, hi)):
        u, v = x[ids], h[ids]
        points = []
        for z in levels:
            crossings = np.flatnonzero(
                (sign * (v[:-1] - z) >= 0) & (sign * (v[1:] - z) < 0)
            )
            if len(crossings) != 1:
                return None
            i = crossings[0]
            points.append(u[i] + (z - v[i]) * (u[i + 1] - u[i]) / (v[i + 1] - v[i]))
        sides.append(points)
    walls = np.array(sides).T
    if np.any(walls[:, 1] <= walls[:, 0]):
        return None
    # Regress lateral position against height so vertical walls remain well posed.
    slope, intercept = np.polyfit(levels[1:-1], walls[1:-1], 1)
    fitted = levels[:, None] * slope + intercept
    return {
        "ridge": ridge,
        "levels": levels.tolist(),
        "walls": walls.tolist(),
        "fitted": fitted.tolist(),
        "angles": np.degrees(np.arctan2(1, abs(slope))).tolist(),
        "cd": (walls[:, 1] - walls[:, 0]).tolist(),
    }


def cursor_profiles(data, column, row):
    x, h = data["x"], data["height"]
    if not (0 <= column < len(x) and 0 <= row < len(x)):
        raise ValueError("截线位置越界")
    d = data["z_edges"][-1]
    return [fit_profile(x, h[row, :], column, d), fit_profile(x, h[:, column], row, d)]
