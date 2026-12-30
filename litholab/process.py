"""Exposure, post-exposure bake and positive-tone dissolution."""

import time

import numpy as np
import skfmm
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter

if __package__:
    from .optics import Settings, aerial_bulk, optical_changes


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
    if p.model == "ENHANCED NORCH":
        gate = (a + 1) * g / (a + g)
        return p.r_max * x**p.exponent * gate + p.r_min * p.S**x * (1 - gate)**2
    return p.r_max * x**p.exponent * (a + 1) * g / (a + g) + p.r_min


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


def update_plan(old, p):
    """Direct parameter dependencies plus propagation through the process chain."""
    plan = optical_changes(old, p)

    def changed(*keys):
        return old is None or any(getattr(old, k) != getattr(p, k) for k in keys)

    if p.bulk_data:
        plan = dict.fromkeys(plan, False)
        plan["bulk"] = changed("bulk_data", "bulk_xz", "N", "dx", "dz", "m") or (
            old.films[old.m - 1][2] != p.films[p.m - 1][2]
        )
    elif old and old.bulk_data:
        plan = optical_changes(None, p)
    plan["latent"] = plan["bulk"] or changed("dose", "C", "latent_half_step")
    plan["peb"] = plan["latent"] or changed("diffusion")
    kinetics = ["model", "exponent"]
    if p.model == "ENHANCED MACK":
        kinetics += ["r_base", "k_enh", "k_inh", "inhibition"]
    else:
        kinetics += ["r_min", "r_max", "threshold"]
        if p.model.endswith("NORCH"):
            kinetics.append("notch")
        if p.model == "ENHANCED NORCH":
            kinetics.append("S")
    plan["rate"] = plan["peb"] or changed(*kinetics)
    plan["arrival"] = (
        plan["rate"]
        or changed("full_development")
        or (not p.full_development and changed("seconds"))
    )
    plan["height"] = plan["arrival"] or changed("seconds")
    plan["profile"] = plan["height"] or changed(
        "cd_low_pct", "cd_high_pct", "angle_pct"
    )
    return plan


def simulate(p=None, progress=lambda *_: None, *, dense=False, previous=None):
    """Volumes are (z,y,x) in nm. previous is a read-only (Settings, result) pair."""
    started = time.perf_counter()
    if p is None:
        p = Settings()
    p.validate()
    if previous is not None and "z_edges" not in previous[1]:
        previous = None
    old, results = previous or (None, None)
    plan = update_plan(old, p)
    if not plan["height"]:
        return dict(
            results,
            elapsed=time.perf_counter() - started,
            polarization=p.polarization,
            ez_mode=p.ez_mode,
        )
    if plan["bulk"] and p.bulk_data:
        a = np.asarray(p.bulk_data)
        # Store a single copy along the invariant lateral direction.
        bulk = a[:, None, :] if p.bulk_xz else a[:, :, None]
        edges = np.linspace(0, p.films[p.m - 1][2], len(a) + 1)
        faces = np.concatenate((bulk[:1], (bulk[1:] + bulk[:-1]) / 2, bulk[-1:]))
        data = dict(bulk=bulk, bulk_edges=faces, z_edges=edges,
                    z=(edges[1:] + edges[:-1]) / 2, raw_bulk_peak=float(a.max()),
                    bulk_factor=1.0, x=(np.arange(p.N) - (p.N - 1) / 2) * p.dx)
    elif plan["bulk"]:
        if old and old.bulk_data:
            previous = None
        stage = "Abbe 标量成像" if p.imaging == "scalar" else "矢量成像"
        data = aerial_bulk(
            p,
            lambda i, total: progress(stage, i, total),
            dense=dense,
            previous=previous,
        )
    else:
        data = results.copy()
    # Interleave physical cell faces and centers on a uniform half-step mesh.
    z = np.linspace(0, data["z_edges"][-1], 2 * len(data["z"]) + 1)
    spacing = (z[1], p.dx, p.dx)

    def mesh(key):
        values = np.empty((len(z), *data[key].shape[1:]))
        values[::2], values[1::2] = data[key + "_edges"], data[key]
        return values

    def save(key, values):
        data[key], data[key + "_edges"] = values[1::2], values[::2]

    if plan["latent"]:
        progress("曝光潜像", 0, 1)
        scale = -p.C * p.dose
        data["latent"] = centers = np.exp(scale * data["bulk"])
        if p.latent_half_step:
            data["latent_edges"] = np.exp(scale * data["bulk_edges"])
        else:
            # Keep physical surfaces independent. Only PEB needs interior faces.
            faces = np.empty_like(data["bulk_edges"])
            faces[[0, -1]] = np.exp(scale * data["bulk_edges"][[0, -1]])
            np.add(centers[:-1], centers[1:], out=faces[1:-1])
            faces[1:-1] *= 0.5
            data["latent_edges"] = faces
    if plan["peb"]:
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
    if plan["rate"]:
        save("rate", development_rate(mesh("peb"), p))
    limit = None if p.full_development else p.seconds
    rate = mesh("rate") if limit is not None else None
    if plan["arrival"]:
        progress("全量显影" if p.full_development else "限时显影", 0, 1)
        save(
            "arrival",
            fmm3d_develop(rate if rate is not None else mesh("rate"), spacing, limit),
        )
    remaining, data["height"] = remaining_profile(
        mesh("arrival"),
        z,
        p.seconds,
        None if p.full_development else rate,
        spacing,
    )
    if p.bulk_data:
        data["height"] = np.broadcast_to(data["height"], (p.N, p.N))
    save("remaining", remaining)
    data["solver"] = "scikit-fmm order 1"
    data["timeLimit"] = np.inf if limit is None else limit
    data["elapsed"] = time.perf_counter() - started
    return data


def fit_profile(
    x, height, index, thickness, cd_low_pct=5, cd_high_pct=15, angle_pct=10
):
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
    if not (
        0 <= cd_low_pct < cd_high_pct <= 100 and 0 <= angle_pct <= 100 and thickness > 0
    ):
        raise ValueError("无效的轮廓测量高度")
    low, high, target = thickness * np.array([cd_low_pct, cd_high_pct, angle_pct]) / 100
    levels = np.linspace(low, high, 51)
    walls, means, slopes, points = [], [], [], []
    for edge in edges[j - 1 : j + 1]:
        # Isolate the monotone sidewall at this crossing, excluding flat terraces.
        sign = 1 if h[edge + 1] > h[edge] else -1
        a, b = edge, edge + 1
        while a > 0 and sign * (h[a] - h[a - 1]) > 0:
            a -= 1
        while b + 1 < len(h) and sign * (h[b + 1] - h[b]) > 0:
            b += 1
        v, u = h[a : b + 1][::sign], x[a : b + 1][::sign]
        if v[0] > min(low, target) or v[-1] < max(high, target):
            return None
        curve = PchipInterpolator(v, u)
        walls.append(curve(levels))
        means.append(curve.integrate(low, high) / (high - low))
        slopes.append(float(curve(target, 1)))
        points.append(float(curve(target)))
    walls = np.array(walls).T
    if np.any(walls[:, 1] <= walls[:, 0]) or points[0] >= points[1]:
        return None
    tangent = points + (levels[:, None] - target) * slopes
    return {
        "ridge": ridge,
        "levels": levels.tolist(),
        "walls": walls.tolist(),
        "tangent": tangent.tolist(),
        "angle_height": float(target),
        "angle_points": points,
        "angles": np.degrees(np.arctan2(1, np.abs(slopes))).tolist(),
        "cd": (walls[:, 1] - walls[:, 0]).tolist(),
        "mean_cd": float(means[1] - means[0]),
    }


def cursor_profiles(data, column, row, p):
    x, h = data["x"], data["height"]
    if not (0 <= column < len(x) and 0 <= row < len(x)):
        raise ValueError("截线位置越界")
    args = (data["z_edges"][-1], p.cd_low_pct, p.cd_high_pct, p.angle_pct)
    return [
        fit_profile(x, h[row, :], column, *args),
        fit_profile(x, h[:, column], row, *args),
    ]
