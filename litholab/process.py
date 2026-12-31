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
    """First-order isotropic Eikonal solve with the first sampled plane seeded at t=0."""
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


def remaining_profile(arrival, z, seconds):
    """Count intact voxels including disconnected material. No front interpolation."""
    remaining = arrival > seconds
    return remaining, remaining.sum(axis=0) * (z[1] - z[0])


def update_plan(old, p):
    """Direct parameter dependencies plus propagation through the process chain."""
    plan = optical_changes(old, p)

    def changed(*keys):
        return old is None or any(getattr(old, k) != getattr(p, k) for k in keys)

    if p.bulk_data:
        plan = dict.fromkeys(plan, False)
        plan["bulk"] = changed("import_stage", "bulk_data", "bulk_xz", "N", "dx", "dz", "m") or (
            old.films[old.m - 1][2] != p.films[p.m - 1][2]
        )
    elif old and old.bulk_data:
        plan = optical_changes(None, p)

    kinetics = ["model", "exponent"]
    if p.model == "ENHANCED MACK":
        kinetics += ["r_base", "k_enh", "k_inh", "inhibition"]
    else:
        kinetics += ["r_min", "r_max", "threshold"]
        if p.model.endswith("NORCH"):
            kinetics.append("notch")
        if p.model == "ENHANCED NORCH":
            kinetics.append("S")
    # Propagate dependencies only downstream of the supplied measurement.
    stage = p.import_stage if p.bulk_data else "bulk"
    reload_input = plan["bulk"]
    chain = ("bulk", "latent", "peb", "rate")
    start = chain.index(stage)
    for key in chain[:start]:
        plan[key] = False
    plan[stage] = reload_input
    for i, keys in enumerate((("dose", "C"), ("diffusion",), kinetics), 1):
        if i > start:
            plan[chain[i]] = plan[chain[i-1]] or changed(*keys)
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
    if previous is not None and ("z" not in previous[1] or "arrival_edges" in previous[1]):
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
    imported = p.import_stage if p.bulk_data else None
    if imported and plan[imported]:
        a = np.asarray(p.bulk_data, dtype=float)
        d = p.films[p.m - 1][2]
        nz = len(a)
        data = dict(z=(np.arange(nz) + 0.5) * (d / nz),
                    x=(np.arange(p.N) - (p.N - 1) / 2) * p.dx)
        data[imported] = a[:, None, :] if p.bulk_xz else a[:, :, None]
        if "bulk" in data:
            data.update(raw_bulk_peak=float(a.max()), bulk_factor=1.0)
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
    dz = data["z"][1] - data["z"][0]
    spacing = (dz, p.dx, p.dx)
    if plan["latent"] and imported != "latent":
        progress("曝光潜像", 0, 1)
        data["latent"] = np.exp(-p.C * p.dose * data["bulk"])
    if plan["peb"] and imported != "peb":
        progress("曝光后烘烤", 0, 1)
        sigma = p.diffusion / np.array(spacing)
        data["peb"] = gaussian_filter(
            data["latent"], sigma, mode="reflect", radius=np.ceil(3 * sigma).astype(int)
        )
    if plan["rate"] and imported != "rate":
        data["rate"] = development_rate(data["peb"], p)
    limit = None if p.full_development else p.seconds
    if plan["arrival"]:
        progress("全量显影" if p.full_development else "限时显影", 0, 1)
        data["arrival"] = fmm3d_develop(data["rate"], spacing, limit)
    data["remaining"], data["height"] = remaining_profile(data["arrival"], data["z"], p.seconds)
    if p.bulk_data:
        data["height"] = np.broadcast_to(data["height"], (p.N, p.N))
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
    args = (data["z"][-1], p.cd_low_pct, p.cd_high_pct, p.angle_pct)
    return [
        fit_profile(x, h[row, :], column, *args),
        fit_profile(x, h[:, column], row, *args),
    ]
