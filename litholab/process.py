"""Exposure, post-exposure bake and positive-tone dissolution."""

import numpy as np
import skfmm
from scipy.ndimage import gaussian_filter

if __package__:
    from .optics import Settings, aerial_bulk


def development_rate(peb, p):
    a = (p.notch + 1) / (p.notch - 1) * (1 - p.threshold) ** p.notch
    reacted = 1 - np.clip(peb, 0, 1)
    gate = reacted**p.notch
    return (
        p.r_max * reacted**p.exponent * (a + 1) * gate / (a + gate)
        + p.r_min * p.S**reacted
    )


def fmm3d_develop(rate, spacing):
    """First-order isotropic Eikonal solve with an exposed z=0 seed plane."""
    if not np.isfinite(rate).all() or rate.min() <= 0:
        raise ValueError("显影速率须为正且有限")
    seed = np.ones_like(rate)
    seed[0] = 0
    return skfmm.travel_time(seed, rate, dx=list(spacing), order=1)


def remaining_profile(arrival, z, seconds):
    """First retained point in each column, with linear sub-voxel interpolation."""
    remaining = arrival > seconds
    upper = remaining.argmax(axis=0)
    lower = np.maximum(0, upper - 1)

    def sample(index):
        return np.take_along_axis(arrival, index[None], axis=0)[0]

    a, b = sample(lower), sample(upper)
    fraction = np.divide(seconds - a, b - a, out=np.zeros_like(a), where=b > a)
    surface = z[lower] + fraction * (z[upper] - z[lower])
    return remaining, np.where(remaining.any(axis=0), z[-1] - surface, 0)


PROCESS_FIELDS = {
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
}


def simulate(p=None, progress=lambda *_: None, *, dense=False, previous=None):
    """Volumes are (z,y,x) in nm. previous is a read-only (Settings, result) pair."""
    if p is None:
        p = Settings()
    p.validate()
    changed = set()
    if previous is not None:
        old, results = previous
        changed = {key for key in vars(p) if getattr(old, key) != getattr(p, key)}
    if previous is None or not changed.issubset(PROCESS_FIELDS):
        data = aerial_bulk(
            p, lambda i, total: progress("矢量成像", i, total), dense=dense
        )
    else:
        data = results.copy()
    if "arrival" not in data or changed - {"seconds"}:
        progress("曝光与烘烤", 0, 1)
        spacing = (data["z"][1], p.dx, p.dx)
        sigma = p.diffusion / np.array(spacing)
        latent = np.exp(-p.C * p.dose * data["bulk"])
        peb = gaussian_filter(
            latent, sigma, mode="reflect", radius=np.ceil(3 * sigma).astype(int)
        )
        rate = development_rate(peb, p)
        progress("三维快速行进法显影", 0, 1)
        arrival = fmm3d_develop(rate, spacing)
        data.update(latent=latent, peb=peb, rate=rate, arrival=arrival)
    data["remaining"], data["height"] = remaining_profile(
        data["arrival"], data["z"], p.seconds
    )
    return data
