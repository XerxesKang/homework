"""Independent 365.3 nm dense-line check using order sums and film boundary equations."""

import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.ndimage import convolve1d
from scipy.optimize import brentq

from standalone.litho import Settings, simulate
from tests.audit_rc import boundary

ROOT = Path(__file__).resolve().parents[1]
# At 50% duty all nonzero even orders vanish and orders |m| >= 5 miss the pupil.
ORDERS = np.array([-3, -1, 0, 1, 3])
NA, SIGMA, MAG = 0.65, 0.6, 0.25
SHIFT = ORDERS * 365.3 / (1600 * NA)
Y = (np.arange(240) - 119.5) * 20


def pupil(u, v):
    """One row per source, one column per order. Frequencies in pupil radii."""
    rho2 = u[:, None] ** 2 + (v[:, None] + SHIFT) ** 2
    q2 = NA**2 * np.minimum(rho2, 1)
    return (rho2 <= 1) * ((1 - MAG**2 * q2) / (1 - q2)) ** 0.25


def image(matrix, sampled=True):
    # Fourier series of a centred dark stripe. Sum 40 dark midpoints instead
    # of integrating the stripe by dividing each sinc coefficient by sinc(m/80).
    coeff = np.where(ORDERS == 0, 0.5, -0.5 * np.sinc(ORDERS / 2))
    if sampled:
        coeff /= np.sinc(ORDERS / 80)
    fields = coeff[:, None] * np.exp(2j * np.pi * np.outer(ORDERS, Y / 1600))
    return (fields.conj() * (matrix @ fields)).sum(axis=-2).real


def continuous(n=16):
    """Area-average the product of pupil amplitudes on the continuous disk."""
    # Split the vertical axis at pupil tips and pupil/source intersections.
    d = SHIFT[SHIFT != 0]
    breaks = np.r_[-SIGMA, SIGMA, 1 - d, -1 - d, (1 - SIGMA**2 - d**2) / (2 * d)]
    breaks = np.unique(np.clip(breaks, -SIGMA, SIGMA))
    g, w = leggauss(n)
    theta = np.pi * (g + 1) / 4
    total = np.zeros((5, 5))
    for lo, hi in zip(breaks, breaks[1:]):
        # A sine substitution removes square roots at the interval ends.
        vs = lo + (hi - lo) * np.sin(theta) ** 2
        weights = (hi - lo) * np.sin(2 * theta) * w * np.pi / 4
        for v, weight in zip(vs, weights):
            radius = np.sqrt(SIGMA**2 - v**2)
            edges = np.sqrt(np.maximum(0, 1 - (v + SHIFT) ** 2))
            edges = np.unique(np.clip(np.r_[0, edges, radius], 0, radius))
            for left, right in zip(edges, edges[1:]):
                u = left + (right - left) * (1 + g) / 2
                p = pupil(u, np.full_like(u, v))
                # The negative half has equal area and cancels the 1/2 Jacobian.
                total += weight * (right - left) * (p.T * w) @ p
    return total / (np.pi * SIGMA**2)


def resist(settings, u, v, pupil_values):
    # Solve all three interfaces simultaneously rather than recursing through
    # effective coefficients. Only the nonzero transmitted orders need a solve.
    src, order = np.nonzero(pupil_values)
    q = NA * np.hypot(u[src], v[src] + SHIFT[order])
    forward, backward, gamma, _ = boundary(q, settings, tm=False)
    z = np.arange(5, 700, 10)
    phase = np.exp(2j * np.pi * z[:, None] * gamma / 365.3)
    field = np.zeros((len(z), *pupil_values.shape), complex)
    field[:, src, order] = pupil_values[src, order] * (forward * phase + backward / phase)
    matrix = field.conj().transpose(0, 2, 1) @ field / len(u)
    return z, abs(1.72 + 0.024j) * image(matrix)


def rate(bulk):
    """Independent YZ check. X is uniform, so a normalized X kernel is identity."""
    m = np.exp(-0.008 * 206.4626 * bulk)
    for axis, step in enumerate((10, 20)):
        sigma = 36.2 / step
        r = int(np.ceil(3 * sigma))
        kernel = np.exp(-0.5 * (np.arange(-r, r + 1) / sigma) ** 2)
        m = convolve1d(m, kernel / kernel.sum(), axis=axis, mode="reflect")
    a = (21.67 / 19.67) * 0.35**20.67
    g = (1 - m) ** 20.67
    gate = (1 + a) * g / (a + g)
    return 115.6 * (1 - m) ** 1.97 * gate + 0.036 * (201.6 / 201.6**m) * (1 - gate) ** 2


def divisor_intervals(air_peak, bulk):
    """What single divisor could explain each rounded output? Diagnostic only."""
    def for_rate(target):
        return brentq(lambda d: rate(bulk / d).max() - target, 0.9, 1.2)

    # Rate is nonlinear: repeat exposure and PEB for every trial, never scale R.
    rounding = np.array([0.00005, 0, -0.00005])
    return np.array([
        air_peak / (1.1418 + rounding),
        bulk.max() / (1.0083 + rounding),
        [for_rate(target) for target in 75.3986 + rounding],
    ])


def check():
    preset = ROOT / "examples/scalar-air-365nm.json"
    settings = Settings(**json.loads(preset.read_text())["parameters"])
    result = simulate(settings)
    # Exact integer disk for linspace(-1,1,41), including all four axial tips.
    i, j = np.indices((41, 41)) - 20
    disk = i**2 + j**2 <= 12**2
    u, v = i[disk] / 20, j[disk] / 20
    p = pupil(u, v)
    assert np.array_equal(np.count_nonzero(p, axis=0), [167, 441, 441, 441, 167])
    discrete = p.T @ p / len(p)
    relative = p / p[:, 2:3]
    # Diagnostic only: project each source intensity onto the wafer normal.
    projected = p * (1 - NA**2 * (u**2 + v**2))[:, None] ** 0.25
    area = continuous()
    raw = image(discrete)
    aperture = (p > 0).astype(float)
    curves = {
        "absolute_rc": raw,
        "no_rc": image(aperture.T @ aperture / len(p)),
        "ideal_stripe": image(discrete, sampled=False),
        "relative_rc": image(relative.T @ relative / len(p)),
        "projected_source": image(projected.T @ projected / len(p)),
        "disk441_reference": raw / discrete[2, 2],
        "continuous_reference_only": raw / area[2, 2],
        "continuous_both": image(area) / area[2, 2],
    }
    z, bulk = resist(settings, u, v, p)
    assert np.count_nonzero(result["source"]) == 441
    np.testing.assert_array_equal(result["y"], Y)
    np.testing.assert_array_equal(result["z"], z)
    air_err = np.max(np.abs(result["air"] - raw[:, None]))
    bulk_err = np.max(np.abs(result["bulk"] - bulk[:, :, None]))
    speed = rate(bulk)
    rate_err = np.max(np.abs(result["rate"] - speed[:, :, None]))
    np.testing.assert_allclose([air_err, bulk_err], 0, atol=1e-12)
    np.testing.assert_allclose(rate_err, 0, atol=1e-10)
    peak = bulk.max(axis=1)
    depths = {
        "absolute_rc": peak,
        "disk441_reference": peak / discrete[2, 2],
        "continuous_reference_only": peak / area[2, 2],
        "ratio_to_air_peak": peak / raw.max(),
    }
    trials = {
        "absolute_rc": bulk,
        "no_rc": resist(settings, u, v, aperture)[1],
        "relative_rc": resist(settings, u, v, relative)[1],
        "projected_source": resist(settings, u, v, projected)[1],
        "disk441_reference": bulk / discrete[2, 2],
        "continuous_reference_only": bulk / area[2, 2],
    }
    peaks = {
        key: (curves[key].max(), data.max(), rate(data).max())
        for key, data in trials.items()
    }
    intervals = divisor_intervals(raw.max(), bulk)
    return curves, z, depths, peaks, intervals, (air_err, bulk_err, rate_err)


def table(x, columns):
    return np.column_stack((np.arange(1, len(x) + 1), x, *columns.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv-dir", type=Path, help="directory for air and depth CSVs")
    args = parser.parse_args()
    curves, z, depths, peaks, intervals, errors = check()
    print("Max |standalone - direct|: air %.3g, bulk %.3g, rate %.3g" % errors)
    print(f"{'case':28} {'air peak':>12} {'minimum':>12} {'mean':>12}")
    for key, y in curves.items():
        print(f"{key:28} {y.max():12.9f} {y.min():12.9f} {y.mean():12.9f}")
    print(f"{'case':28} {'first':>12} {'bulk peak':>12} {'z (nm)':>12}")
    for key, values in depths.items():
        print(f"{key:28} {values[0]:12.9f} {values.max():12.9f} {z[values.argmax()]:12d}")
    print(f"{'case':28} {'air peak':>12} {'bulk peak':>12} {'rate peak':>12}")
    for key, (air, bulk, speed) in peaks.items():
        print(f"{key:28} {air:12.9f} {bulk:12.9f} {speed:12.8f}")
    print("Inferred intensity divisors for four-decimal references (diagnostic only)")
    for key, (low, center, high) in zip(("air", "bulk", "rate"), intervals):
        print(f"{key:10} {center:.9f} [{low:.9f}, {high:.9f}]")
    center = pupil(np.zeros(1), np.zeros(1))
    stop = (center > 0).astype(float)
    print("On-axis air peaks: sampled %.9f, ideal stripe %.9f, sampled without RC %.9f"
          % (image(center.T @ center).max(), image(center.T @ center, False).max(),
             image(stop.T @ stop).max()))
    if args.csv_dir:
        args.csv_dir.mkdir(parents=True, exist_ok=True)
        for name, axis, x, columns in [("air", "y", Y, curves), ("depth", "z", z, depths)]:
            np.savetxt(
                args.csv_dir / f"scalar-{name}-365nm.csv",
                table(x, columns),
                delimiter=",",
                header=f"index,{axis}_nm," + ",".join(columns),
                comments="",
                fmt=["%d", "%d"] + ["%.12f"] * len(columns),
            )
