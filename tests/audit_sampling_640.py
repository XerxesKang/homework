"""Endpoint sensitivity of the 640-point scalar preset. No change to simulator defaults.

Run from the repository root with python -m tests.audit_sampling_640.
Use --write for the CSVs and --check-full to compare to the full 3D simulation.
"""
import argparse
import csv
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.optimize import brentq

from standalone import litho as lab
from tests.audit_rc import boundary
from tests.audit_scalar_air import ORDERS, pupil


ROOT = Path(__file__).resolve().parents[1]
CSV = ROOT / "docs/sampling-640.csv"
HEIGHTS = ROOT / "docs/sampling-640-heights.csv"
NODES = ROOT / "docs/sampling-640-nodes.csv"


def settings():
    path = ROOT / "examples/slitho-365nm-scalar-441.json"
    p = lab.Settings(**json.loads(path.read_text())["parameters"])
    p.validate()
    assert p.open_frame and not p.relative_rc and not p.bulk_target
    assert (p.N, p.dx, p.dz, p.films[p.m - 1][2]) == (640, 2.5, 2.5, 700)
    assert (p.wavelength, p.NA, p.mag, p.pitch, p.cd) == (365.3, .65, .25, 6400, 3200)
    assert p.imaging == "scalar" and p.invert and not p.rotation and not p.defocus
    return p


def grids(length, count):
    # Preserve step except in the deliberate fixed-count control.
    nodes = np.linspace(0, length, count + 1)
    return {
        "mid": (nodes[1:] + nodes[:-1]) / 2,
        "start": nodes[:-1],
        "end": nodes[1:],
        "both_step": nodes,
        "both_count": np.linspace(0, length, count),
    }


def transmission(p):
    """Compute the scalar amplitudes and propagation constants for each admitted ray.

    One period of the same 640 mask pixels for every wafer grid. Only 0,
    +/-1 and +/-3 can contribute at this duty cycle and pupil cutoff.
    """
    w, sx, sy = lab.illumination(p)
    scale = p.mag * p.NA / p.wavelength
    amp = pupil(sx / scale, sy / scale) * np.sqrt(w[w > 0])[:, None]
    clear = np.sum(amp[:, ORDERS == 0] ** 2)
    coeff = np.where(ORDERS == 0, .5, -.5 * np.sinc(ORDERS / 2)) / np.sinc(ORDERS / p.N)
    amp *= coeff / np.sqrt(clear)
    i, j = np.nonzero(amp)
    q = p.wavelength * np.hypot(sx[i], sy[i] + ORDERS[j] / p.pitch) / p.mag
    # Independent simultaneous TE boundary solve at the actual 700 nm thickness.
    f, b, gamma, _ = boundary(q, p, tm=False)
    return clear, amp, i, j, f, b, gamma


def optics(p, depths):
    """Accumulate order-pair intensities before evaluation at arbitrary Y and Z."""
    clear, amp, i, j, f, b, gamma = transmission(p)
    n = abs(complex(*p.films[p.m - 1][:2]))
    matrices = []
    for start in range(0, len(depths), 32):
        z = depths[start:start+32]
        phase = np.exp(2j * np.pi * z[:, None] * gamma / p.wavelength)
        field = np.zeros((len(z), *amp.shape), complex)
        field[:, i, j] = amp[i, j] * (f * phase + b / phase)
        matrices.append(n * (field.conj().transpose(0, 2, 1) @ field))
    return len(amp), clear, amp.T @ amp, np.concatenate(matrices)


def image(matrix, y, pitch):
    wave = np.exp(2j * np.pi * np.outer(ORDERS, y / pitch))
    return (wave.conj() * (matrix @ wave)).sum(axis=-2).real


def process(p, bulk, y, z):
    # X is invariant. The normalized X convolution is the identity.
    dz, dy = z[1] - z[0], y[1] - y[0]
    latent = np.exp(-p.C * p.dose * bulk)
    sigma = p.diffusion / np.array([dz, dy])
    peb = gaussian_filter(latent, sigma, mode="reflect", radius=np.ceil(3 * sigma).astype(int))
    rate = lab.development_rate(peb, p)
    arrival = lab.fmm3d_develop(rate, [dz, dy], p.seconds)
    remaining, height = lab.remaining_profile(arrival, z, p.seconds)
    return dict(bulk=bulk, latent=latent, peb=peb, rate=rate, arrival=arrival,
                remaining=remaining, height=height)


def measure(p, run, y, z):
    def fit(d):
        return lab.fit_profile(y, run["height"], len(y)//2, d,
                               p.cd_low_pct, p.cd_high_pct, p.angle_pct)

    profile = fit(z[-1])  # Same basis as cursor_profiles in the workbench.
    fixed = fit(p.films[p.m - 1][2])
    bulk = run["bulk"]
    rows, cols = np.where(abs(bulk - bulk.max()) < 1e-12)
    first = np.min(run["arrival"][-1])
    assert len(set(rows)) == 1 and np.isfinite(first)
    return dict(
        ny=len(y), nz=len(z), dy_nm=y[1]-y[0], dz_nm=z[1]-z[0],
        y0_nm=y[0], y1_nm=y[-1], z0_nm=z[0], z1_nm=z[-1],
        air_max=run["air"].max(), bulk_max=bulk.max(), peak_row=rows[0]+1,
        peak_cols="/".join(map(str, cols+1)), peak_z_nm=z[rows[0]],
        peak_y_nm="/".join(f"{t:.7g}" for t in y[cols]), bulk_min=bulk.min(),
        latent_min=run["latent"].min(), latent_max=run["latent"].max(),
        peb_min=run["peb"].min(), peb_max=run["peb"].max(),
        rate_max_nm_s=run["rate"].max(), earliest_last_plane_s=first,
        height_max_nm=run["height"].max(), cd_nm=profile["mean_cd"],
        left_deg=profile["angles"][0], right_deg=profile["angles"][1],
        cd_ref700_nm=fixed["mean_cd"], left_ref700_deg=fixed["angles"][0],
        right_ref700_deg=fixed["angles"][1],
    )


def audit(p, check_full=False):
    ys = {key: a - 800 for key, a in grids(1600, p.N).items()}
    zs = grids(700, 280)
    depths = np.unique(np.concatenate(list(zs.values())))
    count, clear, air, bulk = optics(p, depths)
    assert count == (1257 if p.sigma_grid else 441)
    for ky, y in ys.items():
        aerial = image(air, y, p.pitch * p.mag)
        for kz, z in zs.items():
            if ky != "mid" and kz not in ("mid", ky):
                continue
            intensity = image(bulk[np.searchsorted(depths, z)], y, p.pitch * p.mag)
            run = process(p, intensity, y, z)
            run["air"] = aerial
            if ky == kz == "mid" and check_full:
                full = lab.simulate(p)
                for key, values in run.items():
                    np.testing.assert_allclose(values, full[key][..., 0], rtol=0, atol=1e-9)
                del full
            row = dict(sources=count, y_grid=ky, z_grid=kz, open_frame=clear,
                       **measure(p, run, y, z))
            yield row, run


def nodes(a):
    """Bilinear half-cell shift, extending the nearest cell at each boundary."""
    v = np.pad(a, 1, mode="edge")
    return (v[1:, 1:] + v[:-1, 1:] + v[1:, :-1] + v[:-1, :-1]) / 4


def node_trials(p, mid, direct):
    """Which quantity is mapped to the 281 x 641 development grid?"""
    y = np.arange(-800, 801, 2.5)
    z = np.arange(0, 701, 2.5)
    sigma = p.diffusion / p.dz
    baked = gaussian_filter(nodes(mid["latent"]), sigma, mode="reflect",
                            radius=int(np.ceil(3 * sigma)))
    for stage, peb in (("direct", direct["peb"]), ("latent", baked),
                       ("peb", nodes(mid["peb"])), ("rate", mid["peb"])):
        rate = nodes(mid["rate"]) if stage == "rate" else lab.development_rate(peb, p)
        assert rate.shape == (len(z), len(y))
        arrival = lab.fmm3d_develop(rate, [p.dz, p.dx], p.seconds)
        _, height = lab.remaining_profile(arrival, z, p.seconds)
        fit = lab.fit_profile(y, height, 320, z[-1], p.cd_low_pct, p.cd_high_pct, p.angle_pct)
        yield dict(transfer=stage, peb_min=peb.min(), peb_max=peb.max(),
                   rate_max_nm_s=rate.max(), earliest_last_plane_s=arrival[-1].min(),
                   cd_nm=fit["mean_cd"], angle_deg=fit["angles"][0])


def table(path, rows, write):
    if write:
        with path.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        return
    with path.open(newline="") as f:
        saved = list(csv.DictReader(f))
    assert len(rows) == len(saved)
    for row, old in zip(rows, saved):
        for key, value in row.items():
            if isinstance(value, str):
                assert value == old[key], (key, value, old[key])
            else:
                np.testing.assert_allclose(value, float(old[key]), atol=1e-9, rtol=0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--check-full", action="store_true", help="Requires several GB of memory")
    args = parser.parse_args()
    rows = []
    profiles = {"y_nm": grids(1600, 640)["mid"] - 800}
    for sigma_grid in (False, True):
        p = replace(settings(), sigma_grid=sigma_grid)
        for row, run in audit(p, args.check_full):
            rows.append(row)
            if not sigma_grid and row["y_grid"] == "mid":
                profiles[row["z_grid"] + "_nm"] = run["height"]
            if not sigma_grid and row["y_grid"] == row["z_grid"]:
                if row["y_grid"] == "mid":
                    mid = run
                if row["y_grid"] == "both_step":
                    direct = run
            print("{sources} {y_grid:10s} {z_grid:10s} I={bulk_max:.8f} "
                  "CD={cd_nm:.4f} nm SWA={left_deg:.4f}°".format(**row))
    p = settings()
    table(CSV, rows, args.write)
    table(NODES, list(node_trials(p, mid, direct)), args.write)
    # Conditional implications of the supplied S-Litho extrema, not fit targets.
    print("Bulk min from latent max:", -np.log(.9923) / (p.C * p.dose))
    print("PEB min from rate max:", brentq(lambda m: lab.development_rate(m, p) - 75.9385, 0, 1))
    heights = np.column_stack(list(profiles.values()))
    if args.write:
        np.savetxt(HEIGHTS, heights, fmt="%.14g", delimiter=",",
                   header=",".join(profiles), comments="")
    else:
        np.testing.assert_allclose(heights, np.loadtxt(HEIGHTS, delimiter=",", skiprows=1),
                                   rtol=0, atol=1e-9)


if __name__ == "__main__":
    main()
