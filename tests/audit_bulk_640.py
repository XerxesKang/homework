"""Compare native and registered YZ images of the 441-source scalar preset.

python -m tests.audit_bulk_640 [--write] [--mat sections.mat]
"""
import argparse

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.io import savemat

from tests.audit_sampling_640 import ROOT, ORDERS, grids, image, optics, settings, table, transmission


def sections(p):
    ys = {key: v - 800 for key, v in grids(1600, 640).items()}
    zs = grids(700, 280)
    depths = np.unique(np.concatenate(list(zs.values())))
    count, _, _, matrix = optics(p, depths)
    assert count == 441
    data = {}
    for ky, y in ys.items():
        for kz, z in zs.items():
            if ky != "mid" and kz not in ("mid", ky):
                continue
            bulk = image(matrix[np.searchsorted(depths, z)], y, p.pitch * p.mag)
            data[f"Y_{ky}_Z_{kz}"] = dict(y=y, z=z, bulk=bulk)
    # The same physical nodes must give the same intensity, even at the two
    # interfaces. In particular, adding an endpoint cannot move a standing wave.
    for k, crop in (("start", slice(None, -1)), ("end", slice(1, None))):
        for ky, kz in (("mid", k), (k, "mid"), (k, k)):
            parent = f"Y_{'mid' if ky == 'mid' else 'both_step'}_Z_{'mid' if kz == 'mid' else 'both_step'}"
            zy = tuple(slice(None) if axis == "mid" else crop for axis in (kz, ky))
            np.testing.assert_allclose(data[f"Y_{ky}_Z_{kz}"]["bulk"], data[parent]["bulk"][zy],
                                       atol=1e-13, rtol=0)
    return data


def residuals(case, ref):
    """Common 278 x 638 cell centers. Exclude the outer ring, never extrapolate."""
    z, y = ref["z"][1:-1], ref["y"][1:-1]
    for a, b in ((z, case["z"]), (y, case["y"])):
        assert b[0] <= a[0] and a[-1] <= b[-1]
    for order in (1, 3):
        interp = RectBivariateSpline(case["z"], case["y"], case["bulk"], kx=order, ky=order)
        yield interp(z, y) - ref["bulk"][1:-1, 1:-1]


def metrics(key, case, ref):
    a, b = case["bulk"], ref["bulk"]
    # Comparing equal array indices tests a file-diff workflow only. Do not
    # truncate 281/641 arrays to force agreement with the 280/640 reference.
    same_size = a.shape == b.shape
    diff = a - b if same_size else None
    lin, cubic = residuals(case, ref)
    r, c = np.where(np.abs(a - a.max()) < 1e-12)
    assert len(set(r)) == 1 and len(c) == 2
    return dict(case=key, nz=len(a), ny=a.shape[1], minimum=a.min(), peak=a.max(),
                peak_z_nm=case["z"][r[0]], peak_abs_y_nm=case["y"][c[-1]],
                peak_row=r[0]+1, peak_col1=c[0]+1, peak_col2=c[-1]+1,
                index_max=np.abs(diff).max() if same_size else "",
                index_rmse=np.sqrt(np.mean(diff**2)) if same_size else "",
                linear_max=np.abs(lin).max(), linear_rmse=np.sqrt(np.mean(lin**2)),
                cubic_max=np.abs(cubic).max(), cubic_rmse=np.sqrt(np.mean(cubic**2)))


def interpolation_bound(p, step):
    """Conservative upper bound on a missed peak between two-dimensional samples.

    In the resist each term is a forward or backward exponential. Bound its
    modulus at the interface where it is largest, then sum within each source.
    Common incident lateral phase cancels in the squared field.
    """
    _, amp, i, j, f, b, gamma = transmission(p)
    n, k, depth = p.films[p.m - 1]
    kz = 2 * np.pi * gamma / p.wavelength
    ky = 2 * np.pi * ORDERS[j] / (p.pitch * p.mag)
    assert np.all(kz.imag >= 0)
    terms = np.abs(amp[i, j]) * (np.abs(f) + np.abs(b) * np.exp(kz.imag * depth))
    s = np.bincount(i, weights=terms)
    # |I''| <= 4 |n+ik| K^2 sum(s^2), K = largest component wave number.
    # Tensor linear interpolation has error <= h^2(max|Iyy|+max|Izz|)/8.
    return step**2 / 2 * np.hypot(n, k) * (s @ s) * (max(abs(kz))**2 + max(abs(ky))**2)


def fine_peak(p):
    """Scan the entire closed YZ domain, then refine near one of the two peaks."""
    dy = .25
    z = np.arange(0, 700 + dy, dy)
    y = np.arange(-800, 800 + dy, dy)
    matrix = optics(p, z)[-1]
    peak = -np.inf
    for start in range(0, len(z), 32):
        block = image(matrix[start:start+32], y, p.pitch * p.mag)
        r, c = np.unravel_index(block.argmax(), block.shape)
        if block[r, c] > peak:
            peak, z0, y0 = block[r, c], z[start+r], abs(y[c])
    offsets = np.arange(-25, 26) * .01
    patch = image(optics(p, z0 + offsets)[-1], y0 + offsets, p.pitch * p.mag)
    i, j = np.unravel_index(patch.argmax(), patch.shape)
    upper = peak + interpolation_bound(p, dy)
    assert peak <= patch[i, j] <= upper
    return dict(scan_max=peak, refined_peak=patch[i, j], abs_y_nm=y0 + offsets[j],
                z_nm=z0 + offsets[i], upper_bound=upper)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate the CSV results")
    parser.add_argument("--mat", help="Save all native YZ sections and coordinates")
    args = parser.parse_args()
    p = settings()
    data = sections(p)
    ref = data["Y_mid_Z_mid"]
    rows = [metrics(key, case, ref) for key, case in data.items()]
    peak = fine_peak(p)
    table(ROOT / "docs/bulk-640.csv", rows, args.write)
    table(ROOT / "docs/bulk-640-peak.csv", [peak], args.write)
    if args.mat:
        savemat(args.mat, data, do_compression=True)
    print(f"{len(rows)} grids, peak estimates and bound: {peak}")


if __name__ == "__main__":
    main()
