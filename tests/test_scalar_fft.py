"""Compare order imaging to per-source transforms for the 365.3 nm line preset."""

import unittest
from dataclasses import replace

import numpy as np

from standalone.litho import aerial_bulk
from tests.audit_scalar_air import preset


def compare(sigma):
    p = replace(preset(), sigma_o=sigma)
    r = aerial_bulk(p)
    x, y = r["x"], r["y"]
    mask = r["mask"]
    assert np.all(mask == mask[:, :1]) and p.films[0][0] == 1
    f = np.fft.fftfreq(p.N, d=p.dx)
    H = np.fft.ifftshift(r["pupil"])
    fixed2 = np.zeros_like(r["air"])
    fixed1 = np.zeros_like(y)
    shifted = np.zeros_like(y)

    def pupil(sx, fy):
        rho = np.hypot(sx, fy)
        keep = rho <= p.NA / p.wavelength
        q = p.wavelength * rho[keep]
        h = np.zeros_like(fy)
        h[keep] = ((1 - (p.mag * q) ** 2) / (1 - q**2)) ** 0.25
        return h

    for ray in r["source_rays"]:
        sx, sy = ray[:2] / p.mag
        weight = ray[2]
        wave = np.exp(2j * np.pi * sy * y)
        incident = mask * np.outer(wave, np.exp(2j * np.pi * sx * x))
        field = np.fft.ifft2(np.fft.fft2(incident) * H)
        fixed2 += weight * abs(field) ** 2

        # Exact X frequency for an infinite line; the common X phase cancels.
        tilted = mask[:, 0] * wave
        field = np.fft.ifft(np.fft.fft(tilted) * pupil(sx, f))
        fixed1 += weight * abs(field) ** 2

        # Evaluate the same input at shifted frequencies, without FFT bin rounding.
        fy = sy + f
        h = pupil(sx, fy)
        keep = h > 0
        basis = np.exp(2j * np.pi * np.outer(y, fy[keep]))
        spectrum = basis.conj().T @ tilted / p.N
        field = basis @ (spectrum * h[keep])
        shifted += weight * abs(field) ** 2

    return {
        "orders": r["air"],
        "shifted": np.broadcast_to(shifted[:, None], mask.shape),
        "fft1": np.broadcast_to(fixed1[:, None], mask.shape),
        "fft2": fixed2,
    }


class ScalarTransform(unittest.TestCase):
    def test_axial(self):
        results = compare(0)
        for field in results.values():
            np.testing.assert_allclose(field, results["orders"], atol=1e-11, rtol=0)

    def test_circular(self):
        results = compare(0.6)
        ref = results["orders"]
        np.testing.assert_allclose(results["shifted"], ref, atol=1e-11, rtol=0)
        # A fixed grid introduces variation along the infinitely long lines.
        self.assertGreater(np.ptp(results["fft2"], axis=1).max(), 0.1)
        self.assertGreater(np.max(abs(results["fft1"] - ref)), 0.01)


if __name__ == "__main__":
    unittest.main()
