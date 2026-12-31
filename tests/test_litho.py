import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

from build import bundle
from litholab.optics import (
    E_trans_coeff_eff,
    Jones_Polar_ex,
    Settings,
    aerial_bulk,
    film_stack,
    illumination,
    make_mask,
)
from litholab.process import fmm3d_develop, remaining_profile, simulate


class Polarization(unittest.TestCase):
    def test_ill_ex(self):
        assert_allclose(Jones_Polar_ex(0, 0, 365), np.eye(3))
        phi = np.array([0, 0.3, 2.1, -1.9])
        s, c = np.sin(phi), np.cos(phi)
        h = 0.8
        j = Jones_Polar_ex(h * c / 365, h * s / 365, 365)
        expected = np.array(
            [
                [s * s + 0.6 * c * c, -0.4 * c * s, h * c],
                [-0.4 * c * s, c * c + 0.6 * s * s, h * s],
                [-h * c, -h * s, 0.6 + 0 * phi],
            ]
        )
        assert_allclose(j, expected.transpose(2, 0, 1), atol=1e-14)
        assert_allclose(j.swapaxes(1, 2) @ j, np.tile(np.eye(3), (4, 1, 1)), atol=1e-14)
        assert_allclose(np.linalg.det(j), 1)


class Films(unittest.TestCase):
    def test_normal_incidence(self):
        for pol in "sp":
            stack = film_stack(pol, 0, [1, 1.5], [0, 0], [np.inf, np.inf], 365)
            assert_allclose(stack.r, [-0.2, 0])
            assert_allclose(stack.t, [1, 0.8])
            assert_allclose(stack.alpha, 0)

    def test_brewster_and_total_internal_reflection(self):
        brewster = film_stack("p", np.arctan(1.5), [1, 1.5], [0, 0], [0, 0], 365)
        self.assertLess(abs(brewster.r[0]), 1e-14)
        for pol in "sp":
            stack = film_stack(pol, 1.0, [1.5, 1], [0, 0], [0, 0], 365)
            self.assertAlmostEqual(abs(stack.r[0]), 1.0)
            self.assertGreater(stack.kz[1].imag, 0)
            assert_allclose(
                np.cos(stack.theta[1]), stack.kz[1] * 365 / (2 * np.pi), atol=1e-14
            )

    def test_lossless_multilayer(self):
        inc = np.linspace(0, 1.15, 20)
        n = [1, 1.7, 1.2, 2.3, 1.45]
        for pol in "sp":
            stack = film_stack(pol, inc, n, [0] * 5, [0, 700, 200, 87, 0], 365)
            flux = stack.kz[-1].real / stack.kz[0].real
            assert_allclose(
                abs(stack.r[0]) ** 2 + flux * abs(stack.t[-1]) ** 2, 1, atol=1e-13
            )
            assert_allclose(
                np.array(n)[:, None] * np.sin(stack.theta),
                np.tile(np.sin(inc), (5, 1)),
                atol=1e-13,
            )

    def test_quarter_wave_coating(self):
        n = [1, 1.5, 2.25]
        t, r, a, angle = E_trans_coeff_eff("s", 0, n, [0] * 3, [0, 365 / 6, 0], 2, 365)
        assert_allclose([t, r, a, angle], [0.8 / 0.96, -0.2, 1j, 0], atol=1e-14)
        self.assertAlmostEqual(
            abs(film_stack("s", 0, n, [0] * 3, [0, 365 / 6, 0], 365).r[0]), 0
        )

    def test_absorbing_film(self):
        n, k, d = np.array(Settings().films, float).T
        st = film_stack("s", 0, n, k, d, 365)
        assert_allclose(st.alpha, 4 * np.pi * k / 365)
        *_, alpha = E_trans_coeff_eff("s", 0, n, k, d, 2, 365, return_alpha=True)
        assert_allclose(alpha, st.alpha[1])
        assert_allclose(abs(st.phase[1:-1]) ** 2, np.exp(-st.alpha[1:-1] * d[1:-1]))
        # Single-film Airy sum at normal incidence, semi-infinite backing.
        t, r, a, _ = E_trans_coeff_eff("p", 0, n[:3], k[:3], d[:3], 2, 365)
        n1, n2 = n[1:3] + 1j * k[1:3]
        rho = (n1 - n2) / (n1 + n2)
        assert_allclose(r, rho)
        assert_allclose(t, 2 / (1 + n1) / (1 + (1 - n1) / (1 + n1) * rho * a * a))


class Imaging(unittest.TestCase):
    def test_shared_grid(self):
        for n in (15, 65, 513, 514):
            p = Settings(N=n, Ns=1, sigma_i=0, dz=700, mask_type="isolatedLine")
            r = aerial_bulk(p)
            self.assertEqual(r["air"].shape, (n, n))
            self.assertEqual(r["mask"].shape, (n, n))
            self.assertEqual(r["frequency"][n // 2], 0)
            assert_allclose(r["mask_axis"] * p.mag, r["x"])
            assert_allclose(r["x"], (np.arange(n) - (n - 1) / 2) * p.dx)
            if n == 65:
                q = replace(p, mask_type="txt", mask_data=r["mask"])
                ref = aerial_bulk(q, dense=True)
                fast = aerial_bulk(q)
                for key in ("air", "bulk"):
                    assert_allclose(r[key], ref[key], atol=1e-12)
                    assert_allclose(fast[key], ref[key], atol=1e-12)

    def test_separable_spectrum(self):
        p = Settings()
        x, mask = make_mask(p)
        X, Y = np.meshgrid(x, x)
        _, sx, sy = illumination(p)
        for fx, fy in zip(sx[:4], sy[:4]):
            mid = p.N // 2
            t = np.fft.fft2(mask * np.exp(2j * np.pi * (fx * X + fy * Y)))
            tx = np.fft.fft(mask[mid, :] * np.exp(2j * np.pi * fx * x))
            ty = np.fft.fft(mask[:, mid] * np.exp(2j * np.pi * fy * x))
            assert_allclose(t, ty[:, None] * tx, atol=1e-11)

    def test_small_fft_matches_dense(self):
        p = Settings(N=64, Ns=7, dz=70, defocus=210, pol_deg=33, length=8000, periods=3)
        fast = aerial_bulk(p)
        dense = aerial_bulk(p, dense=True)
        for key in ["air", "bulk"]:
            assert_allclose(fast[key], dense[key], atol=5e-14, rtol=0)

    def test_uniform_off_grid_and_standing_wave(self):
        p = Settings(mask_type="txt", mask_data=((1.0,),))
        r = aerial_bulk(p)
        assert_allclose(np.ptp(r["bulk"], axis=(1, 2)), 0, atol=1e-13)
        assert_allclose(r["air"], 1, atol=1e-12)
        assert_allclose(r["bulk"][0]*r["clear_intensity"], 1.0097895102763468, atol=1e-12, rtol=0)
        # Apodization preserves the normal flux of the clear-field rays.
        rays = r["uniform_orders"]
        s2 = p.wavelength**2 * np.sum(rays[:, 2:4].real ** 2, axis=1)
        power = np.sum(abs(rays[:, 5:8]) ** 2, axis=1)
        assert_allclose(
            power * np.sqrt(1 - s2),
            r["source_rays"][:, 2] * np.sqrt(1 - p.mag**2 * s2),
            atol=1e-14,
        )
        q = replace(
            p,
            Ns=1,
            sigma_i=0,
            dz=365 / 6,
            films=((1, 0, 0), (1.5, 0, 365 / 3), (1, 0, 0)),
        )
        wave = aerial_bulk(q)
        assert_allclose(wave["bulk"][:, 0, 0], 13 / 12, atol=1e-13)
        self.assertNotIn("bulk_edges", wave)
        assert_allclose(aerial_bulk(replace(q, invert=True))["bulk"], 0)

    def test_uniform_mask_no_contrast(self):
        p = Settings(
            N=32,
            Ns=1,
            sigma_i=0,
            pitch=50000,
            dz=100,
            films=((1, 0, 0), (1, 0, 700), (1, 0, 0)),
        )
        result = aerial_bulk(p)
        assert_allclose(result["bulk"], 1)
        assert_allclose(result["air"], 1)

    def test_invalid_parameters(self):
        for p in (
            Settings(sigma_o=0.1),
            Settings(Ns=1),
            Settings(N=0),
            Settings(N=32.5),
            Settings(dz=0),
            Settings(m=4),
            Settings(NA=1.2),
            Settings(dx=200),
        ):
            with self.assertRaises(ValueError):
                aerial_bulk(p)


class Resist(unittest.TestCase):
    def test_constant_rate(self):
        arrival = fmm3d_develop(np.full((8, 9, 10), 2.0), (10, 20, 20))
        z = np.arange(8) * 10
        assert_allclose(arrival, np.broadcast_to(z[:, None, None] / 2, arrival.shape))
        # Threshold the actual floating-point arrival, including exact ties.
        for t in [0, 2.5, arrival[4, 0, 0], 50]:
            remaining, height = remaining_profile(arrival, z, t)
            assert_allclose(height, 10 * np.count_nonzero(arrival[:, 0, 0] > t))
            assert_allclose(remaining, arrival > t)

    def test_cache_and_exposure(self):
        p = Settings(N=48, Ns=5, dz=50)
        a = simulate(p)
        self.assertGreater(a["bulk"].max(), 0.1)
        assert_allclose(a["latent"], np.exp(-p.C * p.dose * a["bulk"]))
        self.assertAlmostEqual(
            a["latent"].mean(),
            a["peb"].mean(),
        )
        b = simulate(replace(p, seconds=0), previous=(p, a))
        self.assertIs(a["arrival"], b["arrival"])
        assert_allclose(b["height"], 650)
        c = simulate(replace(p, dose=0), previous=(p, a))
        self.assertIs(c["bulk"], a["bulk"])
        assert_allclose(c["rate"], p.r_min)
        assert_allclose(c["height"], 650)
        d = simulate(replace(p, NA=0.65), previous=(p, a))
        self.assertIsNot(d["bulk"], a["bulk"])


class Packaging(unittest.TestCase):
    def test_bundle_matches_sources(self):
        script = Path(__file__).resolve().parents[1] / "standalone/litho.py"
        self.assertEqual(script.read_text(encoding="utf8"), bundle())


if __name__ == "__main__":
    unittest.main()
