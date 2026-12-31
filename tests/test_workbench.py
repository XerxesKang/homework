"""Numerical and interchange checks for the Python and MATLAB workbenches."""

import json
import tempfile
import unittest
import zipfile
from dataclasses import asdict, replace
from io import BytesIO
from pathlib import Path
from unittest.mock import patch

import numpy as np
import skfmm
from numpy.testing import assert_allclose, assert_array_equal
from scipy.io import loadmat

from litholab.__main__ import (
    Experiment,
    export_mat,
    export_text,
    export_zip,
    matlab_archive,
    parameter_file,
    parse_settings,
    preview,
    view,
)
from litholab.optics import (
    FULL,
    Settings,
    Zernike37,
    aerial_bulk,
    fringe_modes,
    make_mask,
    ray_fields,
    read_matrix,
    source_fields,
)
from litholab.process import (
    development_rate,
    fit_profile,
    fmm3d_develop,
    simulate,
    update_plan,
)

EXAMPLES = Path(__file__).resolve().parents[1] / "matlab/examples"


def example():
    return parse_settings(
        {
            "source_type": "txt",
            "mask_type": "txt",
            "polarization": "s",
            "source_data": (EXAMPLES / "source.txt").read_text(),
            "mask_data": (EXAMPLES / "mask.txt").read_text(),
            "full_development": False,
        }
    )


class Inputs(unittest.TestCase):
    def test_settings_file(self):
        p = replace(
            example(),
            N=24,
            dz=180,
            polarization="unpolarized",
            wave_data=((0.015,),),
            rectangles=((0, 0, 100, 200, 0.8),),
            zernike=np.arange(37) * 0.001,
            full_development=False,
            dose=173.5,
        )
        doc = {
            "schema": "LithoLab/settings/1",
            "parameters": asdict(p),
            "matlab": {"dense": False, "use_mex": False},
        }
        doc["parameters"]["wave_data"] = "0.015"
        saved = json.loads(json.dumps(parameter_file(doc)))
        self.assertEqual(saved["matlab"], doc["matlab"])
        restored = parse_settings(parameter_file(saved)["parameters"])
        self.assertEqual(restored, p)
        original, replayed = simulate(p), simulate(restored)
        self.assertAlmostEqual(original["air_scale"] * original["clear_intensity"], p.films[0][0])
        self.assertAlmostEqual(original["bulk_scale"] * original["clear_intensity"], np.hypot(*p.films[p.m - 1][:2]))
        assert_allclose(original["latent"], np.exp(-p.C * p.dose * original["bulk"]))
        for key in ("air", "bulk", "height"):
            assert_array_equal(original[key], replayed[key])
        for change in (
            {"zernike": [1]},
            {"source_data": [[1, 2]]},
            {"mask_data": []},
            {"N": 0},
        ):
            with self.assertRaises(ValueError):
                parameter_file(
                    {**saved, "parameters": {**saved["parameters"], **change}}
                )
        del saved["parameters"]["seconds"]
        with self.assertRaises(ValueError):
            parameter_file(saved)

    def test_rectangular_mask_settings_file(self):
        for txt, expected in (
            ("0 0.25 1\n0.75 0.5 0", [[0, 0.25, 1], [0.75, 0.5, 0]]),
            ("0 0.25 1", [[0, 0.25, 1]]),
            ("0\n0.25\n1", [[0], [0.25], [1]]),
            ("0 1\n0.25 0", [[0, 1], [0.25, 0]]),
            ("0.25", [[0.25]]),
        ):
            with self.subTest(shape=np.shape(expected)):
                p = replace(example(), N=24, dz=180, mask_data=read_matrix(txt))
                doc = {
                    "schema": "LithoLab/settings/1",
                    "parameters": {**asdict(p), "mask_data": txt},
                }
                saved = json.loads(json.dumps(parameter_file(doc)))
                self.assertEqual(saved["parameters"]["mask_data"], expected)
                checked = parameter_file(saved)
                restored = parse_settings(checked["parameters"])
                self.assertEqual(restored, p)
                self.assertEqual(json.loads(json.dumps(checked)), saved)
                original, replayed = simulate(p), simulate(restored)
                for key in ("mask", "air", "bulk", "height"):
                    assert_array_equal(original[key], replayed[key])

        doc = {"schema": "LithoLab/settings/1", "parameters": asdict(p)}
        for change in (
            {"mask_data": []},
            {"mask_data": [[], []]},
            {"mask_data": [[1, 0], [0]]},
            {"mask_data": [[0, 1.01]]},
            {"mask_data": [[-0.01, 1]]},
            {"mask_data": [[0, float("nan")]]},
            {"mask_data": [[0, float("inf")]]},
            {"source_data": [[1, 2, 3], [1, 2, 3]]},
            {"wave_data": [[1, 2, 3], [1, 2, 3]]},
            {"rectangles": [[0, 0, 100, 100]]},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                parameter_file({**doc, "parameters": {**doc["parameters"], **change}})

    def test_unpolarized(self):
        for kind, mode in (
            ("denseLines", "A"),
            ("isolatedHole", "B"),
            ("denseHoles", "A"),
        ):
            p = Settings(
                N=32,
                Ns=5,
                dz=200,
                mask_type=kind,
                ez_mode=mode,
                polarization="unpolarized",
                full_development=False,
            )
            r = simulate(p)
            x, y = [aerial_bulk(replace(p, polarization=pol)) for pol in ("x", "y")]
            for key in ("air", "air3d", "bulk"):
                assert_allclose(r[key], (x[key] + y[key]) / 2, atol=1e-12)
            assert_allclose(
                r["latent"],
                np.exp(-p.C * p.dose * (x["bulk"] + y["bulk"]) / 2),
                atol=1e-12,
            )
            rays = r["source_rays"]
            assert_allclose(rays[::2, :3], rays[1::2, :3])
            assert_allclose(rays[:, 2].sum(), 1)
            assert_allclose(rays[::2, 3:], x["source_rays"][:, 3:])
            assert_allclose(rays[1::2, 3:], y["source_rays"][:, 3:])
            reconstructed = sum(
                np.sum(abs(ray_fields(r, j + 1, 1)["bulk"]) ** 2, axis=-1)
                for j in range(len(rays))
            )
            assert_allclose(reconstructed * r["bulk_scale"], r["bulk"][0], atol=1e-12)

    @patch("threading.Thread.start", lambda worker: worker.run())
    def test_cancel_preserves_last_result(self):
        exp = Experiment(Settings(N=9, Ns=1, sigma_i=0, seconds=0))
        self.assertFalse(exp.initial.full_development)
        exp.start(exp.initial)
        self.assertEqual(exp.status["state"], "done")
        previous = exp.result
        interrupted = []

        def interrupt(p, progress, previous):
            exp.stop()
            with self.assertRaises(InterruptedError):
                progress("矢量成像", 1, 2)
            interrupted.append(True)

        with patch("litholab.__main__.simulate", interrupt):
            exp.start(exp.initial)
        self.assertTrue(interrupted)
        self.assertEqual(exp.status["state"], "cancelled")
        self.assertIs(exp.result, previous)
        exp.start(exp.initial)
        self.assertEqual(exp.status["state"], "done")

    def test_three_spk_sp_transforms(self):
        for kind in ("isolatedHole", "denseLines", "denseHoles"):
            p = Settings(
                N=48,
                dz=350,
                mask_type=kind,
                full_development=False,
                films=((1, 0, 0), (1, 0, 700), (1, 0, 0)),
            )
            a = simulate(p)
            b = simulate(replace(p, ez_mode="B"), previous=(p, a))
            for name in ("jones_ill", "jones_obj", "jones_img"):
                assert_array_equal(a[name][:, :2], b[name][:, :2])
                assert_array_equal(b[name][:, 2], 0)
                assert_allclose(np.linalg.norm(a[name][:, 2], axis=0), 1)
            assert_array_equal(a["source_rays"], b["source_rays"])
            assert_array_equal(a["pupil"], b["pupil"])
            assert_array_equal(a["bulk"], b["bulk"])
            self.assertGreater(abs(a["air"] - b["air"]).max(), 1e-6)
            self.assertNotIn("z_edges", b)
            for result in (a, b):
                total = np.zeros_like(result["air"])
                longitudinal = 0
                for i in range(len(result["source_rays"])):
                    field = ray_fields(result, i + 1, 1)["air"]
                    total += np.sum(abs(field) ** 2, axis=2)
                    longitudinal += np.sum(abs(field[:, :, 2]) ** 2)
                self.assertGreater(longitudinal, 0)
                assert_allclose(total * result["air_scale"], result["air"], atol=1e-12)

    def test_scalar_single_source_probes(self):
        from tests.audit_scalar_air import ROOT, probe_cases

        cases = probe_cases()
        path = ROOT / "docs/scalar-probes-365nm.csv"
        saved = np.genfromtxt(path, delimiter=",", names=True, dtype=None, encoding="utf8")
        self.assertEqual(list(saved["case"]), list(cases))
        for row in saved:
            assert_allclose(tuple(row)[1:], cases[row["case"]], atol=1e-10, rtol=0)

    def test_scalar_dense_line_benchmark(self):
        from tests.audit_scalar_air import ROOT, Y, check, table

        curves, z, depths, peaks, intervals, _ = check()
        air, bulk, rate = intervals
        self.assertLess(air[2], bulk[0])
        self.assertTrue(bulk[0] < rate[0] < rate[2] < bulk[2])
        for name, axis, data in [("air", Y, curves), ("depth", z, depths)]:
            path = ROOT / f"docs/scalar-{name}-365nm.csv"
            saved = np.loadtxt(path, delimiter=",", skiprows=1)
            assert_allclose(saved, table(axis, data), atol=1e-11, rtol=0)
        assert_allclose(
            peaks["absolute_rc"],
            [1.185993404642575, 1.048301648593224, 77.67245309398456],
            atol=1e-10, rtol=0,
        )

    def test_scalar_abbe(self):
        for kind in ("isolatedHole", "denseLines", "denseHoles", "txt"):
            p = Settings(
                imaging="scalar",
                N=64,
                dz=140,
                mask_type=kind,
                mask_data=((1.0,),),
                full_development=False,
                defocus=90,
            )
            with patch("litholab.optics.Jones_Polar_ex", side_effect=AssertionError):
                r = simulate(p)
            vector = aerial_bulk(replace(p, imaging="vector"))
            assert_allclose(r["pupil"], vector["pupil"], atol=1e-12)
            self.assertGreater(abs(r["pupil"]).max(), 1)
            alt = aerial_bulk(replace(p, polarization="p", ez_mode="B"))
            assert_array_equal(alt["air3d"], r["air3d"])
            assert_array_equal(alt["bulk"], r["bulk"])
            bulk = np.zeros_like(r["air"])
            ref = np.zeros_like(bulk)
            x, y = np.meshgrid(r["mask_axis"], r["mask_axis"])
            for i, ray in enumerate(r["source_rays"]):
                f = ray_fields(r, i + 1, 2)
                bulk += abs(f["bulk"][:, :, 0]) ** 2
                if kind == "isolatedHole":
                    phase = np.exp(2j * np.pi * (x * ray[0] + y * ray[1]))
                    spectrum = np.fft.fft2(r["mask"] * phase)
                    ref += (
                        ray[2]
                        * abs(np.fft.ifft2(spectrum * np.fft.ifftshift(r["pupil"])))
                        ** 2
                    )
            assert_allclose(bulk * r["bulk_scale"], r["bulk"][1], atol=1e-12)
            if kind == "isolatedHole":
                ref *= r["air_scale"]
                assert_allclose(r["air"], ref, atol=1e-12)
                vector = simulate(replace(p, imaging="vector"), previous=(p, r))
                self.assertGreater(abs(vector["air"] - ref).max(), 1e-5)
            if kind == "txt":
                sx, sy, weights = r["source_rays"][:, :3].T
                rho = p.wavelength * np.hypot(sx, sy)
                gain = np.sqrt((1 - rho**2) / (1 - (rho / p.mag) ** 2))
                assert_allclose(r["air3d"], 1, atol=1e-12)
                assert_allclose(r["clear_intensity"], weights @ gain, atol=1e-12)

    def test_air_sweep(self):
        for kind in ("denseLines", "denseHoles", "isolatedHole"):
            p = Settings(N=33, Ns=5, dx=60, dz=300, defocus=-110, mask_type=kind)
            r = aerial_bulk(p)
            assert_allclose(r["z"], (np.arange(3) + 0.5) * 700 / 3)
            assert_allclose(r["source_axis"], [-1, -0.5, 0, 0.5, 1])
            assert_array_equal(r["air_defocus"], p.defocus + r["z"])
            for i in (0, 1, -1):
                ref = aerial_bulk(replace(p, defocus=float(p.defocus + r["z"][i])))
                assert_allclose(r["air3d"][i], ref["air"], atol=1e-12)
            self.assertGreater(np.ptp(r["air3d"], axis=0).max(), 1e-6)

    def test_large_settings_and_preview(self):
        p = Settings(
            N=9,
            Ns=1,
            sigma_i=0,
            dz=4,
            diffusion=405,
            full_development=False,
            seconds=0,
        )
        p = replace(p, films=p.films[:-1] + ((1.5, 0, 20),) * 30 + p.films[-1:])
        r = simulate(p)
        self.assertEqual(r["layer_theta"].shape[1], 34)
        self.assertTrue(np.isfinite(r["peb"]).all())
        self.assertEqual(len(r["z"]), 175)
        self.assertEqual(len(simulate(replace(p, dz=800))["z"]), 2)
        live = preview(replace(p, defocus=250))
        self.assertEqual(live["slices"], len(r["z"]))
        self.assertGreater(live["wave_range"][1], 0.3)
        self.assertAlmostEqual(
            live["volume_mib"], 9**2 * (175 * 49 + 8) / 1024**2
        )
        self.assertGreater(np.max(live["amplitude"]), 1)

    def test_bulk_target(self):
        p = Settings(N=24, Ns=5, dz=175, full_development=False)
        q = replace(p, bulk_target=1.0137)
        raw = simulate(p)
        aligned = simulate(q, previous=(p, raw))
        self.assertAlmostEqual(aligned["bulk"].max(), q.bulk_target)
        self.assertNotIn("bulk_edges", aligned)
        assert_array_equal(raw["air"], aligned["air"])
        assert_allclose(aligned["latent"], np.exp(-p.C * p.dose * aligned["bulk"]))
        assert_allclose(aligned["bulk"], simulate(q)["bulk"])
        assert_allclose(simulate(p, previous=(q, aligned))["bulk"], raw["bulk"])

    def test_open_frame(self):
        for imaging, mode in (("scalar", "A"), ("vector", "A"), ("vector", "B")):
            p = Settings(N=24, Ns=7, dz=175, imaging=imaging, ez_mode=mode,
                         polarization="unpolarized", defocus=47)
            q = replace(p, open_frame=False)
            clear = aerial_bulk(replace(q, mask_type="txt", mask_data=((1.,),)))
            raw = simulate(q)
            r = simulate(p, previous=(q, raw))
            assert_allclose(clear["air"], r["clear_intensity"], atol=1e-12, rtol=0)
            for key in ("air", "air3d", "bulk"):
                assert_allclose(r[key], raw[key] / clear["air"], atol=1e-12, rtol=0)
            assert_array_equal(raw["source_rays"], r["source_rays"])
            assert_allclose(r["latent"], np.exp(-p.C*p.dose*r["bulk"]))

    def test_relative_rc(self):
        for imaging in ("vector", "scalar"):
            p = Settings(N=24, Ns=5, dz=350, source_type="circular", imaging=imaging, open_frame=False,
                         polarization="unpolarized")
            raw = aerial_bulk(p)
            q = replace(p, relative_rc=True)
            r = aerial_bulk(q, previous=(p, raw))
            rays = raw["source_rays"]
            u = p.wavelength * np.hypot(*rays[:, :2].T)
            ratio = np.sqrt(1 - (u / (p.mag * p.films[0][0]))**2) / np.sqrt(1 - u**2)
            assert_allclose(r["source_rays"][:, 2], rays[:, 2] * ratio)
            assert_allclose(r["bulk"], aerial_bulk(q)["bulk"])
            assert r["bulk_factor"] == 1
            assert r["air"].max() < raw["air"].max()

    def test_center_grid(self):
        from scipy.ndimage import gaussian_filter
        p = Settings(N=16, dz=175, bulk_data=np.linspace(0, 1, 64).reshape(4, 16))
        r = simulate(p)
        for key in ("bulk", "latent", "peb", "rate", "arrival", "remaining"):
            self.assertEqual(r[key].shape, (4, 16, 1))
            self.assertNotIn(key + "_edges", r)
        sigma = p.diffusion / np.array([175, p.dx])
        ref = gaussian_filter(np.exp(-p.C * p.dose * np.asarray(p.bulk_data)),
                              sigma, radius=np.ceil(3 * sigma).astype(int))
        assert_allclose(r["peb"][:, :, 0], ref)
        assert_array_equal(r["arrival"][0], 0)
        assert_array_equal(r["remaining"], r["arrival"] > p.seconds)
        assert_array_equal(r["height"][:, 0], r["remaining"].sum(axis=0)[:, 0] * 175)

    def test_imported_section(self):
        a = np.linspace(0, 1.2, 64).reshape(4, 16)
        p = Settings(N=16, dz=175, bulk_data=a)
        with patch("litholab.process.aerial_bulk", side_effect=AssertionError):
            r = simulate(p)
            self.assertNotIn("air", r)
            assert_array_equal(r["bulk"][:, :, 0], a)
            assert_allclose(r["latent"][:, :, 0], np.exp(-p.C * p.dose * a))
            self.assertNotIn("bulk_edges", r)
            self.assertFalse(any(update_plan(p, replace(p, NA=0.55)).values()))
            q = replace(p, bulk_xz=True)
            s = simulate(q, previous=(p, r))
            assert_allclose(s["height"], r["height"].T)
            out = BytesIO()
            export_text(out, q, s, "bulk", 0, 0, 0, "all")
            with zipfile.ZipFile(out) as z:
                assert_array_equal(np.loadtxt(z.open("bulk_XZ.txt")), a)
                self.assertNotIn("fields.mat", z.namelist())
        self.assertIn("air", simulate(replace(p, bulk_data=()), previous=(p, r)))
        for invalid in (replace(p, N=15), replace(p, bulk_data=-a), replace(p, dz=2)):
            with self.assertRaises(ValueError):
                simulate(invalid)

    def test_stage_restart(self):
        p = Settings(N=16, dz=175, bulk_data=np.linspace(0, 1, 64).reshape(4, 16))
        ref = simulate(p)
        for stage in ("latent", "peb", "rate"):
            a = ref[stage][:, :, 0]
            q = replace(p, import_stage=stage, bulk_data=a)
            run = simulate(q, previous=(p, ref))
            assert_array_equal(run["arrival"], ref["arrival"])
            assert_array_equal(run["height"], ref["height"])
            self.assertNotIn("bulk", run)
            self.assertFalse(any(update_plan(q, replace(q, dose=q.dose+1)).values()))
            out = BytesIO()
            export_text(out, q, run, stage, 0, 0, 0, "all")
            with zipfile.ZipFile(out) as z:
                self.assertIn("data.mat", z.namelist())
                self.assertEqual("rate_curve.csv" in z.namelist(), stage != "rate")
        for stage, value in (("rate", 0), ("peb", 1.1), ("latent", -1)):
            with self.assertRaises(ValueError):
                simulate(replace(p, import_stage=stage, bulk_data=np.full((4,16), value)))

    def test_sigma_grid(self):
        grid = Settings(source_type="circular", sigma_grid=True, sigma_o=0.6, Ns=41)
        self.assertEqual(np.count_nonzero(source_fields(grid)[0]["source"]), 1257)
        p = Settings(N=24, Ns=8, dz=350, sigma_i=0.4, sigma_o=0.6, sigma_grid=True)
        for kind in ("circular", "annular"):
            q = replace(p, source_type=kind)
            r = aerial_bulk(q)
            assert_allclose(r["source_axis"], np.linspace(-0.6, 0.6, 8))
            self.assertAlmostEqual(r["source"].sum(), 1)
            old = replace(q, sigma_grid=False)
            replay = aerial_bulk(q, previous=(old, aerial_bulk(old)))
            assert_allclose(replay["bulk"], r["bulk"])
        txt = replace(p, source_type="txt", source_data=np.ones((3, 3)))
        assert_allclose(aerial_bulk(txt)["source_axis"], [-2 / 3, 0, 2 / 3])
        point = replace(p, source_type="circular", sigma_o=0)
        assert_array_equal(aerial_bulk(point)["source_axis"], [0])

    def test_source_grid_parity_and_size(self):
        for ns in (8, 513, 514):
            p = Settings(N=17, Ns=ns, dz=700)
            p.validate()
            data, *_ = source_fields(p)
            weights = data["source"]
            self.assertEqual(weights.shape, (ns, ns))
            assert_array_equal(weights, weights[::-1, ::-1])
            self.assertAlmostEqual(weights.sum(), 1)
        r = aerial_bulk(replace(p, source_type="circular", sigma_o=0.004))
        self.assertEqual(len(r["source_rays"]), 4)
        self.assertTrue(np.isfinite(r["air"]).all())
        for ns in (0, -1, 1.5):
            with self.assertRaises(ValueError):
                source_fields(replace(p, Ns=ns))

    def test_wave_map(self):
        p = parse_settings({"wave_data": (EXAMPLES / "wave.txt").read_text()})
        r = aerial_bulk(replace(p, zernike=[0.1] + [0] * 36))
        x, y = np.meshgrid(*([r["frequency"] * p.wavelength / p.NA] * 2))
        inside = abs(r["pupil"]) > 0
        expected = 0.1 + 0.02 * np.clip(1.5 * x, -1, 1) + 0.04 * np.clip(1.5 * y, -1, 1)
        assert_allclose(r["wavefront"][inside], expected[inside], atol=1e-14)
        assert_array_equal(r["wavefront"][~inside], 0)
        for bad in ("1 2", "NaN", "1 2\n3"):
            with self.assertRaises(ValueError):
                parse_settings({"wave_data": bad})

    def test_matrix_validation(self):
        self.assertEqual(read_matrix("\ufeff1, 0\n 0\t1 # example"), ((1, 0), (0, 1)))
        for text in ("# empty", "1 2\n1 2 3", "nan", "inf"):
            with self.assertRaises(ValueError):
                read_matrix(text)
        p = example()
        for bad in (
            replace(p, source_data=[[0]]),
            replace(p, source_data=[[1, -1]]),
            replace(p, mask_data=[[2]]),
        ):
            with self.assertRaises(ValueError):
                preview(bad)

    def test_jones_and_source_types(self):
        for mode in ("x", "y", "s", "p", "linear"):
            p = Settings(polarization=mode, pol_deg=42)
            data, x, y, E = source_fields(p)
            u, v = x * p.wavelength, y * p.wavelength
            assert_allclose(
                (E * np.column_stack([u, v, np.sqrt(1 - u * u - v * v)])).sum(1),
                0,
                atol=1e-14,
            )
            assert_allclose(np.linalg.norm(E, axis=1), 1)
            if mode == "s":
                assert_allclose(E[:, 2], 0, atol=1e-14)
            if mode == "p":
                assert_allclose(E[:, 2], -np.hypot(u, v))
        self.assertEqual(data["source"][4, 4], 0.0)
        circ, *_ = source_fields(Settings(source_type="circular"))
        self.assertGreater(circ["source"][4, 4], 0)
        self.assertAlmostEqual(circ["source"].sum(), 1)

    def test_infinite_lines(self):
        # Integer number of periods, on-axis illumination: independent 2D reference.
        base = Settings(N=64, Ns=1, sigma_i=0, pitch=2560, cd=960, dz=140)
        for kind, angle in (("denseLines", 0), ("isolatedLine", 90)):
            p = replace(base, mask_type=kind, rotation=angle)
            r = aerial_bulk(p)
            ref = aerial_bulk(
                replace(p, mask_type="txt", mask_data=r["mask"]), dense=True
            )
            for key in ("air", "bulk", "mask_spectrum"):
                assert_allclose(r[key], ref[key], atol=1e-11)
            self.assertTrue(
                np.all(np.diff(r["bulk"], axis=2 if angle == 0 else 1) == 0)
            )
        p = replace(base, rotation=31, Ns=5, polarization="p", offset_x=70, defocus=50)
        r = aerial_bulk(p)
        fields = [ray_fields(r, j + 1, 2) for j in range(len(r["source_rays"]))]
        for key, expected in (("air", r["air"]), ("bulk", r["bulk"][1])):
            total = sum(np.sum(abs(f[key]) ** 2, axis=-1) for f in fields)
            assert_allclose(total * r[key + "_scale"], expected, atol=1e-12)
        self.assertNotIn(
            "line_orders", aerial_bulk(replace(base, mask_type="isolatedHole"))
        )

    def test_periodic_holes_and_rotation(self):
        p = Settings(
            N=64,
            dx=40,
            dz=140,
            Ns=1,
            sigma_i=0,
            mask_type="denseHoles",
            pitch=2560,
            pitch_x=1280,
            wave_data=[[-0.03, 0.03], [-0.03, 0.03]],
            zernike=np.eye(37)[1] * 0.04,
            wave_rotation=90,
        )
        r = aerial_bulk(p)
        y = r["frequency"][:, None] * p.wavelength / p.NA
        assert_allclose(
            r["wavefront"],
            (0.04 * y + 0.03 * np.clip(2 * y, -1, 1)) * r["aperture"],
            atol=1e-14,
        )
        ref = aerial_bulk(replace(p, mask_type="txt", mask_data=r["mask"]), dense=True)
        for key in ["air", "bulk"]:
            assert_allclose(r[key], ref[key], atol=1e-12)
        q = replace(p, rotation=31, wave_rotation=37, Ns=5, pitch=2048)
        r = aerial_bulk(q)
        self.assertIn("hole_orders", r)
        fields = [ray_fields(r, j + 1, 2) for j in range(len(r["source_rays"]))]
        for key, expected in (("air", r["air"]), ("bulk", r["bulk"][1])):
            total = sum(np.sum(abs(f[key]) ** 2, axis=-1) for f in fields)
            assert_allclose(total * r[key + "_scale"], expected, atol=1e-12)

    def test_mask_geometry(self):
        x, m = make_mask(replace(FULL, length=8000, periods=3))
        self.assertEqual(m.sum(), 30 * 100)
        self.assertEqual((x[0], x[256], x[-1]), (-20440, 40, 20440))
        assert_array_equal(m, m[::-1, ::-1])
        p = Settings(periods=3, count_x=3, cd=960)

        def count(kind):
            return make_mask(replace(p, mask_type=kind))[1].sum()

        self.assertEqual(count("denseLines"), 3 * count("isolatedLine"))
        self.assertEqual(count("denseHoles"), 9 * count("isolatedHole"))
        p = replace(p, mask_type="custom", rotation=23)
        assert_allclose(make_mask(p)[1] + make_mask(replace(p, invert=True))[1], 1)
        self.assertEqual(make_mask(example())[1][48, 48], 0.6)

    def test_weighted_sum_arbitrary_mask(self):
        p = replace(example(), N=48, dz=100)
        r = aerial_bulk(p)
        mixture = np.zeros_like(r["bulk"])
        for y, x in np.argwhere(r["source"] > 0):
            single = np.zeros_like(r["source"])
            single[y, x] = 1
            mixture += (
                r["source"][y, x] * aerial_bulk(replace(p, source_data=single))["bulk"]
            )
        assert_allclose(r["bulk"], mixture, atol=1e-13)

    def test_fringe(self):
        self.assertEqual(fringe_modes()[36], (12, 0))
        x, y = np.meshgrid(np.linspace(-1, 1, 25), np.linspace(-1, 1, 25))
        basis = np.array([Zernike37(x, y, c) for c in np.eye(37)])
        self.assertEqual(np.linalg.matrix_rank(basis.reshape(37, -1)), 37)
        inside = np.hypot(x, y) <= 1
        for k, w in enumerate(
            (np.ones_like(x), x, y, 2 * (x * x + y * y) - 1, x * x - y * y, 2 * x * y)
        ):
            assert_allclose(basis[k], np.where(inside, w, 0), atol=1e-13)
        p = replace(example(), N=48, dz=100)
        a = simulate(p)
        b = simulate(replace(p, zernike=0.15 * np.eye(37)[0]), previous=(p, a))
        assert_allclose(a["bulk"], b["bulk"], atol=1e-13)
        c = simulate(replace(p, zernike=0.15 * np.eye(37)[3]), previous=(p, a))
        self.assertGreater(np.max(abs(a["air"] - c["air"])), 1e-5)


class Development(unittest.TestCase):
    def test_profile_cd_and_angles(self):
        x = np.arange(-5.0, 6.0)
        h = np.clip(5 - abs(x), 0, 4)
        for ridge in (True, False):
            fit = fit_profile(x, h if ridge else 4 - h, 5, 4)
            self.assertEqual(fit["ridge"], ridge)
            assert_allclose(fit["angles"], [45, 45])
            assert_allclose(fit["walls"], fit["tangent"], atol=1e-12)
            self.assertAlmostEqual(fit["mean_cd"], 9.2 if ridge else 2.8)
            self.assertAlmostEqual(fit["angle_height"], 0.4)
        self.assertIsNone(fit_profile(x, h, 0, 4))
        self.assertIsNone(fit_profile(x, h * 0, 5, 4))
        self.assertIsNone(fit_profile(x, h * 0.75, 5, 4, 5, 15, 85))

    def test_identical_sections_match_full_grid(self):
        rng = np.random.default_rng(42)
        spacing = (10, 20, 20)
        for shape in [(9, 1, 15), (9, 13, 1), (9, 1, 1), (9, 13, 15)]:
            rate = np.broadcast_to(rng.uniform(0.1, 5, shape), (9, 13, 15)).copy()
            if shape == rate.shape:
                rate[1] = 1  # Equal first layer alone cannot justify reuse.
            seed = np.ones_like(rate)
            seed[0] = 0
            for limit in (None, 25):
                ref = skfmm.travel_time(
                    seed, rate, dx=list(spacing), order=1, narrow=limit or 0
                )
                assert_array_equal(
                    fmm3d_develop(rate, spacing, limit), np.ma.filled(ref, np.inf)
                )

    def test_txt_views(self):
        p = example()
        data = simulate(p)
        buf = BytesIO()
        export_text(buf, p, data, "bulk", 4, 2, 3, "all")
        with zipfile.ZipFile(buf) as files:
            self.assertEqual(len(files.namelist()), 83)
            self.assertIsNone(files.testzip())
            info = json.loads(files.read("manifest.json"))
            self.assertEqual(info["cursor_xyz"], [3, 4, 5])
            self.assertEqual(info["schema"], "LithoLab/2")
            self.assertFalse(info["full_development"])
            self.assertEqual(info["source_points"], 4)
            self.assertEqual(info["parameters"]["polarization"], "s")
            self.assertEqual(info["units"]["theta"], "rad")
            summary = np.loadtxt(files.open("depth.csv"), delimiter=",", skiprows=1)
            assert_allclose(summary[:, 0], data["z"])
            assert_allclose(summary[:, 2], data["bulk"].mean(axis=(1, 2)))
            assert_allclose(summary[:, -1], data["remaining"].mean(axis=(1, 2)))
            assert_allclose(
                summary[:, 7], np.isfinite(data["arrival"]).mean(axis=(1, 2))
            )
            sources = np.loadtxt(files.open("sources.csv"), delimiter=",", skiprows=1)
            assert_allclose(sources[:, 1:], data["source_rays"])
            f = loadmat(files.open("fields.mat"), simplify_cells=True)["fields"]
            self.assertEqual(f["z_index"], 5)
            self.assertEqual(f["weight"], data["source"].max())
            self.assertEqual(sum(k.endswith(".txt") for k in files.namelist()), 75)
            mat = loadmat(BytesIO(files.read("data.mat")), simplify_cells=True)["data"]
            assert_array_equal(mat["bulk"], data["bulk"].transpose(1, 2, 0))
            assert_array_equal(mat["arrival"], data["arrival"].transpose(1, 2, 0))
            assert_array_equal(mat["jones_img"], data["jones_img"])
            assert_allclose(ray_fields(mat, z_index=5)["bulk"], f["bulk"])
            assert_array_equal(
                mat["layer_tp"][:, p.m - 1], mat["tp"].T[mat["aperture"].T.astype(bool)]
            )
            assert_array_equal(mat["pupil"], data["pupil"])
            self.assertEqual(mat["params"]["model"], p.model)
            for name, plane in (
                ("XY", data["bulk"][4]),
                ("XZ", data["bulk"][:, 3]),
                ("YZ", data["bulk"][:, :, 2]),
            ):
                single = BytesIO()
                filename = export_text(single, p, data, "bulk", 4, 2, 3, name)
                self.assertEqual(files.read(filename), single.getvalue())
                assert_array_equal(np.loadtxt(files.open(filename)), plane)
            assert_array_equal(np.loadtxt(files.open("mask_X.txt")), data["mask"][3])

    def test_replay_fields(self):
        p = replace(
            example(),
            wave_data=[[0.12, -0.02], [0.09, 0.2]],
            defocus=-105,
            zernike=np.eye(37)[6] * 0.034,
            m=3,
            dz=60,
        )
        r = simulate(p)
        assert_allclose(r["wave_import"] + r["wave_zernike"], r["wavefront"])
        assert_allclose(
            r["apodization"]
            * np.exp(2j * np.pi * (r["wavefront"] + r["wave_defocus"])),
            r["pupil"],
        )
        assert_allclose(
            r["mask_spectrum"], np.fft.fftshift(np.fft.fft2(r["mask"])), atol=1e-10
        )
        self.assertEqual(
            r["layer_rs"].shape, (np.count_nonzero(r["aperture"]), len(p.films))
        )
        for pol in ("s", "p"):
            # With a semi-infinite substrate the last interface is the load.
            assert_array_equal(r["interface_r" + pol][:, -1], r["layer_r" + pol][:, -2])
            self.assertEqual(r["interface_t" + pol].shape[1], len(p.films) - 1)
        for i in (1, 3, len(r["z"])):
            air, bulk = 0, 0
            for j in range(1, len(r["source_rays"]) + 1):
                f = ray_fields(r, j, i)
                air += r["air_scale"] * np.sum(abs(f["air"]) ** 2, axis=-1)
                bulk += r["bulk_scale"] * np.sum(abs(f["bulk"]) ** 2, axis=-1)
            assert_allclose(air, r["air"], atol=1e-12)
            assert_allclose(bulk, r["bulk"][i - 1], atol=1e-12)
        with self.assertRaises(ValueError):
            ray_fields(r, 0, 1)

    def test_single_ray_zip_and_cutoff(self):
        p = Settings(N=16, Ns=1, NA=0.1, sigma_i=0, seconds=0, full_development=False)
        r = simulate(p)
        with tempfile.TemporaryDirectory() as folder:
            path = export_zip(Path(folder) / "归档" / "run", p, r)
            self.assertEqual(path.name, "run.zip")
            with zipfile.ZipFile(path) as files:
                data = loadmat(files.open("data.mat"), simplify_cells=True)["data"]
                info = json.loads(files.read("manifest.json"))
                self.assertEqual(info["cursor_xyz"][:2], [9, 9])
                f = ray_fields(data, 1, 1)
                assert_allclose(abs(f["air"])[:, :, 0] ** 2, r["air"], atol=1e-12)
                s = np.loadtxt(files.open("depth.csv"), delimiter=",", skiprows=1)
                self.assertTrue(np.isnan(s[1:, 8]).all())
                self.assertTrue(
                    np.isinf(np.loadtxt(files.open("arrival_XY.txt"))).all()
                )
            prev = path.read_bytes()
            with self.assertRaises(ValueError):
                export_zip(path, p, r, "air", (0, 2, 2))
            self.assertEqual(prev, path.read_bytes())

    def test_models(self):
        assert_allclose(development_rate(np.array([0, .65, 1]), Settings()),
                        [115.6, 7.01690223, .036], atol=1e-8, rtol=0)
        p = example()
        baseline = simulate(p)
        for model, top in (
            ("MACK", p.r_max + p.r_min),
            ("NORCH", p.r_max + p.r_min),
            ("ENHANCED MACK", p.r_base * (1 + p.k_enh)),
            ("ENHANCED NORCH", p.r_max),
        ):
            q = replace(p, model=model)
            curve = development_rate(np.linspace(1, 0, 101), q)
            assert_allclose(curve[[0, -1]], [p.r_min, top])
            self.assertTrue(np.all(np.diff(curve) >= 0))
            r = simulate(q, previous=(p, baseline))
            self.assertIs(r["peb"], baseline["peb"])
            assert_allclose(r["rate"], development_rate(r["peb"], q))
            if model != p.model:
                self.assertIsNot(r["arrival"], baseline["arrival"])

    def test_curved_profile(self):
        t = np.arange(-4.0, 5.0)
        x, h = t * abs(t), 4 - abs(t)
        fit = fit_profile(x, h, 4, 4)
        self.assertAlmostEqual(fit["mean_cd"], 25.91555555555556)
        self.assertNotAlmostEqual(fit["mean_cd"], fit["cd"][25])
        assert_allclose(fit["angles"], 7.849749245)
        alt = fit_profile(x, h, 4, 4, 5, 30, 25)
        self.assertAlmostEqual(alt["mean_cd"], 21.92353333333333)
        assert_allclose(alt["angles"], 9.7275785514)
        with self.assertRaises(ValueError):
            Settings(cd_low_pct=16).validate()

    def test_update_plan_and_reuse(self):
        p = Settings(N=24, Ns=5, dz=175, full_development=True)
        r = simulate(p)
        for changes, first in [
            ({}, None),
            ({"cd_low_pct": 7}, "profile"),
            ({"seconds": 20}, "height"),
            ({"full_development": False}, "arrival"),
            ({"r_base": 3}, None),
            ({"notch": 21}, "rate"),
            ({"diffusion": 20}, "peb"),
            ({"dose": 180}, "latent"),
            ({"defocus": 150}, "objective"),
            ({"cd": 500}, "mask"),
            ({"polarization": "s"}, "source"),
        ]:
            q = replace(p, **changes)
            plan = update_plan(p, q)
            self.assertEqual(next((k for k in plan if plan[k]), None), first)
            updated = simulate(q, previous=(p, r))
            ref = simulate(q)
            for k in (
                "source",
                "mask",
                "bulk",
                "air",
                "latent",
                "peb",
                "rate",
                "arrival",
                "height",
            ):
                assert_allclose(updated[k], ref[k], atol=1e-10)
                if not plan[k]:
                    self.assertIs(updated[k], r[k])
        limited = replace(p, full_development=False)
        self.assertTrue(update_plan(limited, replace(limited, seconds=40))["arrival"])
        base = preview(p)
        other = preview(replace(p, dose=123), (p, base))
        for k in ("mask", "source", "wave", "amplitude"):
            self.assertIs(other[k], base[k])

    def test_buried_film_reuses_air(self):
        for kind in ("denseLines", "denseHoles", "isolatedHole"):
            for imaging in ("vector", "scalar"):
                p = Settings(
                    N=33,
                    Ns=5,
                    dz=200,
                    imaging=imaging,
                    mask_type=kind,
                    polarization="unpolarized",
                    full_development=False,
                )
                r = simulate(p)
                q = replace(p, films=(*p.films[:-1], (1.6, 0, 0)))
                updated = simulate(q, previous=(p, r))
                self.assertIs(updated["air3d"], r["air3d"])
                ref = simulate(q)
                for k in ("air", "bulk", "height"):
                    assert_allclose(updated[k], ref[k], atol=1e-10)
                self.assertGreater(np.max(abs(updated["bulk"] - r["bulk"])), 1e-8)

    def test_cutoff_and_cache(self):
        p = Settings(length=8000, periods=3)
        full = simulate(p)
        old = p, full
        for seconds in (0.0, 60.0, 120.0, 5.0, 50000.0):
            q = replace(p, seconds=seconds, full_development=False)
            cut = simulate(q, previous=old)
            self.assertIs(cut["rate"], full["rate"])
            reached = full["arrival"] <= seconds
            assert_array_equal(np.isfinite(cut["arrival"]), reached)
            assert_array_equal(cut["remaining"], ~reached)
            assert_allclose(cut["arrival"][reached], full["arrival"][reached])
            if seconds == 60:
                self.assertEqual(reached.sum(), 19980)
                assert_array_equal(cut["height"], full["height"])
            if not seconds:
                assert_allclose(cut["height"], 680)
            old = q, cut
        assert_allclose(simulate(p, previous=old)["arrival"], full["arrival"])

    def test_interchange_and_views(self):
        p = example()
        data = simulate(p)
        self.assertEqual(json.loads(json.dumps(preview(p)))["count"], 4)
        buf = BytesIO()
        matlab_archive(buf, p, data)
        buf.seek(0)
        mat = loadmat(buf, simplify_cells=True)["data"]
        assert_allclose(mat["bulk"], data["bulk"].transpose(1, 2, 0))
        assert_allclose(mat["jones"][:, :, 0], data["jones"][1])
        self.assertEqual(json.loads(mat["settings_json"])["mask_type"], "txt")
        with tempfile.TemporaryDirectory() as folder:
            path = export_mat(Path(folder) / "结果" / "run", p, data)
            self.assertEqual(path.name, "run.mat")
            saved = loadmat(path, simplify_cells=True)["data"]
            self.assertEqual(saved["params"]["model"], p.model)
            assert_array_equal(saved["bulk"], mat["bulk"])
            assert_array_equal(saved["pupil"], data["pupil"])
            with self.assertRaises(ValueError):
                export_mat(path.with_suffix(".txt"), p, data)
        packed = view(p, data, "bulk", 4, 12, 21)
        base = data["bulk"]
        assert_allclose(
            packed,
            np.concatenate(
                [base[4].ravel(), base[:, 21, :].ravel(), base[:, :, 12].ravel()]
            ),
            rtol=1e-6,
        )
        packed = view(p, data, "mask", 4, 12, 21)
        assert_allclose(packed[-p.N :], data["mask"][:, 12])
