"""Numerical and interchange checks for the Python and MATLAB workbenches."""

import json
import tempfile
import unittest
import zipfile
from dataclasses import replace
from io import BytesIO
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.io import loadmat

from litholab.__main__ import (
    export_mat,
    export_text,
    matlab_archive,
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
    read_matrix,
    source_fields,
)
from litholab.process import development_rate, simulate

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
    def test_wave_map(self):
        p = parse_settings({"wave_data": (EXAMPLES / "wave.txt").read_text()})
        r = aerial_bulk(replace(p, zernike=[0.1] + [0] * 36))
        x, y = np.meshgrid(*([r["frequency"] * p.wavelength / p.NA] * 2))
        inside = abs(r["pupil"]) > 0
        expected = 0.1 + 0.02 * x + 0.04 * y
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

    def test_mask_geometry(self):
        x, m = make_mask(FULL)
        self.assertEqual(m.sum(), 29 * 101)
        self.assertTrue(m[abs(x) == 1200, 255].all())
        p = Settings()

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
    def test_txt_views(self):
        p = example()
        data = simulate(p)
        buf = BytesIO()
        export_text(buf, p, data, "bulk", 4, 2, 3, "all")
        with zipfile.ZipFile(buf) as files:
            self.assertEqual(len(files.namelist()), 73)
            self.assertEqual(sum(k.endswith(".txt") for k in files.namelist()), 72)
            mat = loadmat(BytesIO(files.read("data.mat")), simplify_cells=True)["data"]
            assert_array_equal(mat["bulk"], data["bulk"].transpose(1, 2, 0))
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

    def test_models(self):
        p = example()
        baseline = simulate(p)
        for model, top in (
            ("MACK", p.r_max + p.r_min),
            ("NORCH", p.r_max + p.r_min),
            ("ENHANCED MACK", p.r_base * (1 + p.k_enh)),
            ("ENHANCED NORCH", p.r_max + p.r_min * p.S),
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

    def test_cutoff_and_cache(self):
        p = Settings()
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
                self.assertEqual(reached.sum(), 31317)
                assert_allclose(cut["height"], full["height"], atol=0.414)
            if not seconds:
                assert_allclose(cut["height"], 700)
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
