"""365.3 nm dense-line benchmark. Run from repo root with python -m tests.audit_rc."""

import json
from dataclasses import replace
from pathlib import Path

import numpy as np

from litholab.optics import Settings, _basis, source_fields


def boundary(q, p, tm):
    # Simultaneous tangential E and H continuity, unit incident tangential E.
    n, k, d = np.array(p.films).T
    n = n + 1j * k
    g = np.sqrt(n**2 - q[:, None] ** 2)
    y = n**2 / g if tm else g
    a = np.exp(2j * np.pi * g * d / p.wavelength)
    # Unknowns: B0, F1,B1, F2,B2, F3 at each layer's upper interface.
    mat = np.zeros((len(q), 6, 8), complex)
    for j in range(3):
        for h in (0, 1):
            mat[:, 2 * j + h, 2 * j : 2 * j + 4] = np.stack(
                [
                    a[:, j] * y[:, j] ** h,
                    (-y[:, j]) ** h / a[:, j],
                    -(y[:, j + 1] ** h),
                    -((-y[:, j + 1]) ** h),
                ],
                axis=1,
            )
    sol = np.linalg.solve(mat[:, :, 1:7], -mat[:, :, :1])[:, :, 0]
    return sol[:, 1], sol[:, 2], g[:, 1], y[:, 1]


def audit(p, variants=False):
    src, sx, sy, j = source_fields(p)
    orders = np.array([-3, -1, 0, 1, 3])  # even nonzero orders vanish at 50% duty
    assert (1 + p.sigma_o) * p.NA * p.pitch * p.mag / p.wavelength < 5
    a, b = np.where(
        np.hypot(sx[:, None], sy[:, None] + orders / p.pitch)
        <= p.mag * p.NA / p.wavelength
    )
    fx = sx[a] / p.mag
    fy = (sy[a] + orders[b] / p.pitch) / p.mag
    obj, _, pupil, phi, s, t, *_ = _basis(p, fx, fy)
    q = p.wavelength * np.hypot(fx, fy)
    ci = np.sqrt(1 - q * q)
    co = np.sqrt(1 - (q * p.mag) ** 2)
    np.testing.assert_allclose(abs(pupil) ** 2 * ci, co, atol=1e-13)
    fs, bs, g, ys = boundary(q, p, False)
    fp, bp, _, yp = boundary(q, p, True)
    n = 1.72 + 0.024j
    for f, r, m in [(fs, bs, s), (fp, bp, t)]:
        factor = 1 if m is s else g / n / ci
        np.testing.assert_allclose(f, m.t[1] * factor, atol=1e-12)
        np.testing.assert_allclose(
            r, f * m.r[1] * np.exp(4j * np.pi * g * 700 / p.wavelength), atol=1e-12
        )
    coeff = -0.5 * np.sinc(orders / 2) / np.sinc(orders / p.N)
    coeff[2] = 0.5
    x, y = np.einsum("fji,fj->fi", obj, j[a])[:, :2].T * coeff[b] * pupil
    sn, c = np.sin(phi), np.cos(phi)
    es = -sn * x + c * y
    er = (c * x + sn * y) * ci
    cs = np.sqrt(1 - p.wavelength**2 * (sx**2 + sy**2))
    if variants:
        # Period averaging cancels all unequal diffraction orders.
        nodes, quadrature = np.polynomial.legendre.leggauss(48)
        depths = np.r_[0, 700, 350 * (1 + nodes)]
        ph = np.exp(2j * np.pi * depths[:, None] * g / p.wavelength)
        sp = es * (fs * ph + bs / ph)
        sm = es * (fs * ph - bs / ph)
        rp = er * (fp * ph + bp / ph)
        rm = er * (fp * ph - bp / ph)
        flux = (sp.conj() * ys * sm + rp.conj() * yp * rm).real.sum(axis=1) / len(j)
        norm = (abs(sp) ** 2 + abs(rp) ** 2 + abs(q / g * rm) ** 2).sum(axis=1) / len(j)
        absorbed = (
            350 * (quadrature @ norm[2:]) * (2 * np.pi / p.wavelength) * (n**2).imag
        )
        np.testing.assert_allclose(flux[0] - flux[1], absorbed, rtol=1e-11)
        print("incident net, exit net, absorption", flux[0], flux[1], absorbed)
    active = src["source"][src["source"] > 0]
    weights = {"model": np.repeat(active / active.mean(), 2)}
    if p.relative_rc:
        # Independent reference: cancel the zero-order pupil intensity.
        zero = _basis(p, sx / p.mag, sy / p.mag)[2]
        weights["model"] /= abs(zero)**2
    if variants:
        weights.update(
            illum=cs, inv_illum=1 / cs, solid_angle=(1 / cs) / np.mean(1 / cs)
        )
    Y = (np.arange(p.N) - (p.N - 1) / 2) * p.dx
    e = np.exp(2j * np.pi * orders[:, None] * Y / (p.pitch * p.mag))
    results = {}

    def add(key, E, H=None, w=None):
        # Sum coherency over sources before Fourier synthesis of intensity.
        def pack(u):
            v = np.zeros((len(z), len(j), len(u), 5), complex)
            v[:, a, :, b] = np.stack(u, axis=-1).transpose(1, 0, 2)
            return v

        v = pack(E)
        u = v if H is None else pack(H)
        if w is not None:
            v = v * np.sqrt(w)
            u = v
        v = v.reshape(len(z), -1, 5)
        mat = v.conj().transpose(0, 2, 1) @ u.reshape(v.shape)
        I = np.einsum("ik,zij,jk->zk", e.conj(), mat, e).real / len(j)
        results.setdefault(key, []).append(I * (abs(n) if H is None else 1))

    for z in np.array_split(np.arange(1.25, 700, 2.5), 28):
        phase = np.exp(2j * np.pi * z[:, None] * g / p.wavelength)
        S = es * (fs * phase + bs / phase)
        R = er * (fp * phase + bp / phase)
        Z = -q / g * er * (fp * phase - bp / phase)
        E = [c * R - sn * S, sn * R + c * S, Z]
        for key, w in weights.items():
            add(key, E, w=w[None, :, None, None])
        if variants:
            for key, w in [("no_RC", 1 / pupil), ("double_RC", pupil)]:
                ratio = np.ones((len(j), 5), complex)
                ratio[a, b] = w
                add(key, E, w=abs(ratio)[None, :, None, :] ** 2)
            hr = -ys * es * (fs * phase - bs / phase)
            hs = yp * er * (fp * phase - bp / phase)
            add("flux_z", E[:2], [sn * hr + c * hs, -c * hr + sn * hs])
    out = {k: np.vstack(v) for k, v in results.items()}
    if variants:
        out["real_n"] = out["model"] * n.real / abs(n)
    for k, v in out.items():
        i, l = np.unravel_index(v.argmax(), v.shape)
        print(p.Ns, len(j) // 2, k, v.max(), i * 2.5 + 1.25, Y[l], flush=True)
    return out["model"]


if __name__ == "__main__":
    p = Settings(
        **json.loads(
            (
                Path(__file__).resolve().parents[1] / "examples/slitho-365nm.json"
            ).read_text()
        )["parameters"]
    )
    for ns in [41, 40, 61, 81]:
        result = audit(replace(p, Ns=ns), ns == 41)
        if ns == 41:
            np.testing.assert_allclose(result.max(), 1.052940644498248, rtol=1e-11)

    audit(replace(p, sigma_grid=True))
    relative = audit(replace(p, sigma_grid=True, relative_rc=True))
    np.testing.assert_allclose(relative.max(), 1.0137125720232358, rtol=1e-11)
    np.testing.assert_array_equal(
        np.argwhere(abs(relative - relative.max()) < 1e-12) + 1, [[5, 35], [5, 606]]
    )

    # Estimate circular source edge coverage using 32x32 subcells.
    x, y = np.meshgrid(np.arange(41) - 20, np.arange(41) - 20)
    offsets = (np.arange(32) + 0.5) / 32 - 0.5
    coverage = sum(
        np.hypot(x + dx, y + dy) <= p.sigma_o * 41 / 2
        for dx in offsets
        for dy in offsets
    )
    print("edge coverage")
    audit(replace(p, source_type="txt", source_data=coverage))
