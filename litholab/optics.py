"""Vector imaging with exp(+i k z), n + i*kappa. Lengths in nm."""

from dataclasses import dataclass

import numpy as np
from scipy.fft import fft, ifft2, next_fast_len
from scipy.signal import resample


@dataclass(frozen=True)
class Settings:
    # Preview doubles the lateral and axial step while retaining a finite mask.
    N: int = 96
    Ns: int = 9
    dx: float = 40
    dz: float = 20
    wavelength: float = 365
    NA: float = 0.9
    mag: float = 0.25
    sigma_i: float = 0.5
    sigma_o: float = 0.8
    defocus: float = 0
    pol_deg: float = 0
    pitch: float = 1600
    length: float = 8000
    periods: int = 3
    # Each row is (n, kappa, d_nm). Outer half-spaces have unused d=0.
    films: tuple = ((1, 0, 0), (1.72, 0.024, 700), (1.63, 0.31, 200), (6.522, 2.705, 0))
    m: int = 2  # one-based, as in All.m
    C: float = 0.008
    dose: float = 220
    diffusion: float = 36.2
    r_max: float = 115.6
    r_min: float = 0.036
    threshold: float = 0.65
    exponent: float = 1.97
    notch: float = 20.67
    S: float = 201.6
    seconds: float = 60

    def validate(self):
        for name, value in vars(self).items():
            if name == "films":
                continue
            if type(value) not in (int, float) or not np.isfinite(value):
                raise ValueError(f"{name} 必须是有限数值")
        if any(type(v) is not int for v in (self.N, self.Ns, self.m, self.periods)):
            raise ValueError("N、Ns、m、periods 必须为整数")
        if not (
            16 <= self.N <= 512
            and self.N % 2 == 0
            and 1 <= self.Ns <= 61
            and self.Ns % 2
        ):
            raise ValueError("N 需为 16–512 的偶数，Ns 需为 1–61 的奇数")
        if (
            min(
                self.dx,
                self.dz,
                self.wavelength,
                self.mag,
                self.pitch,
                self.length,
                self.periods,
                self.r_min,
                self.exponent,
                self.S,
            )
            <= 0
        ):
            raise ValueError("采样、波长、倍率、掩模尺寸和显影参数必须为正")
        if min(self.dose, self.C, self.diffusion, self.seconds, self.r_max) < 0 or not (
            0 < self.threshold < 1 and self.notch > 1
        ):
            raise ValueError("检查曝光、扩散及显影参数")
        if not 0 <= self.sigma_i <= self.sigma_o <= 1:
            raise ValueError("需要 0 ≤ σ 内 ≤ σ 外 ≤ 1")
        films = np.asarray(self.films, float)
        if (
            films.ndim != 2
            or films.shape[1] != 3
            or not (1 < self.m < len(films) <= 32)
        ):
            raise ValueError("膜系每行需为 n, k, d，目标胶层须为中间层")
        if (
            not np.isfinite(films).all()
            or (films[:, 0] <= 0).any()
            or (films[:, 1] < 0).any()
            or (films[1:-1, 2] <= 0).any()
            or films[0, 1] != 0
        ):
            raise ValueError("需要 n>0、k≥0、内部膜厚>0，入射介质无吸收")
        if not 0 < self.NA < min(films[0, 0], 1 / self.mag):
            raise ValueError("NA 须小于像方折射率且物方 NA < 1")
        if self.dx * self.NA / self.wavelength >= 0.25:
            raise ValueError("强度采样不足，请减小 dx 至 λ/(4 NA) 以下")
        if (
            not 1 <= films[self.m - 1, 2] / self.dz <= 160
            or self.diffusion / min(self.dx, self.dz) > 100
        ):
            raise ValueError("胶层需分成 1–160 个区间，扩散长度须 ≤ 100 个采样步长")


FULL = Settings(N=512, Ns=41, dx=20, dz=10)


def Jones_Polar_ex(FX, FY, wavelength, n=1.0):
    """Ill_ex rotation, shape (...,3,3). Call only on propagating pupil rays."""
    u, v = np.broadcast_arrays(
        np.asarray(FX) * wavelength / n, np.asarray(FY) * wavelength / n
    )
    s2 = u * u + v * v
    if np.any(s2 > 1 + 1e-12):
        raise ValueError("Jones 旋转只适用于传播波")
    c = np.sqrt(np.maximum(0, 1 - s2))
    # (1-cos(theta))/sin(theta)^2 = 1/(1+cos(theta)), also at the origin.
    b = 1 / (1 + c)
    uv = -u * v * b
    return np.stack(
        (1 - u * u * b, uv, u, uv, 1 - v * v * b, v, -u, -v, c), axis=-1
    ).reshape(u.shape + (3, 3))


@dataclass
class Stack:
    theta: np.ndarray  # complex angles by layer
    kz: np.ndarray
    alpha: np.ndarray  # intensity decay along z (1/nm)
    phase: np.ndarray  # single pass propagation, 1 for half-spaces
    r: np.ndarray  # effective reflection at each bottom
    t: np.ndarray  # forward field at each top relative to incident wave


def film_stack(pol, theta, n, k, d, wavelength):
    """Coherent Fresnel recursion. First axis indexes media, including half-spaces.

    p reflection is signed in a common tangential direction. The backward
    p basis in sp2xyz_R flips that direction, hence its coefficient is -r_p.
    t is an electric field amplitude (not a power transmittance).
    """
    n, k, d = [np.asarray(x, float) for x in (n, k, d)]
    if (
        pol not in ("s", "p")
        or n.ndim != 1
        or len(n) < 2
        or not n.shape == k.shape == d.shape
    ):
        raise ValueError("需要 s 或 p 及等长的 n, k, d 一维数组")
    if not (
        wavelength > 0
        and np.all(n > 0)
        and np.all(k >= 0)
        and k[0] == 0
        and np.all(d[1:-1] >= 0)
    ):
        raise ValueError("无效波长或膜系")
    theta = np.asarray(theta, float)
    if not np.isfinite(theta).all() or np.any(abs(theta) >= np.pi / 2):
        raise ValueError("入射角绝对值应小于 π/2")
    shape = (-1,) + (1,) * theta.ndim
    index = (n + 1j * k).reshape(shape)
    q = n[0] * np.sin(theta)
    # Passive square-root branch keeps evanescent and absorbing waves decaying.
    gamma = np.sqrt(index**2 - q**2 + 0j)
    if np.any(gamma[1:-1] == 0):
        raise ValueError("中间层恰处临界角，行波振幅分解奇异，请调整入射角或频率采样")
    cos = gamma / index
    angles = -1j * np.log(cos + 1j * q / index)
    kz = 2 * np.pi / wavelength * gamma
    phase = np.ones_like(kz)
    phase[1:-1] = np.exp(1j * kz[1:-1] * d[1:-1].reshape(shape))
    if pol == "s":
        left, right = gamma[:-1], gamma[1:]
    else:
        left, right = index[:-1] * cos[1:], index[1:] * cos[:-1]
    fij = (left - right) / (left + right)
    tij = 2 * gamma[:-1] / (left + right)
    r = np.zeros_like(kz)
    t = np.ones_like(kz)
    for i in range(len(n) - 2, -1, -1):
        load = r[i + 1] * phase[i + 1] ** 2
        denom = 1 + fij[i] * load
        r[i] = (fij[i] + load) / denom
        t[i + 1] = tij[i] / denom
    for j in range(1, len(n)):
        t[j] *= t[j - 1] * phase[j - 1]
    return Stack(angles, kz, 2 * kz.imag, phase, r, t)


def E_trans_coeff_eff(
    polarization, theta, n_total, k_total, d_total, m, wavelength, *, return_alpha=False
):
    """All.m outputs (t, r, a, Theta), optionally followed by alpha_z.

    m is one-based, angles in radians. a includes phase and attenuation.
    alpha_z is the intensity decay constant per unit of length used for wavelength.
    """
    stack = film_stack(polarization, theta, n_total, k_total, d_total, wavelength)
    if not 1 <= m <= len(n_total):
        raise ValueError("膜层编号越界")
    fields = (stack.t, stack.r, stack.phase, stack.theta)
    if return_alpha:
        fields += (stack.alpha,)
    return tuple(x[m - 1] for x in fields)


def make_mask(p):
    # MATLAB's tm(rowMask,colMask) varies periodically along the row axis.
    x = (np.arange(p.N) - p.N // 2 + 1) * p.dx / p.mag
    lines = (np.floor(np.abs(x) * 2 / p.pitch + 0.5) % 2 == 0) & (
        abs(x) < p.pitch * p.periods / 2
    )
    window = abs(x) <= p.length / 2
    if not (lines.any() and window.any()):
        raise ValueError("掩模为空")
    return x, lines[:, None] * window


def illumination(p):
    s = np.linspace(-1, 1, p.Ns) if p.Ns > 1 else np.zeros(1)
    sx, sy = np.meshgrid(s, s)
    radius = np.hypot(sx, sy)
    active = (radius >= p.sigma_i - 1e-12) & (radius <= p.sigma_o + 1e-12)
    if not active.any():
        raise ValueError("没有采到光源点，请增大 Ns 或放宽 σ 范围")
    return (
        active,
        sx[active] * p.mag * p.NA / p.wavelength,
        sy[active] * p.mag * p.NA / p.wavelength,
    )


def _film_transfer(s, p_stack, layer, z, d, phi):
    """Return xyz response to s,p at each depth and active frequency."""
    c, sn = np.cos(phi), np.sin(phi)
    angle = s.theta[layer]
    kz = s.kz[layer]
    down = np.exp(1j * z[:, None] * kz)
    up = np.exp(
        1j * (2 * d - z[:, None]) * kz
    )  # avoids multiplying zero by exp(+large)
    es = s.t[layer] * (down + s.r[layer] * up)
    ep = p_stack.t[layer] * (down + p_stack.r[layer] * up)
    ez = p_stack.t[layer] * (down - p_stack.r[layer] * up)
    radial = -np.cos(angle) * ep
    return np.stack(
        (
            -sn * es,
            c * radial,
            c * es,
            sn * radial,
            np.zeros_like(es),
            np.sin(angle) * ez,
        ),
        axis=1,
    ).reshape(len(z), 3, 2, -1)


def _intensity(fields, rows, cols, size, N):
    """Batched inverse transforms on a grid wide enough for intensity."""
    freq = np.zeros(fields.shape[:-1] + (size, size), complex)
    freq[..., rows, cols] = fields
    e = ifft2(freq, overwrite_x=True)
    return (np.abs(e) ** 2).sum(axis=-3) * (size / N) ** 4


def aerial_bulk(p, progress=lambda *_: None, *, dense=False):
    """Return diagnostics and 3D intensity. dense=True uses full inverse FFTs."""
    p.validate()
    x, mask = make_mask(p)
    source, sx, sy = illumination(p)
    n, k, d = np.asarray(p.films, float).T
    m = p.m - 1
    z = np.linspace(0, d[m], int(np.ceil(d[m] / p.dz)) + 1)
    N, w = p.N, p.wavelength
    axis = np.arange(N) - N // 2
    ix, iy = np.meshgrid(axis, axis)
    df = 1 / (N * p.dx)
    aperture = np.hypot(ix, iy) * df <= p.NA / w
    rows, cols = iy[aperture], ix[aperture]
    fx, fy = cols * df, rows * df
    obj = Jones_Polar_ex(fx * p.mag, fy * p.mag, w)
    img = Jones_Polar_ex(fx, fy, w, n[0])
    pupil = np.sqrt(obj[:, 2, 2] / img[:, 2, 2]) * np.exp(
        2j * np.pi * n[0] * p.defocus * (1 - img[:, 2, 2]) / w
    )
    phi = np.arctan2(fy, fx)
    angle = np.arcsin(w * np.hypot(fx, fy) / n[0])
    s, pp = [film_stack(pol, angle, n, k, d, w) for pol in ("s", "p")]
    transfer = _film_transfer(s, pp, m, z, d[m], phi)
    # |E|^2 has twice the bandwidth of E. Sum before a single interpolation.
    size = N if dense else min(N, next_fast_len(4 * int(cols.max()) + 1))
    bulk = np.zeros((len(z), size, size))
    air = np.zeros((size, size))
    polarization = np.deg2rad(p.pol_deg)
    js = Jones_Polar_ex(sx, sy, w) @ np.array(
        [np.cos(polarization), np.sin(polarization), 0]
    )
    # The mask is an outer product: two 1D FFTs replace each 2D mask FFT.
    mid = N // 2 - 1
    tx = fft(mask[mid, :] * np.exp(2j * np.pi * sx[:, None] * x))
    ty = fft(mask[:, mid] * np.exp(2j * np.pi * sy[:, None] * x))
    sn, c = np.sin(phi), np.cos(phi)
    batch = max(1, 500000 // size**2)
    for i, incident in enumerate(js):
        spectrum = tx[i, cols] * ty[i, rows]
        field = np.einsum("fji,j->fi", obj, incident) * (pupil * spectrum)[:, None]
        projected = np.einsum("fij,fj->if", img, field)
        air += _intensity(projected, rows, cols, size, N)
        px, py = field[:, :2].T
        sp = np.array([-sn * px + c * py, -c * px - sn * py])
        # Bound memory of frequency and spatial arrays for large depth stacks.
        for start in range(0, len(z), batch):
            block = slice(start, start + batch)
            xyz = np.einsum("zcpf,pf->zcf", transfer[block], sp)
            bulk[block] += _intensity(xyz, rows, cols, size, N)
        progress(i + 1, len(sx))

    def expand(a):
        if size != N:
            a = resample(resample(a, N, axis=-1), N, axis=-2)
        return np.maximum(a, 0) / len(sx)

    def grid(values):
        result = np.zeros((N, N), values.dtype)
        result[aperture] = values
        return result

    return {
        "source": source,
        "mask": mask,
        "pupil": grid(pupil),
        "jones_zx": grid(img[:, 2, 0]),
        "theta": grid(s.theta[m]),
        "alpha": grid(s.alpha[m]),
        "phase": grid(s.phase[m]),
        "ts": grid(s.t[m]),
        "tp": grid(pp.t[m]),
        "rs": grid(s.r[m]),
        "rp": grid(pp.r[m]),
        "air": n[0] * expand(air),
        "bulk": abs(n[m] + 1j * k[m]) * expand(bulk),
        "z": z,
        "x": x * p.mag,
        "frequency": axis * df,
    }
