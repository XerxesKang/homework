"""Vector imaging with exp(+i k z), n + i*kappa. Lengths in nm."""

import re
from dataclasses import dataclass
from math import factorial

import numpy as np
from scipy.fft import fft, fft2, ifft2, next_fast_len
from scipy.ndimage import map_coordinates
from scipy.signal import resample


@dataclass(frozen=True)
class Settings:
    # Preview doubles the lateral and axial step relative to full sampling.
    N: int = 96
    Ns: int = 9
    dx: float = 40
    dz: float = 20
    wavelength: float = 365
    NA: float = 0.9
    mag: float = 0.25
    sigma_i: float = 0.5
    import_stage: str = "bulk"
    bulk_data: tuple = ()
    bulk_xz: bool = False
    open_frame: bool = True
    relative_rc: bool = False
    sigma_grid: bool = False
    sigma_o: float = 0.8
    defocus: float = 0
    wave_rotation: float = 0
    pol_deg: float = 0
    pitch: float = 1600
    length: float = 0
    periods: int = 0
    # Each row is (n, kappa, d_nm). Outer half-spaces have unused d=0.
    films: tuple = ((1, 0, 0), (1.72, 0.024, 700), (1.63, 0.31, 200), (6.522, 2.705, 0))
    m: int = 2  # one-based, as in All.m
    C: float = 0.008
    bulk_target: float = 0
    dose: float = 220
    diffusion: float = 36.2
    model: str = "ENHANCED NORCH"
    r_base: float = 1.0
    k_enh: float = 114.6
    k_inh: float = 1 / 0.036 - 1
    inhibition: float = 2.0
    r_max: float = 115.6
    r_min: float = 0.036
    threshold: float = 0.65
    exponent: float = 1.97
    notch: float = 20.67
    S: float = 201.6
    seconds: float = 60
    cd_low_pct: float = 5
    cd_high_pct: float = 15
    angle_pct: float = 10

    full_development: bool = True
    source_type: str = "annular"
    source_data: tuple = ()
    polarization: str = "linear"
    mask_type: str = "denseLines"
    mask_data: tuple = ()
    cd: float = 0
    hole_x: float = 800
    hole_y: float = 800
    pitch_x: float = 1600
    count_x: int = 0
    offset_x: float = 0
    offset_y: float = 0
    rotation: float = 0
    ellipse: bool = False
    invert: bool = False
    rectangles: tuple = ((0, 0, 3200, 800, 1), (0, 0, 800, 3200, 1))
    wave_data: tuple = ()
    zernike: tuple = (0.0,) * 37
    ez_mode: str = "A"
    imaging: str = "vector"

    def __post_init__(self):
        # Freeze imported arrays so equality-based cache keys remain stable.
        for key in ("bulk_data", "source_data", "mask_data", "wave_data", "films", "rectangles"):
            object.__setattr__(
                self, key, tuple(tuple(map(float, row)) for row in getattr(self, key))
            )
        object.__setattr__(self, "zernike", tuple(map(float, self.zernike)))

    def validate(self):
        if self.imaging not in ("vector", "scalar"):
            raise ValueError("请选择矢量或 Abbe 标量")
        if self.ez_mode not in ("A", "B"):
            raise ValueError("三处变迹模型 版本须为 A 或 B")
        for name, value in vars(self).items():
            if name in ("bulk_xz", "open_frame", "relative_rc", "sigma_grid", "full_development", "ellipse", "invert"):
                if not isinstance(value, bool):
                    raise ValueError(f"{name} 须为布尔值")
                continue
            if name in (
                "import_stage", "bulk_data",
                "films",
                "source_data",
                "source_type",
                "model",
                "ez_mode",
                "imaging",
                "mask_data",
                "wave_data",
                "mask_type",
                "rectangles",
                "polarization",
                "zernike",
            ):
                continue
            if type(value) not in (int, float) or not np.isfinite(value):
                raise ValueError(f"{name} 必须是有限数值")
        if any(type(v) is not int for v in (self.N, self.Ns, self.m, self.periods)):
            raise ValueError("N、Ns、m、periods 必须为整数")
        if not (
            0 <= self.cd_low_pct < self.cd_high_pct <= 100
            and 0 <= self.angle_pct <= 100
        ):
            raise ValueError("CD 高度下限须小于上限，测量高度须在 0–100% 之间")
        if self.N < 1:
            raise ValueError("掩膜与晶圆共用的网格点数 N 须为正整数")
        if self.Ns < 1:
            raise ValueError("光源网格 Ns 须为正整数")
        if (
            min(
                self.dx,
                self.dz,
                self.wavelength,
                self.mag,
                self.pitch,
                self.r_min,
                self.exponent,
                self.S,
            )
            <= 0
        ):
            raise ValueError("采样、波长、倍率、掩模尺寸和显影参数必须为正")
        if min(self.length, self.periods) < 0:
            raise ValueError("线长和重复数不能为负")
        if min(self.bulk_target, self.dose, self.C, self.diffusion, self.seconds, self.r_max) < 0 or not (
            0 < self.threshold < 1 and self.notch > 1
        ):
            raise ValueError("检查曝光、扩散及显影参数")
        if self.model not in ("MACK", "ENHANCED MACK", "NORCH", "ENHANCED NORCH"):
            raise ValueError("未知显影速率模型")
        if self.model == "MACK" and self.exponent <= 1:
            raise ValueError("MACK 反应指数须大于 1")
        if min(self.r_base, self.inhibition) <= 0 or min(self.k_enh, self.k_inh) < 0:
            raise ValueError("检查 ENHANCED MACK 的基准速率与增强、抑制参数")
        if self.wave_data:
            a = np.asarray(self.wave_data)
            if a.shape != (len(a), len(a)) or not np.isfinite(a).all():
                raise ValueError("像差 TXT 需为有限实数方阵，单位 waves")
        if len(self.zernike) != 37 or not np.isfinite(self.zernike).all():
            raise ValueError("请填写 37 项有限的像差系数")
        inner = self.sigma_i if self.source_type == "annular" else 0
        if self.source_type != "txt" and not 0 <= inner <= self.sigma_o <= 1:
            raise ValueError("需要 0 ≤ σ 内 ≤ σ 外 ≤ 1")
        films = np.asarray(self.films, float)
        if films.ndim != 2 or films.shape[1] != 3 or not (1 < self.m < len(films)):
            raise ValueError("膜系每行需为 n, k, d，目标胶层须为中间层")
        if (
            not np.isfinite(films).all()
            or (films[:, 0] <= 0).any()
            or (films[:, 1] < 0).any()
            or (films[1:-1, 2] <= 0).any()
            or films[0, 1] != 0
        ):
            raise ValueError("需要 n>0、k≥0、内部膜厚>0，入射介质无吸收")
        if self.import_stage not in ("bulk", "latent", "peb", "rate"):
            raise ValueError("未知导入阶段")
        if self.bulk_data:
            a = np.asarray(self.bulk_data)
            if a.ndim != 2 or min(a.shape) < 2 or not np.isfinite(a).all() or a.min() < 0:
                raise ValueError("输入至少 2×2，数值须为非负有限实数")
            if self.import_stage in ("latent", "peb") and a.max() > 1:
                raise ValueError("潜像和 PEB 浓度须在 [0,1]")
            if self.import_stage == "rate" and a.min() <= 0:
                raise ValueError("显影速率须大于 0 nm/s")
            if a.shape[1] != self.N or not np.isclose(
                self.dz * len(a), films[self.m - 1, 2], rtol=1e-8, atol=0
            ):
                raise ValueError("截面列数应为 N，行数 × dz 应等于胶厚，请检查方向及采样")
            if self.bulk_target:
                raise ValueError("导入数据时请将目标峰值设为 0")
        if not 0 < self.NA < min(films[0, 0], 1 / self.mag):
            raise ValueError("NA 须小于像方折射率且物方 NA < 1")
        if self.dx * self.NA / self.wavelength >= 0.25:
            raise ValueError("强度采样不足，请减小 dx 至 λ/(4 NA) 以下")


FULL = Settings(N=512, Ns=41, dx=20, dz=10)


def Jones_Polar_ex(FX, FY, wavelength, n=1.0, mode="A"):
    """SPK (A) or SP (B) exit matrix. Transpose for the entrance pupil."""
    if mode not in ("A", "B"):
        raise ValueError("三处变迹模型须为 A 或 B")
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
    # Pad the SP operator to 3x3 without coupling the K channel.
    kx, ky, kz = (u, v, c) if mode == "A" else (np.zeros_like(c),) * 3
    return np.stack(
        (1 - u * u * b, uv, kx, uv, 1 - v * v * b, ky, -u, -v, kz), axis=-1
    ).reshape(u.shape + (3, 3))


@dataclass
class Stack:
    theta: np.ndarray  # complex angles by layer
    kz: np.ndarray
    alpha: np.ndarray  # intensity decay along z (1/nm)
    phase: np.ndarray  # single pass propagation, 1 for half-spaces
    r: np.ndarray  # effective reflection at each bottom
    t: np.ndarray  # forward field at each top relative to incident wave
    interface_r: np.ndarray
    interface_t: np.ndarray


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
    return Stack(angles, kz, 2 * kz.imag, phase, r, t, fij, tij)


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


def read_matrix(text):
    """Parse pasted/loaded TXT data without interpreting Python expressions."""
    rows = []
    for line in text.lstrip("\ufeff").splitlines():
        line = re.split(r"[#%]", line, 1)[0].strip()
        if not line:
            continue
        row = tuple(float(v) for v in re.split(r"[\s,;]+", line))
        if (rows and len(row) != len(rows[0])) or not np.isfinite(row).all():
            raise ValueError("TXT 每行须有相同列数且均为有限实数")
        rows.append(row)
    if not rows:
        raise ValueError("TXT 中没有数据")
    return tuple(rows)


def fringe_modes():
    """Fringe ordering, signed m specifies cosine (+) or sine (-)."""
    modes = []
    for band in range(6):
        for m in range(band, 0, -1):
            modes.extend(((2 * band - m, m), (2 * band - m, -m)))
        modes.append((2 * band, 0))
    return (*modes, (12, 0))


def Zernike37(x, y, coeff):
    """Unnormalized Fringe Z1–Z37, coordinates in pupil radii, result in waves."""
    coeff = np.asarray(coeff, float)
    if coeff.shape != (37,) or not np.isfinite(coeff).all():
        raise ValueError("需要 37 个有限实数像差系数")
    rho, phi = np.hypot(x, y), np.arctan2(y, x)
    inside = rho <= 1 + 1e-12
    rho = np.where(inside, rho, 0.0)
    wave = np.zeros_like(rho)
    for a, (n, signed_m) in zip(coeff, fringe_modes(), strict=True):
        if a == 0:
            continue
        m = abs(signed_m)
        radial = sum(
            (-1) ** k
            * factorial(n - k)
            / (factorial(k) * factorial((n + m) // 2 - k) * factorial((n - m) // 2 - k))
            * rho ** (n - 2 * k)
            for k in range((n - m) // 2 + 1)
        )
        wave += a * radial * (np.sin(m * phi) if signed_m < 0 else np.cos(m * phi))
    return np.where(inside, wave, 0.0)


def _distance(pos, pitch, count):
    if not pitch > 0 or type(count) is not int or count < 0:
        raise ValueError("周期须为正，重复数须为非负整数")
    if count == 0:
        return (pos + pitch / 2) % pitch - pitch / 2
    index = np.clip(np.floor(pos / pitch + count / 2), 0, count - 1)
    return pos - (index - (count - 1) / 2) * pitch


def _line_profile(p, y):
    width = p.cd or p.pitch / 2
    if width <= 0:
        raise ValueError("线宽须为正，填 0 表示半周期")
    if p.mask_type == "isolatedLine":
        lines = abs(y) < width / 2
    elif width > p.pitch:
        raise ValueError("线宽不能超过周期")
    elif not p.periods:
        local = (y + p.pitch / 2) % p.pitch - p.pitch / 2
        lines = (local >= -width / 2) & (local < width / 2)
    elif p.periods % 2 and width == p.pitch / 2:
        # Match the original MATLAB tie-breaking on pixel boundaries.
        lines = (np.floor(abs(y) * 2 / p.pitch + 0.5) % 2 == 0) & (
            abs(y) < p.pitch * p.periods / 2
        )
    else:
        local = _distance(y, p.pitch, p.periods)
        lines = (local >= -width / 2) & (local < width / 2)
    return lines


def _hole_profile(p, x, y):
    if p.ellipse:
        return (2 * x / p.hole_x) ** 2 + (2 * y / p.hole_y) ** 2 <= 1
    return (abs(x) < p.hole_x / 2) & (abs(y) < p.hole_y / 2)


def make_mask(p):
    """Sample a mask at mask scale. Rows increase downwards, as in All.m."""
    axis = (np.arange(p.N) - (p.N - 1) / 2) * p.dx / p.mag
    X, Y = np.meshgrid(axis - p.offset_x, axis - p.offset_y)
    rad = np.deg2rad(p.rotation)
    c, s = np.cos(rad), np.sin(rad)
    if p.rotation % 90 == 0:
        c, s = np.rint(c), np.rint(s)
    x, y = c * X + s * Y, -s * X + c * Y
    if p.mask_type in ("denseLines", "isolatedLine"):
        mask = _line_profile(p, y) & ((p.length == 0) | (abs(x) <= p.length / 2))
    elif p.mask_type in ("isolatedHole", "denseHoles"):
        if min(p.hole_x, p.hole_y) <= 0:
            raise ValueError("孔径须为正")
        if p.mask_type == "denseHoles":
            if p.hole_x > p.pitch_x or p.hole_y > p.pitch:
                raise ValueError("孔径不能大于周期")
            x = _distance(x, p.pitch_x, p.count_x)
            y = _distance(y, p.pitch, p.periods)
        mask = _hole_profile(p, x, y)
    elif p.mask_type == "custom":
        rects = np.asarray(p.rectangles, float)
        if (
            rects.ndim != 2
            or rects.shape[1] != 5
            or not len(rects)
            or not np.isfinite(rects).all()
            or (rects[:, 2:4] <= 0).any()
            or (rects[:, 4] < 0).any()
            or (rects[:, 4] > 1).any()
        ):
            raise ValueError("自定义矩形每行需为 中心X、中心Y、宽、高、振幅(0–1)")
        mask = np.zeros_like(x)
        for cx, cy, w, h, a in rects:
            mask[(abs(x - cx) < w / 2) & (abs(y - cy) < h / 2)] = a
    elif p.mask_type == "txt":
        a = np.asarray(p.mask_data, float)
        if (
            a.ndim != 2
            or not a.size
            or not np.isfinite(a).all()
            or a.min() < 0
            or a.max() > 1
        ):
            raise ValueError("请导入 0 到 1 的掩膜振幅矩阵")
        fy, fx = [((np.arange(p.N) + 0.5) * n / p.N).astype(int) for n in a.shape]
        mask = a[np.ix_(fy, fx)]
    else:
        raise ValueError("未知掩膜类型")
    return axis, 1.0 - mask if p.invert else mask.astype(float)


def source_axis(p, ns):
    if p.source_type == "txt":
        return normalized_centers(ns)
    extent = p.sigma_o if p.sigma_grid else 1.0
    if ns == 1 or (p.sigma_grid and extent == 0):
        return np.zeros(1)
    return extent * np.linspace(-1, 1, ns)


def illumination(p):
    if p.source_type == "txt":
        a = np.asarray(p.source_data, float)
        if (
            a.ndim != 2
            or not a.size
            or a.shape[0] != a.shape[1]
            or not np.isfinite(a).all()
            or a.min() < 0
        ):
            raise ValueError("请导入非负、有限的光源权重方阵")
        ns = len(a)
    else:
        ns = p.Ns
        if type(ns) is not int or ns < 1:
            raise ValueError("光源网格 Ns 须为正整数")
    s = source_axis(p, ns)
    x, y = np.meshgrid(s, s)
    rho = np.hypot(x, y)
    if p.source_type == "txt":
        weights = np.where(rho <= 1 + 1e-12, a, 0.0)
    elif p.source_type in ("annular", "circular"):
        inner = p.sigma_i if p.source_type == "annular" else 0
        weights = ((rho >= inner - 1e-12) & (rho <= p.sigma_o + 1e-12)).astype(float)
    else:
        raise ValueError("未知光源类型")
    if weights.max() <= 0:
        raise ValueError("单位圆内没有光源点，请检查权重或采样")
    weights /= weights.max()
    weights /= weights.sum()
    scale = p.mag * p.NA / p.wavelength
    return weights, x[weights > 0] * scale, y[weights > 0] * scale


def source_fields(p):
    weights, sx, sy = illumination(p)
    if p.imaging == "scalar":
        return (
            {
                "source": weights,
                "imaging": p.imaging,
                "jones": np.broadcast_to(np.eye(2), (len(sx), 2, 2)),
                "jones_ill": np.broadcast_to(np.eye(3), (len(sx), 3, 3)),
                **{key: np.zeros_like(weights) for key in ("jx", "jy", "jz")},
            },
            sx,
            sy,
            np.tile([1.0, 0.0, 0.0], (len(sx), 1)),
        )
    phi = np.arctan2(sy, sx)
    angles = {
        "x": 0,
        "y": np.pi / 2,
        "linear": np.deg2rad(p.pol_deg),
        "s": phi + np.pi / 2,
        "p": phi,
    }
    mixed = p.polarization == "unpolarized"
    if mixed:
        # Separate incoherent modes, adjacent X then Y at each source point.
        a = np.tile([0.0, np.pi / 2], len(sx))
        sx, sy = np.repeat(sx, 2), np.repeat(sy, 2)
    elif p.polarization in angles:
        a = np.broadcast_to(angles[p.polarization], sx.shape)
    else:
        raise ValueError("未知偏振类型")
    c, s = np.cos(a), np.sin(a)
    jones = np.stack([c, -s, s, c], axis=-1).reshape(-1, 2, 2)
    transverse = np.column_stack([jones[:, :, 0], np.zeros_like(c)])
    ill = Jones_Polar_ex(sx, sy, p.wavelength, mode=p.ez_mode)
    js = (ill @ transverse[..., None])[..., 0]
    components = np.zeros((*weights.shape, 3))
    components[weights > 0] = (
        np.sqrt(np.mean(abs(js.reshape(-1, 2, 3)) ** 2, axis=1)) if mixed else js
    )
    return (
        {
            "source": weights,
            "polarization": p.polarization,
            "jones": jones,
            "jones_ill": ill,
            "jx": components[..., 0],
            "jy": components[..., 1],
            "jz": components[..., 2],
        },
        sx,
        sy,
        js,
    )


def _spectra(mask, x, sx, sy, rows, cols):
    """Cache 1D spectra for separable masks. Stream arbitrary 2D masks."""
    py, px = np.unravel_index(mask.argmax(), mask.shape)
    window = mask[py]
    stripe = mask[:, px] / (mask[py, px] or 1.0)
    ux, ix = np.unique(sx, return_inverse=True)
    uy, iy = np.unique(sy, return_inverse=True)
    ex = np.exp(2j * np.pi * ux[:, None] * x)
    ey = np.exp(2j * np.pi * uy[:, None] * x)
    if np.array_equal(stripe[:, None] * window, mask):
        tx, ty = fft(window * ex), fft(stripe * ey)
        for i, j in zip(ix, iy, strict=True):
            yield tx[i, cols] * ty[j, rows]
    else:
        for i, j in zip(ix, iy, strict=True):
            yield fft2(mask * ex[i] * ey[j, :, None])[rows, cols]


def _film_transfer(angle, kz, ts, tp, rs, rp, z, d, phi):
    """Return xyz response to s,p at each depth and active frequency."""
    down = np.exp(1j * z[:, None] * kz)
    up = np.exp(
        1j * (2 * d - z[:, None]) * kz
    )  # avoids multiplying zero by exp(+large)
    es = ts * (down + rs * up)
    if phi is None:
        # Scalar field continuity and normal derivative continuity (kz admittance).
        return es
    ep = tp * (down + rp * up)
    ez = tp * (down - rp * up)
    c, sn = np.cos(phi), np.sin(phi)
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


def objective(p, fx, fy):
    """Sample the objective without computing film or exposure fields."""
    n0 = p.films[0][0]
    w = p.wavelength
    if p.imaging == "scalar":
        obj = img = np.broadcast_to(np.eye(3), (len(fx), 3, 3))
        ci = np.sqrt(np.maximum(0, 1 - (w * np.hypot(fx, fy) / n0) ** 2))
        co = np.sqrt(np.maximum(0, 1 - (w * p.mag * np.hypot(fx, fy)) ** 2))
    else:
        obj = Jones_Polar_ex(fx * p.mag, fy * p.mag, w, mode=p.ez_mode)
        img = Jones_Polar_ex(fx, fy, w, n0, p.ez_mode)
        ci = _pupil_cosine(img)
        co = _pupil_cosine(obj)
    apodization = np.sqrt(co / ci)
    # Inverse-map the pupil into the unrotated aberration coordinates.
    a = np.deg2rad(p.wave_rotation % 360)
    c, sn = np.cos(a), np.sin(a)
    if p.wave_rotation % 90 == 0:
        c, sn = np.rint(c), np.rint(sn)
    u, v = (c * fx + sn * fy) * w / p.NA, (-sn * fx + c * fy) * w / p.NA
    zernike = Zernike37(u, v, p.zernike)
    imported = np.zeros_like(zernike)
    if p.wave_data:
        # Cell centers cover the normalized pupil. Array axes are Y, X.
        uv = np.stack([v, u])
        coords = (uv + 1) * (len(p.wave_data) / 2) - 0.5
        imported = map_coordinates(
            np.asarray(p.wave_data), coords, order=1, mode="nearest"
        )
    wave = zernike + imported
    defocus = n0 * p.defocus * (1 - ci) / w
    pupil = apodization * np.exp(2j * np.pi * (defocus + wave))
    return obj, img, pupil, zernike, imported, defocus, apodization


def _basis(p, fx, fy):
    obj, img, pupil, zernike, imported, defocus, apodization = objective(p, fx, fy)
    phi = np.arctan2(fy, fx)
    s, pp = _film_basis(p, fx, fy)
    return obj, img, pupil, phi, s, pp, zernike, imported, defocus, apodization


def _film_basis(p, fx, fy):
    n, k, d = np.asarray(p.films, float).T
    w = p.wavelength
    angle = np.arcsin(w * np.hypot(fx, fy) / n[0])
    s = film_stack("s", angle, n, k, d, w)
    # Scalar boundary conditions give the TE response. pp preserves the export layout.
    pp = s if p.imaging == "scalar" else film_stack("p", angle, n, k, d, w)
    return s, pp


def _pupil_cosine(matrix):
    """Direction cosine from transverse columns, independent of the K column."""
    return np.sqrt(np.maximum(0, 1 - np.sum(matrix[:, 2, :2] ** 2, axis=1)))


def _focus_sweep(p, fx, fy, z):
    """Extra pupil phase relative to the configured surface defocus."""
    n0 = p.films[0][0]
    ci = np.sqrt(
        np.maximum(
            0, 1 - ((fx * p.wavelength / n0) ** 2 + (fy * p.wavelength / n0) ** 2)
        )
    )
    slope = n0 * (1 - ci) / p.wavelength
    return np.exp(2j * np.pi * np.outer(z, slope))


def _order_image(p, rays, z, progress, uniform=None, reuse_air=False):
    # Reciprocal lattice expressed in lab coordinates at mask scale.
    a = np.deg2rad(p.rotation)
    normal = np.array([-np.sin(a), np.cos(a)])
    if p.rotation % 90 == 0:
        normal = np.rint(normal)
    dx = p.dx / p.mag
    holes = uniform is None and p.mask_type == "denseHoles"
    if uniform is not None:
        # A constant raster has a single order at the exact source frequency.
        profile = np.array([uniform])
        shape = (1,)
        normal = np.array([0, 1])
        delta = np.zeros((2, 1))
        idx = axis = np.array([0])
    elif holes:
        tangent = np.array([normal[1], -normal[0]])
        ny, nx = [
            max(4, 2 * int(np.ceil(d / (2 * dx) - 1e-12))) for d in (p.pitch, p.pitch_x)
        ]
        shape = (ny, nx)
        kx, ky = np.meshgrid(np.arange(nx) - nx // 2, np.arange(ny) - ny // 2)
        offset = [p.offset_x, p.offset_y]
        x = _distance((kx + 0.5) * p.pitch_x / nx - tangent @ offset, p.pitch_x, 0)
        y = _distance((ky + 0.5) * p.pitch / ny - normal @ offset, p.pitch, 0)
        profile = _hole_profile(p, x, y)
        delta = (
            tangent[:, None] * kx.ravel() / p.pitch_x
            + normal[:, None] * ky.ravel() / p.pitch
        )
        axis = np.arange(nx * ny)
        idx = np.ravel_multi_index((ky.ravel() % ny, kx.ravel() % nx), shape)
    else:
        span = p.N * dx
        size = p.N
        if p.mask_type == "denseLines" and not p.periods and p.pitch <= span:
            span = p.pitch
            size = max(4, 2 * int(np.ceil(span / (2 * dx) - 1e-12)))
        elif normal.all():
            span *= 2
            size *= 2
        axis = np.arange(size) - size // 2
        offset = normal @ [p.offset_x, p.offset_y]
        profile = _line_profile(
            p, (axis + 0.5 * (size % 2 == 0)) * span / size - offset
        ).astype(float)
        shape = (size,)
        delta = normal[:, None] * axis / span
        idx = axis % size
    if uniform is None and p.invert:
        profile = 1 - profile
    size = profile.size
    coeff = np.fft.fftn(np.fft.ifftshift(profile), norm="forward").ravel()
    # Cell centres shift even grids by half a sample relative to ifftshift.
    # Convert their Fourier coefficients back to the physical origin.
    if holes:
        coeff[idx] *= np.exp(-1j * np.pi * (kx.ravel() / nx + ky.ravel() / ny))
    elif size % 2 == 0:
        coeff[idx] *= np.exp(-1j * np.pi * axis / size)
    dims = tuple(range(-len(shape), 0))
    m = p.m - 1
    total = np.zeros((len(z) if reuse_air else 2 * len(z) + 1, size))
    records = []
    for i, (sx, sy, weight, *incident) in enumerate(rays):
        fx, fy = (np.array([[sx], [sy]]) + delta) / p.mag
        keep = np.hypot(fx, fy) <= p.NA / p.wavelength * (1 + 1e-13)
        k = idx[keep]
        fx, fy = fx[keep], fy[keep]
        obj, img, pupil, phi, s, t, *_ = _basis(p, fx, fy)
        film = [s.theta[m], s.kz[m], s.t[m], t.t[m], s.r[m], t.r[m]]
        amplitude = pupil * coeff[k] * np.sqrt(weight)
        if p.imaging == "scalar":
            air = np.zeros((3, len(k)), complex)
            air[0] = amplitude
            sp = air[:2]
            bulk = _film_transfer(*film, z, p.films[m][2], None)[:, None, :] * amplitude
        else:
            field = np.einsum("fji,j->fi", obj, incident) * amplitude[:, None]
            air = np.einsum("fij,fj->if", img, field)
            px, py = field[:, :2].T
            sn, c = np.sin(phi), np.cos(phi)
            sp = np.array([-sn * px + c * py, -c * px - sn * py])
            bulk = np.einsum("zcpf,pf->zcf", _film_transfer(*film, z, p.films[m][2], phi), sp)
        channels = bulk.shape[1]
        fields = bulk
        if not reuse_air:
            sweep = air[None, :channels] * _focus_sweep(p, fx, fy, z)[:, None, :]
            fields = np.concatenate((air[None, :channels], sweep, bulk))
        batch = max(1, 500000 // size)
        for start in range(0, len(fields), batch):
            block = fields[start : start + batch]
            spectrum = np.zeros((len(block), channels, size), complex)
            spectrum[:, :, k] = block
            values = np.fft.ifftn(
                spectrum.reshape(len(block), channels, *shape),
                axes=dims,
                norm="forward",
            )
            total[start : start + len(block)] += np.sum(
                abs(values) ** 2, axis=1
            ).reshape(len(block), size)
        records.append(
            np.column_stack(
                (
                    np.full(len(k), i + 1),
                    axis[keep],
                    fx,
                    fy,
                    coeff[k],
                    air.T,
                    sp.T,
                    *film,
                )
            )
        )
        progress(i + 1, len(rays))
    # Synthesize the periodic intensity at the actual wafer coordinates.
    x = (np.arange(p.N) - (p.N - 1) / 2) * dx
    # Intensity differences never exceed twice the pupil radius.
    use = np.hypot(*delta) <= 2 * p.NA * p.mag / p.wavelength + 1e-12
    modes = np.fft.fftn(
        total.reshape(len(total), *shape), axes=dims, norm="forward"
    ).reshape(total.shape)[:, idx[use]]
    ex, ey = [np.exp(2j * np.pi * np.outer(x, v)) for v in delta[:, use]]
    if not holes and not normal.all():
        values = (modes @ (ex if normal[0] else ey).T).real
        out = values[:, None, :] if normal[0] else values[:, :, None]
        out = np.broadcast_to(out, (len(total), p.N, p.N))
    else:
        out = np.array([((ey * row) @ ex.T).real for row in modes])
    out = np.maximum(out, 0)
    key = "hole_orders" if holes else "line_orders"
    extra = {"uniform_orders" if uniform is not None else key: np.vstack(records)}
    if holes:
        extra["cell_shape"] = shape
    return out[: -len(z)], out[-len(z) :], max(shape), extra


def _order_fields(data, j, h, weight, z):
    key = next(k for k in ("uniform_orders", "line_orders", "hole_orders") if k in data)
    orders = np.reshape(data[key], (-1, 16))
    r = orders[orders[:, 0].real == j]
    fx, fy = r[:, 2:4].real.T
    x = np.ravel(data["x"])
    ex, ey = [np.exp(2j * np.pi * np.outer(x, v)) for v in (fx, fy)]

    def spatial(values):
        return np.stack([(ey * col) @ ex.T for col in values.T], axis=-1)

    thickness = z[0] + z[-1]
    sp = r[:, 8:10]
    if data.get("imaging") == "scalar":
        scalar = _film_transfer(*r[:, 10:].T, z[h - 1 : h], thickness, None)
        bulk = scalar.T * r[:, 5:8]
    else:
        transfer = _film_transfer(
            *r[:, 10:].T, z[h - 1 : h], thickness, np.arctan2(fy, fx)
        )
        bulk = np.einsum("cpf,fp->fc", transfer[0], sp)
    return {
        "source_index": j,
        "z_index": h,
        "z_nm": z[h - 1],
        "weight": weight,
        "spectrum": r[:, 4],
        "frequencies": r[:, 2:4].real,
        "sp": sp,
        "air": spatial(r[:, 5:8]),
        "bulk": spatial(bulk),
    }


def normalized_centers(n):
    return (2 * np.arange(n) + 1 - n) / n


def source_fields_used(p):
    keys = ["source_type", "NA", "wavelength", "mag", "imaging"]
    keys += ["source_data"] if p.source_type == "txt" else ["Ns", "sigma_o", "sigma_grid"]
    if p.source_type == "annular":
        keys.append("sigma_i")
    if p.imaging == "vector":
        keys += ["ez_mode", "polarization"]
        if p.polarization == "linear":
            keys.append("pol_deg")
    return keys


def mask_fields_used(p):
    keys = ["N", "dx", "mag", "mask_type", "invert"]
    if p.mask_type == "txt":
        return keys + ["mask_data"]
    keys += ["offset_x", "offset_y", "rotation"]
    return (
        keys
        + {
            "custom": ["rectangles"],
            "denseLines": ["cd", "length", "pitch", "periods"],
            "isolatedLine": ["cd", "length", "pitch"],
            "denseHoles": [
                "hole_x",
                "hole_y",
                "ellipse",
                "pitch",
                "pitch_x",
                "count_x",
                "periods",
            ],
            "isolatedHole": ["hole_x", "hole_y", "ellipse"],
        }[p.mask_type]
    )


def objective_fields_used(p):
    keys = [
        "wavelength",
        "NA",
        "mag",
        "imaging",
        "zernike",
        "wave_data",
        "defocus",
        "wave_rotation",
    ]
    return keys + ["ez_mode"] if p.imaging == "vector" else keys


def optical_changes(old, p):
    def changed(keys):
        return old is None or any(getattr(old, k) != getattr(p, k) for k in keys)

    source = changed(source_fields_used(p) + ["relative_rc"]) or (
        p.relative_rc and old.films[0][0] != p.films[0][0]
    )
    mask = changed(mask_fields_used(p))
    objective = changed(objective_fields_used(p)) or old.films[0][0] != p.films[0][0]
    depth = changed(["dz"]) or old.films[old.m - 1][2] != p.films[p.m - 1][2]
    films = changed(["films", "m", "NA", "N", "dx", "wavelength", "imaging"])
    air = source or mask or objective or depth or changed(["open_frame"])
    return {
        "source": source,
        "mask": mask,
        "objective": objective,
        "films": films,
        "air": air,
        "bulk": air or films or changed(["bulk_target"]),
    }


def peak_factor(target, peak):
    if not target:
        return 1.0
    if not peak > 0 or not np.isfinite(target / peak):
        raise ValueError("胶内峰值无法归一化，请检查光强或关闭目标峰值")
    return target / peak


def aerial_bulk(p, progress=lambda *_: None, *, dense=False, previous=None):
    """Return diagnostics and 3D intensity. dense=True uses full inverse FFTs."""
    p.validate()
    old, cache = previous or (None, None)
    changed = optical_changes(old, p)
    if changed["bulk"] and not changed["air"] and not changed["films"]:
        factor = peak_factor(p.bulk_target, cache["raw_bulk_peak"])
        ratio = factor / cache["bulk_factor"]
        return dict(cache, bulk=cache["bulk"] * ratio,
                    bulk_scale=cache["bulk_scale"] * ratio, bulk_factor=factor)
    reuse_mask = not changed["mask"]
    reuse_air = not changed["air"]
    x, mask = (cache["mask_axis"], cache["mask"]) if reuse_mask else make_mask(p)
    if not changed["source"]:
        source = {
            k: cache[k] for k in ("source", "jx", "jy", "jz", "jones", "jones_ill")
        }
        weights = source["source"]
        source_rays = cache["source_rays"]
        modes = len(source_rays) // np.count_nonzero(weights)
        # Archives use column-major order. Restore the original summation order.
        order = np.lexsort(np.nonzero(weights))
        rays = source_rays.reshape(-1, modes, 6)[np.argsort(order)].reshape(-1, 6)
        sx, sy = rays[:, :2].T
        js = rays[:, 3:] * np.sqrt(rays[:, 2:3])
    else:
        source, sx, sy, js = source_fields(p)
        weights = source["source"]
        # Column-major active coordinates match MATLAB find() in both archives.
        source_order = np.lexsort(np.nonzero(weights))
        modes = len(js) // len(source_order)
        source_order = (source_order[:, None] * modes + np.arange(modes)).ravel()
        ray_weight = np.repeat(weights[weights > 0] / modes, modes)
        if p.relative_rc:
            # Divide each coherent field by its own zero-order RC via intensity weights.
            q = p.wavelength * np.hypot(sx, sy)
            ray_weight *= np.sqrt((1 - (q / (p.mag * p.films[0][0])) ** 2) / (1 - q**2))
        source_rays = np.column_stack((sx, sy, ray_weight, js))[source_order]
        js = js * np.sqrt(ray_weight[:, None])
        source["jones_ill"] = np.moveaxis(source["jones_ill"][source_order], 0, -1)
    n, k, d = np.asarray(p.films, float).T
    m = p.m - 1
    nz = max(2, int(np.ceil(d[m] / p.dz)))
    z = (np.arange(nz) + 0.5) * (d[m] / nz)
    N, w = p.N, p.wavelength
    axis = np.arange(N) - N // 2
    ix, iy = np.meshgrid(axis, axis)
    df = 1 / (N * p.dx)
    aperture = np.hypot(ix, iy) * df <= p.NA / w
    rows, cols = iy[aperture], ix[aperture]
    fx, fy = cols * df, rows * df
    order = np.lexsort((rows, cols))
    phi = np.arctan2(fy, fx)
    # The saved basis is column-major. Map it back to FFT traversal order.
    inverse = np.argsort(order)
    if changed["objective"] or p.N != old.N or p.dx != old.dx:
        obj, img, pupil, zernike, imported, defocus, apodization = objective(p, fx, fy)
    else:
        obj, img = (
            np.moveaxis(cache[k], -1, 0)[inverse] for k in ("jones_obj", "jones_img")
        )
        pupil, zernike, imported, defocus, apodization = (
            cache[k][aperture]
            for k in (
                "pupil",
                "wave_zernike",
                "wave_import",
                "wave_defocus",
                "apodization",
            )
        )
    if changed["films"]:
        s, pp = _film_basis(p, fx, fy)
    else:

        def restore(pol):
            keys = (
                "layer_theta",
                "layer_kz",
                "layer_alpha",
                "layer_phase",
                "layer_r" + pol,
                "layer_t" + pol,
                "interface_r" + pol,
                "interface_t" + pol,
            )
            return Stack(*(cache[k][inverse].T for k in keys))

        s, pp = restore("s"), restore("p")
    line = p.length == 0 and p.mask_type in ("denseLines", "isolatedLine")
    extra = {}
    lattice = (
        p.mask_type == "denseHoles"
        and p.count_x == p.periods == 0
        and max(p.pitch, p.pitch_x) <= N * p.dx / p.mag
    )
    uniform = None
    if not (line or lattice) and np.all(mask == mask[0, 0]):
        uniform = mask[0, 0]
    if line or lattice or uniform is not None:
        air, bulk, size, extra = _order_image(
            p, source_rays, z, progress, uniform, reuse_air
        )
    else:
        transfer = _film_transfer(
            s.theta[m],
            s.kz[m],
            s.t[m],
            pp.t[m],
            s.r[m],
            pp.r[m],
            z,
            d[m],
            None if p.imaging == "scalar" else phi,
        )
        # |E|^2 has twice the bandwidth of E. Sum before a single interpolation.
        size = N if dense else min(N, next_fast_len(4 * int(cols.max()) + 1))
        bulk = np.zeros((len(z), size, size))
        air = None if reuse_air else np.zeros_like(bulk)
        if not reuse_air:
            nominal = np.zeros((size, size))
        focus = None if reuse_air else _focus_sweep(p, fx, fy, z)
        spectra = _spectra(mask, x, sx[::modes], sy[::modes], rows, cols)
        sn, c = np.sin(phi), np.cos(phi)
        batch = max(1, 500000 // size**2)
        for i, incident in enumerate(js):
            if i % modes == 0:
                spectrum = next(spectra)
            if p.imaging == "scalar":
                amplitude = pupil * spectrum * incident[0]
                if not reuse_air:
                    nominal += _intensity(amplitude[None, :], rows, cols, size, N)
                for start in range(0, len(z), batch):
                    block = slice(start, start + batch)
                    for dest, factors in ((air, focus), (bulk, transfer)):
                        if dest is None:
                            continue
                        field = (amplitude * factors[block])[:, None, :]
                        dest[block] += _intensity(field, rows, cols, size, N)
                progress(i + 1, len(sx))
                continue
            field = np.einsum("fji,j->fi", obj, incident) * (pupil * spectrum)[:, None]
            projected = np.einsum("fij,fj->if", img, field)
            if not reuse_air:
                nominal += _intensity(projected, rows, cols, size, N)
            px, py = field[:, :2].T
            sp = np.array([-sn * px + c * py, -c * px - sn * py])
            # Bound memory of frequency and spatial arrays for large depth stacks.
            for start in range(0, len(z), batch):
                block = slice(start, start + batch)
                if not reuse_air:
                    swept = projected[None] * focus[block, None, :]
                    air[block] += _intensity(swept, rows, cols, size, N)
                xyz = np.einsum("zcpf,pf->zcf", transfer[block], sp)
                bulk[block] += _intensity(xyz, rows, cols, size, N)
            progress(i + 1, len(sx))

        def expand(a):
            if size != N:
                a = resample(resample(a, N, axis=-1), N, axis=-2)
            return np.maximum(a, 0)

        if not reuse_air:
            air = expand(np.concatenate((nominal[None], air)))
        bulk = expand(bulk)

    def grid(values):
        result = np.zeros((N, N), values.dtype)
        result[aperture] = values
        return result

    # Diagnostic spectrum of the displayed raster (independent of line orders).
    if reuse_mask:
        display = cache["mask_spectrum"]
    elif line and p.rotation % 90 == 0:
        display = np.zeros((N, N), complex)
        if p.rotation % 180 == 0:
            display[:, N // 2] = N * np.fft.fftshift(fft(mask[:, 0]))
        else:
            display[N // 2, :] = N * np.fft.fftshift(fft(mask[0]))
    else:
        display = np.fft.fftshift(fft2(mask))
    ns = len(weights)
    # A clear mask transmits only the zero order. Jones transport preserves
    # its norm and pupil phase cancels before the incoherent intensity sum.
    rho = w * np.hypot(*source_rays[:, :2].T)
    gain = np.sqrt((1 - rho**2) / (1 - (rho / (p.mag * n[0]))**2))
    clear = float(n[0] * (source_rays[:, 2] @ gain))
    reference = clear if p.open_frame else 1.0
    air_scale = n[0] / reference
    bulk_scale = abs(n[m] + 1j * k[m]) / reference
    bulk *= bulk_scale
    raw_peak = float(bulk.max())
    factor = peak_factor(p.bulk_target, raw_peak)
    if p.bulk_target:
        bulk *= factor
    return {
        **source,
        **extra,
        "source_axis": source_axis(p, ns),
        "source_rays": source_rays,
        "polarization": p.polarization,
        "mask_axis": x,
        "mask_spectrum": display,
        "y": x * p.mag,
        "fft_size": size,
        "aperture": aperture,
        "pupil_rays": np.column_stack((fx, fy))[order],
        "jones_obj": np.moveaxis(obj[order], 0, -1),
        "jones_img": np.moveaxis(img[order], 0, -1),
        "wave_zernike": grid(zernike),
        "wave_import": grid(imported),
        "wave_defocus": grid(defocus),
        "apodization": grid(apodization),
        "ez_mode": p.ez_mode,
        "imaging": p.imaging,
        "clear_intensity": clear,
        "air_scale": air_scale,
        "bulk_scale": bulk_scale * factor,
        "raw_bulk_peak": raw_peak,
        "bulk_factor": factor,
        "interface_rs": s.interface_r.T[order],
        "interface_rp": pp.interface_r.T[order],
        "interface_ts": s.interface_t.T[order],
        "interface_tp": pp.interface_t.T[order],
        "layer_theta": s.theta.T[order],
        "layer_kz": s.kz.T[order],
        "layer_alpha": s.alpha.T[order],
        "layer_phase": s.phase.T[order],
        "layer_ts": s.t.T[order],
        "layer_tp": pp.t.T[order],
        "layer_rs": s.r.T[order],
        "layer_rp": pp.r.T[order],
        "kz": grid(s.kz[m]),
        "wavefront": grid(zernike + imported),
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
        "air": cache["air"] if reuse_air else air_scale * air[0],
        "air3d": cache["air3d"] if reuse_air else air_scale * air[1:],
        "air_defocus": p.defocus + z,
        "bulk": bulk,
        "z": z,
        "x": x * p.mag,
        "frequency": axis * df,
    }


def ray_fields(data, source_index=None, z_index=None):
    """Recover one weighted coherent ray on the full grid, from either MAT or Python.

    Both indices are one-based. XYZ is the last dimension. With source weight
    already included, sum scale * abs(E)**2 over sources and components.
    """
    rays = np.reshape(data["source_rays"], (-1, 6))
    z = np.ravel(data["z"])
    if source_index is None:
        source_index = int(rays[:, 2].argmax()) + 1
    if z_index is None:
        z_index = (len(z) + 1) // 2
    if not (
        isinstance(source_index, (int, np.integer))
        and isinstance(z_index, (int, np.integer))
        and 1 <= source_index <= len(rays)
        and 1 <= z_index <= len(z)
    ):
        raise ValueError("光源点或深度编号越界，编号从 1 开始")
    sx, sy, weight, *incident = rays[source_index - 1]
    coord = np.ravel(data["mask_axis"])
    mask = data["mask"]
    if "line_orders" in data or "hole_orders" in data or "uniform_orders" in data:
        return _order_fields(data, source_index, z_index, weight, z)
    illumination_phase = sx * coord[None, :] + sy * coord[:, None]
    spectrum = np.fft.fftshift(fft2(mask * np.exp(2j * np.pi * illumination_phase)))
    # Work in the saved, column-major pupil order (including single-ray pupils).
    col, row = np.nonzero(data["aperture"].T)
    idx = row, col
    obj = data["jones_obj"].reshape(3, 3, -1)
    img = data["jones_img"].reshape(3, 3, -1)
    amplitude = spectrum[idx] * np.sqrt(weight) * data["pupil"][idx]
    field = np.einsum("jif,j->if", obj, incident) * amplitude
    mode = np.asarray(data.get("ez_mode", "A")).item()
    if "jones_ill" not in data and mode == "B":  # Legacy full SPK matrices.
        img = img.copy()
        img[:, 2, :] = 0
    projected = np.einsum("ijf,jf->if", img, field)
    fx, fy = np.reshape(data["pupil_rays"], (-1, 2)).T
    phi = np.arctan2(fy, fx)
    c, sn = np.cos(phi), np.sin(phi)
    px, py = field[:2]
    sp = np.array([-sn * px + c * py, -c * px - sn * py])
    scalar = data.get("imaging") == "scalar"
    transfer = _film_transfer(
        *(data[key][idx] for key in ("theta", "kz", "ts", "tp", "rs", "rp")),
        z[z_index - 1 : z_index],
        z[0] + z[-1],
        None if scalar else phi,
    )
    if scalar:
        sp = projected[:2]
        xyz = projected * transfer[0]
    else:
        xyz = np.einsum("cpf,pf->cf", transfer[0], sp)

    def spatial(values):
        grid = np.zeros((*mask.shape, 3), complex)
        grid[idx] = values.T
        return ifft2(np.fft.ifftshift(grid, axes=(0, 1)), axes=(0, 1))

    return {
        "source_index": source_index,
        "z_index": z_index,
        "z_nm": z[z_index - 1],
        "weight": weight,
        "spectrum": spectrum,
        "sp": sp.T,
        "air": spatial(projected),
        "bulk": spatial(xyz),
    }
