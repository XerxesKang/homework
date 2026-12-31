"""Numerical archives, portable run bundles and GUI planes."""

import json
import shutil
import tempfile
import zipfile
from dataclasses import asdict
from pathlib import Path

import numpy as np
from scipy.io import savemat

if __package__:
    from .optics import fringe_modes, ray_fields
    from .process import cursor_profiles, development_rate


def archive(file, p, result):
    np.savez(file, settings=json.dumps(asdict(p)), **result)


def matlab_archive(file, p, data):
    """MATLAB volume order (y,x,z) and Jones array order (2,2,ray)."""
    result = {}
    for key, value in data.items():
        value = np.asarray(value)
        if key == "jones":
            # The Python source order is row-major, MATLAB find is column-major.
            row, col = np.nonzero(data["source"])
            modes = len(value) // len(row)
            order = np.lexsort((row, col))
            value = value[(order[:, None] * modes + np.arange(modes)).ravel()]
        if value.ndim == 3 and key not in ("jones_ill", "jones_obj", "jones_img"):
            value = np.moveaxis(value, 0, -1)
        result[key] = value
    result["params"] = asdict(p)
    result["settings_json"] = json.dumps(result["params"])
    savemat(file, {"data": result}, appendmat=False)


def _write_file(path, suffix, writer):
    path = Path(path).expanduser()
    if not path.suffix:
        path = path.with_suffix(suffix)
    if path.suffix.lower() != suffix:
        raise ValueError(f"请指定 {suffix} 文件")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        tmp = Path(f.name)
    try:
        with tmp.open("wb") as out:
            writer(out)
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)
    return path.absolute()


def export_mat(path, p, data):
    """Write an existing simulation to a MAT file, creating its parent folders."""
    return _write_file(path, ".mat", lambda f: matlab_archive(f, p, data))


def planes_for(p, data, key, depth, column, row):
    """XY followed by XZ and YZ, or the X and Y profiles of a 2D stage."""
    if key not in VIEW_KEYS:
        raise ValueError("无效显示量")
    values = np.angle(data["pupil"]) if key == "pupil_angle" else data[key]
    if values.ndim == 3:
        if p.bulk_data:
            values = np.broadcast_to(values, (len(values), p.N, p.N))
        planes = (values[depth], values[:, row, :], values[:, :, column])
    elif values.ndim == 2:
        if key not in ("source", "jx", "jy", "jz", "mask", "air", "height"):
            radius = int(np.floor(p.N * p.dx * p.NA / p.wavelength))
            area = slice(p.N // 2 - radius, p.N // 2 + radius + 1)
            values = values[area, area]
        if key == "theta":
            values = np.rad2deg(values.real)
        elif np.iscomplexobj(values):
            values = np.abs(values)
        planes = (values, values[row, :], values[:, column])
    else:
        raise ValueError("无效视图")
    return planes


def view(p, data, key, depth, column, row):
    planes = planes_for(p, data, key, depth, column, row)
    return np.concatenate([v.ravel() for v in planes]).astype("<f4")


SOURCE_KEYS = ("source", "jx", "jy", "jz")
PUPIL_KEYS = (
    "pupil",
    "pupil_angle",
    "wavefront",
    "jones_zx",
    "ts",
    "tp",
    "rs",
    "rp",
    "theta",
    "alpha",
    "phase",
)
VIEW_KEYS = (
    SOURCE_KEYS
    + PUPIL_KEYS
    + (
        "mask",
        "air",
        "air3d",
        "bulk",
        "latent",
        "peb",
        "rate",
        "arrival",
        "remaining",
        "height",
    )
)
UNITS = {
    "pupil_angle": "rad",
    "wavefront": "waves",
    "theta": "deg",
    "alpha": "1/nm",
    "air": "relative",
    "air3d": "relative",
    "bulk": "relative",
    "rate": "nm/s",
    "arrival": "s",
    "height": "nm",
}


def text_views(p, data, key, depth, column, row):
    if key not in VIEW_KEYS or not 0 <= depth < len(data["z"]):
        raise ValueError("无效视图或深度")
    coord, unit = data["x"], "nm"
    if key in SOURCE_KEYS:
        coord, unit = data["source_axis"], "sigma"
    elif key in PUPIL_KEYS:
        radius = int(np.floor(p.N * p.dx * p.NA / p.wavelength))
        coord, unit = np.arange(-radius, radius + 1) * 1000 / (p.N * p.dx), "1/um"
    elif key == "mask":
        coord = coord / p.mag
    if column is None:
        column = row = int(np.argmin(abs(coord)))
    if not (0 <= column < len(coord) and 0 <= row < len(coord)):
        raise ValueError("截面超出网格")
    planes = planes_for(p, data, key, depth, column, row)
    names = ("XY", "XZ", "YZ") if planes[1].ndim == 2 else ("XY", "X", "Y")
    step = coord[1] - coord[0] if len(coord) > 1 else 0
    z = data["z"]
    for name, values in zip(names, planes):
        header = (
            f"{key} {name} value_unit={UNITS.get(key, '1')} "
            f"xy_unit={unit} xy_start={coord[0]:.17g} xy_step={step:.17g} "
            f"x={coord[column]:.17g} y={coord[row]:.17g}"
        )
        if names[1] == "XZ":
            header += (
                f" z_nm={z[depth]:.17g} z_start_nm={z[0]:.17g} dz_nm={z[1] - z[0]:.17g}"
            )
        yield name, header, np.atleast_2d(values)


def export_text(file, p, data, key, depth, column, row, part):
    if key not in VIEW_KEYS:
        raise ValueError("无效显示量")
    if part == "all":
        # Validate indices before creating any large temporary files.
        next(text_views(p, data, key, depth, column, row))
        with zipfile.ZipFile(
            file, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=1
        ) as archive_file:
            _write_supplements(archive_file, p, data, key, depth, column, row)
            # scipy patches MAT element lengths by seeking, unlike a ZIP stream.
            with tempfile.TemporaryFile() as mat:
                matlab_archive(mat, p, data)
                mat.seek(0)
                with archive_file.open("data.mat", "w", force_zip64=True) as out:
                    shutil.copyfileobj(mat, out)
            for metric in VIEW_KEYS:
                if p.bulk_data and metric not in data:
                    continue
                same = (metric in SOURCE_KEYS) == (key in SOURCE_KEYS) and (
                    metric in PUPIL_KEYS
                ) == (key in PUPIL_KEYS)
                for name, header, values in text_views(
                    p, data, metric, depth, column if same else None, row
                ):
                    with archive_file.open(f"{metric}_{name}.txt", "w") as out:
                        np.savetxt(out, values, fmt="%.17g", header=header)
        return "litho_views.zip"
    for name, header, values in text_views(p, data, key, depth, column, row):
        if name == part:
            np.savetxt(file, values, fmt="%.17g", header=header)
            return f"{key}_{name}.txt"
    raise ValueError("无效截面")


def export_zip(path, p, data, key="bulk", indices=None):
    """Save a run bundle. Optional (x,y,z) view indices are one-based, like MATLAB."""
    if p.bulk_data and key == "bulk" and key not in data:
        key = p.import_stage
    if indices is None:
        # The default image cursor is the sample nearest the optical axis.
        plane, *_ = planes_for(p, data, key, 0, 0, 0)
        mid = len(plane) // 2 + 1
        indices = (mid, mid, (len(data["z"]) + 1) // 2)
    x, y, z = indices
    return _write_file(
        path, ".zip", lambda f: export_text(f, p, data, key, z - 1, x - 1, y - 1, "all")
    )


def _depth_summary(data):
    """Preserve the distinction between unseen voxels and later arrival times."""
    for i, depth in enumerate(data["z"]):
        light = data["bulk"][i] if "bulk" in data else np.array(np.nan)
        times = data["arrival"][i]
        known = times[np.isfinite(times)]
        yield (
            depth,
            light.min(),
            light.mean(),
            light.max(),
            data["latent"][i].mean() if "latent" in data else np.nan,
            data["peb"][i].mean() if "peb" in data else np.nan,
            data["rate"][i].mean(),
            known.size / times.size,
            known.mean() if known.size else np.nan,
            data["remaining"][i].mean(),
        )


def _write_supplements(bundle, p, data, key, depth, column, row):
    if p.bulk_data:
        fields = {"source_index": None, "z_nm": data["z"][depth]}
    else:
        fields = ray_fields(data, z_index=depth + 1)
        with tempfile.TemporaryFile() as tmp:
            savemat(tmp, {"fields": fields}, appendmat=False)
            tmp.seek(0)
            with bundle.open("fields.mat", "w") as out:
                shutil.copyfileobj(tmp, out)

    rays = data.get("source_rays", ())
    # Small, readable run settings. Full matrices retain their shape in data.params.
    controls = {k: v for k, v in vars(p).items() if not isinstance(v, tuple)}
    manifest = {
        "schema": "LithoLab/2",
        "producer": "Python",
        "parameters": controls,
        "units": {
            "length": "nm",
            "frequency": "1/nm",
            "wavefront": "waves",
            "theta": "rad",
            "kz": "rad/nm",
            "alpha": "1/nm",
            "rate": "nm/s",
            "arrival": "s",
            "intensity": "relative",
        },
        "solver": data["solver"],
        "elapsed_s": data["elapsed"],
        "model": p.model,
        "full_development": p.full_development,
        "seconds": p.seconds,
        "unknown_arrival": "Inf",
        "grid_yxz": [*data["rate"].shape[1:], len(data["z"])],
        "dx_nm": p.dx,
        "dz_nm": data["z"][1] - data["z"][0],
        "wavelength_nm": p.wavelength,
        "target_layer": p.m,
        "fft_size": data.get("fft_size", 0),
        "source_points": int(np.count_nonzero(data.get("source", ()))),
        "source_modes": len(rays),
        "pupil_points": len(data.get("pupil_rays", ())),
        "index_base": 1,
        "view": key,
        "cursor_xyz": [int(column) + 1, int(row) + 1, int(depth) + 1],
        "source_index": fields["source_index"],
        "z_nm": fields["z_nm"],
        "volume_axes": "y,x,z",
        "field_axes": "y,x,component",
        "layer_axes": "pupil_ray,medium",
        "ray_order": "column-major",
        "field_weight": "sqrt(weight) included",
        "settings": "data.mat/data.params",
    }
    if p.bulk_data:
        manifest["imported_stage"] = p.import_stage
        manifest["imported_section"] = "XZ" if p.bulk_xz else "YZ"
        for name in ("source_index", "field_axes", "layer_axes", "ray_order", "field_weight"):
            del manifest[name]
    bundle.writestr("manifest.json", json.dumps(manifest, indent=2, allow_nan=False))

    def csv(name, header, a):
        with bundle.open(name + ".csv", "w") as out:
            np.savetxt(out, a, header=header, comments="", delimiter=",", fmt="%.17g")

    if key in SOURCE_KEYS or key in PUPIL_KEYS:
        column = row = p.N // 2
    for axis, fit in zip("xy", cursor_profiles(data, column, row, p)):
        if fit:
            csv(
                "profile_" + axis,
                "height_nm,left_nm,right_nm,tangent_left_nm,tangent_right_nm,cd_nm,left_deg,right_deg,ridge,mean_cd_nm,angle_height_nm",
                np.column_stack(
                    (
                        fit["levels"],
                        fit["walls"],
                        fit["tangent"],
                        fit["cd"],
                        np.tile(
                            [
                                *fit["angles"],
                                int(fit["ridge"]),
                                fit["mean_cd"],
                                fit["angle_height"],
                            ],
                            (len(fit["cd"]), 1),
                        ),
                    )
                ),
            )
    if not p.bulk_data:
        csv(
            "sources",
            "index,fx_nm_inv,fy_nm_inv,weight,Ex,Ey,Ez",
            np.column_stack((np.arange(1, len(rays) + 1), rays)),
        )
    csv(
        "films",
        "layer,n,kappa,thickness_nm",
        np.column_stack((np.arange(1, len(p.films) + 1), p.films)),
    )
    csv(
        "zernike",
        "fringe,n,m,waves",
        np.column_stack((np.arange(1, 38), fringe_modes(), p.zernike)),
    )
    m = np.linspace(0, 1, 1001)
    if not p.bulk_data or p.import_stage != "rate":
        csv("rate_curve", "m,rate_nm_s", np.column_stack((m, development_rate(m, p))))
    csv(
        "depth",
        "z_nm,bulk_min,bulk_mean,bulk_max,latent_mean,peb_mean,"
        "rate_mean_nm_s,arrival_finite_fraction,arrival_finite_mean_s,remaining_fraction",
        list(_depth_summary(data)),
    )
