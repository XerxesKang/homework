"""Local GUI and command-line entry point."""

import argparse
import json
import shutil
import tempfile
import threading
import time
import webbrowser
from dataclasses import asdict, replace
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import numpy as np

if __package__:
    from .export import (
        archive,
        export_mat,
        export_text,
        export_zip,
        matlab_archive,
        view,
    )
    from .optics import (
        FULL,
        Settings,
        fringe_modes,
        make_mask,
        normalized_centers,
        objective,
        optical_changes,
        read_matrix,
        source_fields,
    )
    from .process import cursor_profiles, simulate, update_plan

HTML = Path(__file__).with_name("ui.html").read_text(encoding="utf-8")


def arrows(data):
    if data.get("imaging") == "scalar" or data.get("polarization") == "unpolarized":
        return []
    y, x = np.nonzero(data["source"])
    x, y = x[:: max(1, len(x) // 180)], y[:: max(1, len(y) // 180)]
    return np.column_stack((x, y, data["jx"][y, x], data["jy"][y, x])).tolist()


def preview(p, previous=None):
    old, cached = previous or (None, {})
    out = cached.copy()

    def small(a):
        if len(a) <= 192:
            return a.tolist()
        # Keep isolated source points and thin lines visible at thumbnail size.
        idx = np.arange(192) * len(a) // 192
        return np.maximum.reduceat(
            np.maximum.reduceat(a, idx, axis=0), idx, axis=1
        ).tolist()

    plan = optical_changes(old, p)
    if plan["source"]:
        data, *_ = source_fields(p)
        out.update(
            source=small(data["source"]),
            arrows=arrows(data),
            ns=len(data["source"]),
            count=int(np.count_nonzero(data["source"])),
        )
    if plan["mask"]:
        out["mask"] = small(make_mask(p)[1])
    if plan["objective"]:
        u, v = np.meshgrid(*([normalized_centers(101)] * 2))
        disk = np.hypot(u, v) <= 1
        fc = p.NA / p.wavelength
        _, _, _, fringe, imported, focus, amplitude = objective(
            p, u[disk] * fc, v[disk] * fc
        )
        wave = fringe + imported + focus

        def pupil_map(values):
            image = np.zeros_like(u)
            image[disk] = values
            return image.tolist()

        out.update(
            wave=pupil_map(wave),
            wave_range=[float(wave.min()), float(wave.max())],
            amplitude=pupil_map(amplitude),
        )
    slices = max(2, int(np.ceil(p.films[p.m - 1][2] / p.dz)))
    # Include the nominal aerial image. Workspace is additional.
    volume_mib = p.N**2 * (49 * slices + 8) / 1024**2
    if p.bulk_data:
        slices = len(p.bulk_data)
        volume_mib = (p.N * (41 * slices) + 8 * p.N**2) / 1024**2
    out.update(slices=slices, volume_mib=volume_mib, films=p.films, target=p.m)
    return out


def parse_settings(obj):
    for key in ("bulk_data", "source_data", "mask_data", "wave_data", "films", "rectangles"):
        if isinstance(obj.get(key), str):
            obj[key] = read_matrix(obj[key]) if obj[key].strip() else ()
    p = Settings(**obj)
    p.validate()
    return p


def parameter_file(obj):
    """Validate a complete portable snapshot before touching GUI controls."""
    if not isinstance(obj, dict) or obj.get("schema") != "LithoLab/settings/1":
        raise ValueError("请选择 LithoLab 参数 JSON 文件")
    values = obj.get("parameters")
    if isinstance(values, dict):
        values = {"open_frame": True, "import_stage": "bulk", "bulk_data": [], "bulk_xz": False, "relative_rc": False, "bulk_target": 0, "sigma_grid": False, "cd_low_pct": 5, "cd_high_pct": 15, "angle_pct": 10, **values}
        values.pop("latent_half_step", None)
    if not isinstance(values, dict) or values.keys() != vars(Settings()).keys():
        raise ValueError("参数字段缺失或不兼容")
    options = obj.get("matlab", {"dense": False, "use_mex": True})
    if (
        not isinstance(options, dict)
        or set(options) != {"dense", "use_mex"}
        or not all(isinstance(v, bool) for v in options.values())
    ):
        raise ValueError("MATLAB 求解选项无效")
    p = parse_settings(values.copy())
    for key in ("source_data", "mask_data", "wave_data", "rectangles"):
        a = np.asarray(getattr(p, key))
        if not a.size:
            if (
                (key == "source_data" and p.source_type == "txt")
                or (key == "mask_data" and p.mask_type == "txt")
                or (key == "rectangles" and p.mask_type == "custom")
            ):
                raise ValueError(f"请提供 {key}")
            continue
        if (
            a.ndim != 2
            or (key in ("source_data", "wave_data") and a.shape[0] != a.shape[1])
            or (key == "rectangles" and a.shape[1] != 5)
            or not np.isfinite(a).all()
        ):
            raise ValueError(f"{key} 尺寸或数值无效")
        if key == "source_data" and (a.min() < 0 or a.max() == 0):
            raise ValueError("无效光源权重")
        if key == "mask_data" and (a.min() < 0 or a.max() > 1):
            raise ValueError("掩膜振幅须在 0–1 之间")
    return {"schema": obj["schema"], "parameters": asdict(p), "matlab": options}


class Experiment:
    def __init__(self, p):
        self.initial = replace(p, full_development=False)
        self.cancel = threading.Event()
        self.lock = threading.Lock()
        self.result = None
        self.preview_cache = None
        self.status = {"state": "idle"}

    def start(self, p, force=False):
        p.validate()
        with self.lock:
            if self.status["state"] == "running":
                raise ValueError("已有计算在进行")
            self.cancel.clear()
            self.status = {"state": "running", "stage": "准备", "fraction": 0}
        threading.Thread(target=self.compute, args=(p, force), daemon=True).start()

    def stop(self):
        with self.lock:
            if self.status["state"] == "running":
                self.cancel.set()

    def compute(self, p, force=False):
        start = time.perf_counter()

        def progress(stage, i, n):
            if self.cancel.is_set():
                raise InterruptedError
            f = 0.72 * i / n if i else (0.77 if stage.startswith("曝光") else 0.86)
            self.status = {"state": "running", "stage": stage, "fraction": f}

        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                previous = None if force else self.result
                data = simulate(p, progress, previous=previous)
                changes = [
                    k
                    for k in vars(p)
                    if previous and getattr(p, k) != getattr(previous[0], k)
                ]
                plan = update_plan(previous[0] if previous else None, p)
                names = {
                    "source": "光源",
                    "mask": "掩膜",
                    "objective": "物镜",
                    "films": "膜系",
                    "air": "空间像",
                    "bulk": "胶内光强",
                    "latent": "曝光",
                    "peb": "烘烤",
                    "rate": "速率",
                    "arrival": "到达时间",
                    "height": "胶厚",
                    "profile": "轮廓测量",
                }
                stages = [names[k] for k in plan if plan[k]]
                if not stages and changes:
                    stages = ["仅保存未启用参数"]
            status = {
                "state": "done",
                "clear_intensity": data.get("clear_intensity") if p.open_frame else None,
                "raw_bulk_peak": data.get("raw_bulk_peak"),
                "bulk_factor": data.get("bulk_factor"),
                "changes": changes,
                "stages": stages,
                "elapsed": round(time.perf_counter() - start, 3),
                "import_stage": p.import_stage if p.bulk_data else "",
                "import_peak": float(np.max(p.bulk_data)) if p.bulk_data else None,
                "section": ("XZ" if p.bulk_xz else "YZ") if p.bulk_data else "",
                "sources": 0 if p.bulk_data else int(np.count_nonzero(data["source"])),
                "arrows": [] if p.bulk_data else arrows(data),
                "reached": int(
                    data["arrival"].size - np.count_nonzero(data["remaining"])
                ),
                "z": data["z"].tolist(),
                "settings": {
                    **{
                        k: getattr(p, k)
                        for k in (
                            "N",
                            "NA",
                            "dx",
                            "wavelength",
                            "mag",
                            "bulk_target",
                            "relative_rc",
                            "imaging",
                            "polarization",
                            "ez_mode",
                            "defocus",
                            "cd_low_pct",
                            "cd_high_pct",
                            "angle_pct",
                            "seconds",
                            "full_development",
                        )
                    },
                    "Ns": 0 if p.bulk_data else len(data["source"]),
                    "source_step": (
                        float(data["source_axis"][1] - data["source_axis"][0])
                        if not p.bulk_data and len(data["source_axis"]) > 1 else 0.0
                    ),
                },
                "height": float(data["height"].max()),
            }
        except Exception as exc:  # noqa: BLE001 - surface worker failures in the GUI
            status = {"state": "error", "message": str(exc)}
        with self.lock:
            if self.cancel.is_set():
                status = {"state": "cancelled"}
            elif status["state"] == "done":
                self.result = (p, data)
            self.status = status


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def send_bytes(self, body, content_type="application/json", status=200):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.end_headers()
        self.wfile.write(body)

    def reply(self, obj, status=200):
        self.send_bytes(
            json.dumps(obj, ensure_ascii=False, allow_nan=False).encode(), status=status
        )

    def dispatch(self, post=False):
        if self.headers.get("Host") not in {
            f"{name}:{self.server.server_port}" for name in ("127.0.0.1", "localhost")
        }:
            return self.send_error(403)
        exp = self.server.experiment
        url = urlsplit(self.path)
        try:
            if post:
                size = int(self.headers.get("Content-Length", "0"))
                if (
                    url.path
                    not in ("/run", "/update", "/preview", "/stop", "/settings")
                    or not 0 < size <= 512 * 1024**2
                    or self.headers.get_content_type() != "application/json"
                ):
                    return self.reply(
                        {"message": "请提交不超过 512 MiB 的参数及矩阵"}, 400
                    )
                body = self.rfile.read(size)
                if url.path == "/stop":
                    exp.stop()
                    return self.reply({"ok": True})
                if url.path == "/settings":
                    return self.reply(parameter_file(json.loads(body)))
                p = parse_settings(json.loads(body))
                if url.path == "/preview":
                    maps = preview(p, exp.preview_cache)
                    exp.preview_cache = (p, maps)
                    return self.reply(maps)
                exp.start(p, force=url.path == "/run")
                return self.reply({"ok": True})
            if url.path == "/":
                return self.send_bytes(HTML.encode(), "text/html; charset=utf-8")
            if url.path == "/defaults":
                return self.reply(
                    {
                        "initial": asdict(exp.initial),
                        "modes": fringe_modes(),
                        "preview": asdict(replace(Settings(), full_development=False)),
                        "full": asdict(replace(FULL, full_development=False)),
                    }
                )
            if url.path == "/status":
                return self.reply(exp.status)
            if exp.result is None:
                return self.reply({"message": "请先运行模拟"}, 409)
            p, data = exp.result
            if url.path == "/profile":
                q = parse_qs(url.query)
                return self.reply(
                    cursor_profiles(data, int(q["x"][0]), int(q["y"][0]), p)
                )
            if url.path == "/view":
                query = parse_qs(url.query)
                buf = view(
                    p,
                    data,
                    query["key"][0],
                    int(query["z"][0]),
                    int(query["x"][0]),
                    int(query["y"][0]),
                )
                return self.send_bytes(buf.tobytes(), "application/octet-stream")
            if url.path in ("/data.npz", "/data.mat", "/views.txt", "/views.zip"):
                fmt = url.path.split(".")[-1]
                with tempfile.TemporaryFile() as f:
                    if fmt in ("txt", "zip"):
                        q = parse_qs(url.query)
                        filename = export_text(
                            f,
                            p,
                            data,
                            q["key"][0],
                            int(q["z"][0]),
                            int(q["x"][0]),
                            int(q["y"][0]),
                            "all" if fmt == "zip" else q["part"][0],
                        )
                    else:
                        (archive if fmt == "npz" else matlab_archive)(f, p, data)
                        filename = f"litho.{fmt}"
                    self.send_response(200)
                    mime = (
                        "application/zip"
                        if filename.endswith(".zip")
                        else "application/octet-stream"
                    )
                    self.send_header("Content-Type", mime)
                    self.send_header("Cache-Control", "no-store")
                    self.send_header(
                        "Content-Disposition", f'attachment; filename="{filename}"'
                    )
                    self.send_header("Content-Length", str(f.tell()))
                    self.end_headers()
                    f.seek(0)
                    shutil.copyfileobj(f, self.wfile)
                return
            self.send_error(404)
        except (ValueError, KeyError, TypeError, IndexError, OverflowError) as exc:
            return self.reply({"message": str(exc)}, 400)
        except (ConnectionResetError, BrokenPipeError):
            return
        except OSError as exc:
            return self.reply(
                {"message": f"读写失败，请检查可用磁盘空间和权限 · {exc}"}, 500
            )

    def do_GET(self):
        self.dispatch()

    def do_POST(self):
        self.dispatch(True)


def run_desktop(server, url):
    """Run Qt on the main thread and scope the loopback server to the window."""
    try:
        from PySide6.QtCore import QUrl
        from PySide6.QtWebEngineWidgets import QWebEngineView
        from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox
    except ImportError as exc:
        raise SystemExit(
            f"无法加载桌面组件 ({exc})，请安装 PySide6 或运行 "
            'uv run --with "PySide6>=6.7,<7" litho.py --desktop'
        ) from exc

    app = QApplication(["LithoLab"])
    app.setApplicationName("Litho Lab")
    window = QWebEngineView()
    window.setWindowTitle("Litho Lab · 计算光刻")
    window.resize(1360, 890)

    def save_download(request):
        name = Path(request.suggestedFileName()).name
        path, _ = QFileDialog.getSaveFileName(window, "保存仿真结果", name)
        if not path:
            request.cancel()
            return
        target = Path(path)
        request.setDownloadDirectory(str(target.parent))
        request.setDownloadFileName(target.name)

        def report_error(state):
            if state == request.DownloadState.DownloadInterrupted:
                QMessageBox.warning(window, "导出失败", request.interruptReasonString())

        request.stateChanged.connect(report_error)
        request.accept()

    window.page().profile().downloadRequested.connect(save_download)
    worker = threading.Thread(target=server.serve_forever, daemon=True)
    worker.start()
    try:
        window.load(QUrl(url))
        window.show()
        app.exec()
    finally:
        server.experiment.stop()
        server.shutdown()
        worker.join()


def main():
    parser = argparse.ArgumentParser(description="计算光刻 · 本地工作台")
    parser.add_argument("--full", action="store_true", help="使用 All.m 的采样参数")
    parser.add_argument(
        "--output", type=Path, help="直接计算并保存 ZIP、NPZ 或 MAT，跳过界面"
    )
    parser.add_argument("--until", type=float, help="仅计算到指定显影时间（秒）")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--desktop", action="store_true", help="使用独立桌面窗口")
    mode.add_argument("--no-browser", action="store_true", help="只启动本地服务器")
    parser.add_argument("--port", type=int, default=0)
    args = parser.parse_args()
    p = FULL if args.full else Settings()
    if args.until is not None:
        p = replace(p, full_development=False, seconds=args.until)
    if args.output:

        def report(stage, i, n):
            if i % 20 == 0 or i == n:
                print(stage, i, "/", n, flush=True)

        result = simulate(p, report)
        if args.output.suffix.lower() == ".zip":
            export_zip(args.output, p, result)
        elif args.output.suffix.lower() == ".mat":
            export_mat(args.output, p, result)
        else:
            with args.output.open("wb") as f:
                archive(f, p, result)
        print("已保存", args.output)
        return
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        server.experiment = Experiment(p)
        url = f"http://127.0.0.1:{server.server_port}/"
        if args.desktop:
            return run_desktop(server, url)
        print("本地工作台", url, "· Ctrl+C 退出", flush=True)
        if not args.no_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
