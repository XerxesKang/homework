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
from scipy.io import savemat

if __package__:
    from .optics import (
        FULL,
        Settings,
        fringe_modes,
        make_mask,
        read_matrix,
        source_fields,
    )
    from .process import simulate

HTML = Path(__file__).with_name("ui.html").read_text(encoding="utf-8")


def archive(file, p, result):
    np.savez(file, settings=json.dumps(asdict(p)), **result)


def matlab_archive(file, p, data):
    """MATLAB volume order (y,x,z) and Jones array order (2,2,ray)."""
    result = {}
    for key, value in data.items():
        if key == "jones":
            # The Python source order is row-major, MATLAB find is column-major.
            row, col = np.nonzero(data["source"])
            value = value[np.lexsort((row, col))]
        result[key] = np.moveaxis(value, 0, -1) if value.ndim == 3 else value
    result["settings_json"] = json.dumps(asdict(p))
    savemat(file, {"data": result}, appendmat=False)


def arrows(data):
    y, x = np.nonzero(data["source"])
    x, y = x[:: max(1, len(x) // 180)], y[:: max(1, len(y) // 180)]
    return np.column_stack((x, y, data["jx"][y, x], data["jy"][y, x])).tolist()


def preview(p):
    data, *_ = source_fields(p)
    _, mask = make_mask(p)

    def small(a):
        if len(a) <= 192:
            return a.tolist()
        # Keep isolated source points and thin lines visible at thumbnail size.
        idx = np.arange(192) * len(a) // 192
        return np.maximum.reduceat(
            np.maximum.reduceat(a, idx, axis=0), idx, axis=1
        ).tolist()

    return {
        "source": small(data["source"]),
        "mask": small(mask),
        "arrows": arrows(data),
        "ns": len(data["source"]),
        "count": int(np.count_nonzero(data["source"])),
    }


def parse_settings(obj):
    for key in ("source_data", "mask_data", "wave_data", "films", "rectangles"):
        if isinstance(obj.get(key), str):
            obj[key] = read_matrix(obj[key]) if obj[key].strip() else ()
    p = Settings(**obj)
    p.validate()
    return p


class Experiment:
    def __init__(self, p):
        self.initial = p
        self.lock = threading.Lock()
        self.result = None
        self.status = {"state": "idle"}

    def start(self, p):
        p.validate()
        with self.lock:
            if self.status["state"] == "running":
                raise ValueError("已有计算在进行")
            self.status = {"state": "running", "stage": "准备", "fraction": 0}
        threading.Thread(target=self.compute, args=(p,), daemon=True).start()

    def compute(self, p):
        start = time.perf_counter()

        def progress(stage, i, n):
            f = 0.72 * i / n if i else (0.77 if stage.startswith("曝光") else 0.86)
            self.status = {"state": "running", "stage": stage, "fraction": f}

        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                data = simulate(p, progress, previous=self.result)
            self.result = (p, data)
            self.status = {
                "state": "done",
                "elapsed": round(time.perf_counter() - start, 3),
                "sources": int(np.count_nonzero(data["source"])),
                "arrows": arrows(data),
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
                            "seconds",
                            "full_development",
                        )
                    },
                    "Ns": len(data["source"]),
                },
                "height": float(data["height"].max()),
            }
        except Exception as exc:  # noqa: BLE001 - surface worker failures in the GUI
            self.status = {"state": "error", "message": str(exc)}


def view(p, data, key, depth, column, row):
    """XY followed by XZ and YZ, or the X and Y profiles of a 2D stage."""
    if key == "jones":
        raise ValueError("请选择光源 X、Y 或 Z 分量")
    values = np.angle(data["pupil"]) if key == "pupil_angle" else data[key]
    if values.ndim == 3:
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
    return np.concatenate([v.ravel() for v in planes]).astype("<f4")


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
                    url.path not in ("/run", "/preview")
                    or not 0 < size <= 16 * 1024**2
                    or self.headers.get_content_type() != "application/json"
                ):
                    return self.reply(
                        {"message": "请提交不超过 16 MiB 的参数及矩阵"}, 400
                    )
                p = parse_settings(json.loads(self.rfile.read(size)))
                if url.path == "/preview":
                    return self.reply(preview(p))
                exp.start(p)
                return self.reply({"ok": True})
            if url.path == "/":
                return self.send_bytes(HTML.encode(), "text/html; charset=utf-8")
            if url.path == "/defaults":
                return self.reply(
                    {
                        "initial": asdict(exp.initial),
                        "modes": fringe_modes(),
                        "preview": asdict(Settings()),
                        "full": asdict(FULL),
                    }
                )
            if url.path == "/status":
                return self.reply(exp.status)
            if exp.result is None:
                return self.reply({"message": "请先运行模拟"}, 409)
            p, data = exp.result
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
            if url.path in ("/data.npz", "/data.mat"):
                fmt = url.path.split(".")[-1]
                with tempfile.TemporaryFile() as f:
                    (archive if fmt == "npz" else matlab_archive)(f, p, data)
                    self.send_response(200)
                    self.send_header("Content-Type", "application/octet-stream")
                    self.send_header(
                        "Content-Disposition", f'attachment; filename="litho.{fmt}"'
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

    def do_GET(self):
        self.dispatch()

    def do_POST(self):
        self.dispatch(True)


def main():
    parser = argparse.ArgumentParser(description="计算光刻 · 本地工作台")
    parser.add_argument("--full", action="store_true", help="使用 All.m 的采样参数")
    parser.add_argument(
        "--output", type=Path, help="直接计算并保存 NPZ 或 MAT，跳过界面"
    )
    parser.add_argument("--until", type=float, help="仅计算到指定显影时间（秒）")
    parser.add_argument("--no-browser", action="store_true", help="只启动本地服务器")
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
        with args.output.open("wb") as f:
            (matlab_archive if args.output.suffix.lower() == ".mat" else archive)(
                f, p, result
            )
        print("已保存", args.output)
        return
    with ThreadingHTTPServer(("127.0.0.1", args.port), Handler) as server:
        server.experiment = Experiment(p)
        url = f"http://127.0.0.1:{server.server_port}/"
        print("本地工作台", url, "· Ctrl+C 退出", flush=True)
        if not args.no_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
