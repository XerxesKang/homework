"""Local GUI and command-line entry point."""

import argparse
import json
import shutil
import tempfile
import threading
import time
import webbrowser
from dataclasses import asdict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlsplit

import numpy as np

if __package__:
    from .optics import FULL, Settings
    from .process import simulate

HTML = Path(__file__).with_name("ui.html").read_text(encoding="utf-8")


def archive(file, p, result):
    np.savez(file, settings=json.dumps(asdict(p)), **result)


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
            f = 0.72 * i / n if i else (0.8 if stage == "曝光与烘烤" else 0.85)
            self.status = {"state": "running", "stage": stage, "fraction": f}

        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                data = simulate(p, progress, previous=self.result)
            self.result = (p, data)
            self.status = {
                "state": "done",
                "elapsed": round(time.perf_counter() - start, 3),
                "sources": int(data["source"].sum()),
                "z": data["z"].tolist(),
                "settings": asdict(p),
                "height": float(data["height"].max()),
            }
        except Exception as exc:  # noqa: BLE001 - surface worker failures in the GUI
            self.status = {"state": "error", "message": str(exc)}


def view(p, data, key, depth, column):
    """A plan view and either a y-z section or the selected column."""
    values = np.angle(data["pupil"]) if key == "pupil_angle" else data[key]
    if values.ndim not in (2, 3):
        raise ValueError("无效视图")
    volume = values.ndim == 3
    if volume:
        plane = values[depth]
        section = values[:, :, column]
    else:
        if key not in ("source", "mask", "air", "height"):
            radius = int(np.floor(p.N * p.dx * p.NA / p.wavelength))
            area = slice(p.N // 2 - radius, p.N // 2 + radius + 1)
            values = values[area, area]
        plane = values
        if key == "theta":
            plane = np.rad2deg(plane.real)
        elif np.iscomplexobj(plane):
            plane = np.abs(plane)
        section = plane[:, min(column, len(plane) - 1)][None, :]
    return np.concatenate((plane.ravel(), section.ravel())).astype("<f4")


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
                    url.path != "/run"
                    or not 0 < size < 16384
                    or self.headers.get_content_type() != "application/json"
                ):
                    return self.send_error(400)
                exp.start(Settings(**json.loads(self.rfile.read(size))))
                return self.reply({"ok": True})
            if url.path == "/":
                return self.send_bytes(HTML.encode(), "text/html; charset=utf-8")
            if url.path == "/defaults":
                return self.reply(
                    {
                        "initial": asdict(exp.initial),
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
                    p, data, query["key"][0], int(query["z"][0]), int(query["x"][0])
                )
                return self.send_bytes(buf.tobytes(), "application/octet-stream")
            if url.path == "/data.npz":
                with tempfile.TemporaryFile() as f:
                    archive(f, p, data)
                    self.send_response(200)
                    self.send_header("Content-Type", "application/octet-stream")
                    self.send_header(
                        "Content-Disposition", 'attachment; filename="litho.npz"'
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
    parser.add_argument("--output", type=Path, help="直接计算并保存 NPZ，跳过界面")
    parser.add_argument("--no-browser", action="store_true", help="只启动本地服务器")
    parser.add_argument("--port", type=int, default=0)
    args = parser.parse_args()
    p = FULL if args.full else Settings()
    if args.output:

        def report(stage, i, n):
            if i % 20 == 0 or i == n:
                print(stage, i, "/", n, flush=True)

        result = simulate(p, report)
        with args.output.open("wb") as f:
            archive(f, p, result)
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
