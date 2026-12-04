"""Open the dashboard's selected frame in a real VMD window.

The dashboard's "Open in VMD" button starts `ariadne view` on this run with a
remote-control socket (`--listen`), then sends `goto FRAME` whenever the
selection changes. VMD needs a display: native on Linux, WSLg on Windows 11.
At most MAX_FRAMES computed frames are loaded at once -- each holds the whole
system -- centred on the requested frame; asking for one outside that window
relaunches VMD around it.
"""

from __future__ import annotations

import os
import shutil
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path

from . import writer

__all__ = ["VMDBridge", "MAX_FRAMES"]

MAX_FRAMES = int(os.environ.get("ARIADNE_VMD_MAX_FRAMES", "150"))
_ARIADNE = Path(__file__).resolve().parents[2] / "bin" / "ariadne"


def _free_port() -> int:
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class VMDBridge:
    def __init__(self, rundir: Path, prmtop: Path | None = None,
                 trajectory: Path | None = None) -> None:
        self.rundir = Path(rundir)
        self.overrides: list[str] = []
        if prmtop:
            self.overrides += ["-p", str(Path(prmtop).resolve())]
        if trajectory:
            self.overrides += ["-y", str(Path(trajectory).resolve())]
        self.proc: subprocess.Popen | None = None
        self.port = 0
        self.frames: list[int] = []
        self.lock = threading.Lock()

    def status(self) -> dict:
        if shutil.which("vmd") is None:
            return {"available": False, "reason": "vmd is not on PATH"}
        if not (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY")):
            return {"available": False,
                    "reason": "no display: run the monitor where VMD can open a "
                              "window (Linux desktop, or WSLg on Windows 11)"}
        return {"available": True, "running": self._alive(), "frames": len(self.frames)}

    def _alive(self) -> bool:
        return self.proc is not None and self.proc.poll() is None

    def _send(self, line: str, timeout: float = 30.0) -> str:
        with socket.create_connection(("127.0.0.1", self.port), timeout=timeout) as s:
            s.sendall((line + "\n").encode())
            reply = b""
            while not reply.endswith(b"\n"):
                chunk = s.recv(4096)
                if not chunk:
                    break
                reply += chunk
            return reply.decode().strip()

    def _window(self, frame: int) -> list[int]:
        statuses = writer.read_completed_statuses(self.rundir / "couplings.csv")
        computed = sorted(f for f, s in statuses.items() if s in ("ok", "no_path", "error"))
        if len(computed) <= MAX_FRAMES:
            return computed
        centre = min(range(len(computed)), key=lambda i: abs(computed[i] - frame))
        lo = max(0, min(centre - MAX_FRAMES // 2, len(computed) - MAX_FRAMES))
        return computed[lo:lo + MAX_FRAMES]

    def _launch(self, frame: int) -> None:
        self.close()
        self.frames = self._window(frame)
        frames_file = self.rundir / "vmd_frames.txt"
        frames_file.write_text(" ".join(str(f) for f in self.frames) + "\n")
        self.port = _free_port()
        log = open(self.rundir / "vmd_bridge.log", "w")
        self.proc = subprocess.Popen(
            [sys.executable, str(_ARIADNE), "view", str(self.rundir),
             "--frames-file", str(frames_file), "--listen", str(self.port),
             *self.overrides],
            stdin=subprocess.PIPE,  # graphics-mode VMD exits on stdin EOF
            stdout=log, stderr=subprocess.STDOUT,
        )
        deadline = time.time() + 600
        while time.time() < deadline:
            if not self._alive():
                raise RuntimeError("VMD exited; see vmd_bridge.log in the run directory")
            try:
                if self._send("ping", timeout=2) == "pong":
                    return
            except OSError:
                time.sleep(1)
        raise RuntimeError("VMD did not come up within 10 minutes")

    def goto(self, frame: int) -> dict:
        state = self.status()
        if not state["available"]:
            return state
        with self.lock:
            try:
                if not self._alive() or frame not in self.frames:
                    self._launch(frame)
                reply = self._send(f"goto {frame}")
            except (OSError, RuntimeError) as exc:
                return {"available": True, "ok": False, "error": str(exc)}
        return {"available": True, "ok": reply.startswith("ok"), "reply": reply,
                "frames_loaded": len(self.frames)}

    def snapshot(self, path: Path) -> str:
        return self._send(f"snapshot {path}", timeout=120)

    def close(self) -> dict:
        if self._alive():
            try:
                self._send("quit", timeout=5)
            except OSError:
                pass
            try:
                self.proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                self.proc.kill()
        self.proc = None
        return {"closed": True}
