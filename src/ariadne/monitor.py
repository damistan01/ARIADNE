"""The `ariadne monitor` subcommand: a live dashboard in the browser.

A small standard-library web server reads the run directory's output files on
demand, so it works on a run in progress, a finished run, or a checkpointed
run cloned from git. Bound to 127.0.0.1 by default; from Windows, a browser
reaches a WSL2 server on localhost directly, and from another machine use
`ssh -L 8765:localhost:8765 host`.

`--export report.html` writes the same page as one self-contained file, with
the data and a reduced 3D scene inlined, to open offline anywhere.
"""

from __future__ import annotations

import argparse
import base64
import json
import re
import sys
import threading
from array import array
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import analysis, geometry, nodestats, plan, stepcost
from .labels import parse_aliases

__all__ = ["MonitorServer", "start_background", "build_parser", "main", "export_html",
           "DEFAULT_BLOCK_NS"]

# Bootstrap block length of the summary statistics, in ns: 20 blocks in a
# 100 ns run. Whether it is long enough depends on the system; the page shows
# the standard error against block length and warns when it is still rising
# beyond this length. Shown on the page; set with --block-ns.
DEFAULT_BLOCK_NS = 5.0

STATIC_DIR = Path(__file__).resolve().parent / "monitor"
_STATIC = {
    "index.html": "text/html; charset=utf-8",
    "app.js": "text/javascript; charset=utf-8",
    "style.css": "text/css; charset=utf-8",
    "ngl.js": "text/javascript; charset=utf-8",
}


class RunData:
    """Cached views of one run directory, refreshed when its files change."""

    def __init__(self, outdir: Path, aliases: dict[str, str], block_ns: float) -> None:
        self.outdir = Path(outdir)
        self.aliases = aliases
        self.block_ns = block_ns
        self._lock = threading.Lock()
        self._state: dict | None = None
        self._scene: geometry.Scene | None = None
        self._scene_mtime: int | None = None
        self._aligned: dict[int, bytes] = {}
        self._reference: tuple | None = None
        self._geometry: dict | None = None
        self._geometry_key: tuple | None = None
        self._geometry_thread: threading.Thread | None = None

    # ---------------------------------------------------------------- state

    def state(self) -> dict:
        version = analysis.run_version(self.outdir)
        with self._lock:
            if self._state is None or self._state["version"] != version:
                self._state = analysis.load_state(self.outdir, self.aliases, self.block_ns)
            return self._state

    # ---------------------------------------------------------------- scene

    def scene(self) -> geometry.Scene | None:
        pdb = self.outdir / "coords" / "scene.pdb"
        if not pdb.exists():
            return None
        mtime = pdb.stat().st_mtime_ns
        with self._lock:
            if self._scene is None or self._scene_mtime != mtime:
                self._scene = geometry.read_scene(self.outdir / "coords")
                self._scene_mtime = mtime
                self._aligned.clear()
                self._reference = None
            return self._scene

    def _fit_indices(self, scene: geometry.Scene, state: dict) -> list[int]:
        """Scene atoms of the donor and acceptor residues, as view.tcl fits."""
        ends: set[str] = set()
        for ids, _codes in state["paths"].values():
            for aid in (ids[0], ids[-1]):
                segid, resid = state["atoms"][aid][4], state["atoms"][aid][2]
                ends.add(geometry.residue_key(segid, resid))
            if len(ends) >= 2:
                break
        idx = [i for r in sorted(ends) for i in scene.residues.get(r, [])]
        return idx if len(idx) >= 3 else list(range(min(len(scene.atoms), 200)))

    def aligned_coords(self, frame: int) -> bytes | None:
        scene = self.scene()
        if scene is None or not scene.path_for(frame).exists():
            return None
        with self._lock:
            cached = self._aligned.get(frame)
        if cached is not None:
            return cached
        state = self.state()
        coords = scene.read(frame)
        with self._lock:
            reference = self._reference
        if reference is None:
            fit = self._fit_indices(scene, state)
            first = scene.frames()[0]
            reference = (fit, geometry.points(scene.read(first), fit))
            with self._lock:
                self._reference = reference
        fit, ref_points = reference
        r, cm, cr = geometry.superpose(geometry.points(coords, fit), ref_points)
        data = geometry.apply_transform(coords, r, cm, cr).tobytes()
        with self._lock:
            if len(self._aligned) > 400:
                self._aligned.clear()
            self._aligned[frame] = data
        return data

    def scene_info(self) -> dict | None:
        scene = self.scene()
        if scene is None:
            return None
        return {
            "n_atoms": len(scene.atoms),
            "keys": scene.keys,
            "frames": scene.frames(),
            "fit": self._fit_indices(scene, self.state()),
        }

    # ---------------------------------------------------------------- geometry

    def geometry(self, wait: bool = False) -> dict:
        scene = self.scene()
        if scene is None:
            return {"status": "no_coords"}
        state = self.state()
        frame_routes = {
            row[0]: row[4] for row in state["frames"]
            if row[4] >= 0 and scene.path_for(row[0]).exists()
        }
        key = (len(frame_routes), state["version"])
        with self._lock:
            if self._geometry is not None and self._geometry_key == key:
                return self._geometry
            running = self._geometry_thread is not None and self._geometry_thread.is_alive()
            if not running:
                self._geometry_thread = threading.Thread(
                    target=self._compute_geometry, args=(scene, state, frame_routes, key),
                    daemon=True,
                )
                self._geometry_thread.start()
            thread = self._geometry_thread
            stale = self._geometry
        if wait:
            thread.join()
            return self._geometry or {"status": "computing"}
        if stale is not None:
            return dict(stale, status="updating")
        return {"status": "computing"}

    def _compute_geometry(self, scene, state, frame_routes, key) -> None:
        atoms = state["atoms"]
        jumps = {}
        for ids, codes in state["paths"].values():
            for k in range(1, len(ids)):
                a, b = atoms[ids[k - 1]], atoms[ids[k]]
                if (a[4], a[2]) != (b[4], b[2]):
                    jumps[(a[0], b[0])] = {"c": "covalent", "h": "hbond",
                                           "t": "through_space"}.get(codes[k], "")
        labels = {r["id"]: r["label"] for r in state["routes"]}
        result = geometry.route_drivers(
            scene, frame_routes, labels,
            [(a, b, t) for (a, b), t in jumps.items()],
            [r["key"] for r in state["residues"]],
            aliases=self.aliases,
        )
        result["steps"] = stepcost.step_costs(scene, state, state["run"]["params"])
        result["nodes"] = nodestats.node_stats(state, result["steps"])
        result["status"] = "ok"
        with self._lock:
            self._geometry = result
            self._geometry_key = key


# ---------------------------------------------------------------- HTTP


def _make_handler(data: RunData, vmd=None):
    class Handler(BaseHTTPRequestHandler):
        server_version = "ariadne-monitor"

        def log_message(self, fmt, *args):  # quiet: the run owns the terminal
            pass

        def _send(self, status, body: bytes, ctype: str, extra=None):
            self.send_response(status)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            for k, v in (extra or {}).items():
                self.send_header(k, v)
            self.end_headers()
            if self.command != "HEAD":
                self.wfile.write(body)

        def _json(self, payload, status=HTTPStatus.OK, extra=None):
            self._send(status, json.dumps(payload, separators=(",", ":")).encode(),
                       "application/json", extra)

        def do_GET(self):  # noqa: N802
            path = self.path.split("?", 1)[0]
            try:
                if path in ("/", "/index.html"):
                    return self._static("index.html")
                if path.startswith("/static/"):
                    return self._static(path[len("/static/"):])
                if path == "/api/state":
                    state = data.state()
                    etag = f'"{state["version"]}"'
                    if self.headers.get("If-None-Match") == etag:
                        self.send_response(HTTPStatus.NOT_MODIFIED)
                        self.send_header("ETag", etag)
                        self.end_headers()
                        return None
                    return self._json(state, extra={"ETag": etag})
                if path == "/api/scene":
                    info = data.scene_info()
                    return self._json(info or {"n_atoms": 0})
                if path == "/api/scene.pdb":
                    pdb = data.outdir / "coords" / "scene.pdb"
                    if not pdb.exists():
                        return self._send(HTTPStatus.NOT_FOUND, b"no scene", "text/plain")
                    return self._send(HTTPStatus.OK, pdb.read_bytes(), "text/plain")
                m = re.fullmatch(r"/api/coords/(\d+)", path)
                if m:
                    body = data.aligned_coords(int(m.group(1)))
                    if body is None:
                        return self._send(HTTPStatus.NOT_FOUND, b"no coords", "text/plain")
                    return self._send(HTTPStatus.OK, body, "application/octet-stream")
                if path == "/api/geometry":
                    return self._json(data.geometry())
                if path == "/api/vmd":
                    return self._json(vmd.status() if vmd else {"available": False,
                                      "reason": "VMD bridge not started"})
                return self._send(HTTPStatus.NOT_FOUND, b"not found", "text/plain")
            except (BrokenPipeError, ConnectionResetError):
                return None

        def do_POST(self):  # noqa: N802
            path = self.path.split("?", 1)[0]
            length = int(self.headers.get("Content-Length") or 0)
            try:
                body = json.loads(self.rfile.read(length) or b"{}")
            except json.JSONDecodeError:
                return self._json({"error": "bad json"}, HTTPStatus.BAD_REQUEST)
            if path == "/api/vmd/goto" and vmd is not None:
                return self._json(vmd.goto(int(body.get("frame", 0))))
            if path == "/api/vmd/close" and vmd is not None:
                return self._json(vmd.close())
            return self._json({"error": "not found"}, HTTPStatus.NOT_FOUND)

        def _static(self, name: str):
            if name not in _STATIC or not (STATIC_DIR / name).exists():
                return self._send(HTTPStatus.NOT_FOUND, b"not found", "text/plain")
            return self._send(HTTPStatus.OK, (STATIC_DIR / name).read_bytes(), _STATIC[name])

    return Handler


class MonitorServer:
    def __init__(self, outdir: Path, host: str = "127.0.0.1", port: int = 8765,
                 vmd_bridge: bool = True, prmtop: Path | None = None,
                 trajectory: Path | None = None, aliases: dict[str, str] | None = None,
                 block_ns: float = DEFAULT_BLOCK_NS) -> None:
        self.data = RunData(outdir, aliases or {}, block_ns)
        self.vmd = None
        if vmd_bridge:
            from . import vmdbridge
            self.vmd = vmdbridge.VMDBridge(Path(outdir), prmtop=prmtop,
                                           trajectory=trajectory)
        self.httpd = ThreadingHTTPServer((host, port), _make_handler(self.data, self.vmd))
        self.httpd.daemon_threads = True
        self.url = f"http://{host}:{self.httpd.server_address[1]}/"
        self._thread: threading.Thread | None = None

    def serve_forever(self) -> None:
        self.httpd.serve_forever(poll_interval=0.5)

    def start(self) -> "MonitorServer":
        self._thread = threading.Thread(target=self.serve_forever, daemon=True)
        self._thread.start()
        return self

    def stop(self) -> None:
        self.httpd.shutdown()
        self.httpd.server_close()
        if self.vmd is not None:
            self.vmd.close()


def start_background(outdir: Path, port: int = 8765, host: str = "127.0.0.1") -> MonitorServer:
    return MonitorServer(outdir, host=host, port=port).start()


# ---------------------------------------------------------------- export


def export_html(outdir: Path, target: Path, frames_spec: str | None = None,
                max_scene_atoms_radius: float | None = None, compact: bool = False,
                aliases: dict[str, str] | None = None,
                block_ns: float = DEFAULT_BLOCK_NS) -> dict:
    """Write a self-contained report page; returns a small summary.

    With ``compact``, the route-driver data is cut to what the page can show
    (see ``_compact_geometry``); every view of the page stays the same.
    """
    data = RunData(outdir, aliases or {}, block_ns)
    state = data.state()
    embed: dict = {"state": state, "scene": None, "coords": {}, "geometry": None}
    scene = data.scene()
    if scene is not None:
        available = scene.frames()
        if frames_spec:
            wanted = set(plan.parse_frame_spec(frames_spec, max(available) + 1))
            frames = [f for f in available if f in wanted]
        else:
            frames = available
        keep = _export_subset(scene, state, data.state()["run"]["context_radius"]
                              if max_scene_atoms_radius is None else max_scene_atoms_radius,
                              data, frames)
        pdb_lines = [ln for ln in (outdir / "coords" / "scene.pdb").read_text().splitlines()
                     if ln.startswith(("ATOM", "HETATM"))]
        sub_pdb = "\n".join(pdb_lines[i] for i in keep) + "\nEND\n"
        fit_all = data._fit_indices(scene, state)
        remap = {old: new for new, old in enumerate(keep)}
        embed["scene"] = {
            "n_atoms": len(keep),
            "keys": [scene.keys[i] for i in keep],
            "frames": frames,
            "fit": [remap[i] for i in fit_all if i in remap],
            "pdb": sub_pdb,
        }
        for f in frames:
            full = array("f")
            full.frombytes(data.aligned_coords(f))
            sub = array("f", [0.0] * (3 * len(keep)))
            for new, old in enumerate(keep):
                sub[3 * new:3 * new + 3] = full[3 * old:3 * old + 3]
            embed["coords"][str(f)] = base64.b64encode(sub.tobytes()).decode()
        embed["geometry"] = data.geometry(wait=True)
        if compact:
            embed["geometry"] = _compact_geometry(embed["geometry"], frames)
    page = (STATIC_DIR / "index.html").read_text()
    css = (STATIC_DIR / "style.css").read_text()
    js = (STATIC_DIR / "app.js").read_text()
    ngl = (STATIC_DIR / "ngl.js").read_text()
    payload = json.dumps(embed, separators=(",", ":")).replace("</", "<\\/")
    page = page.replace('<link rel="stylesheet" href="/static/style.css">',
                        f"<style>\n{css}\n</style>")
    page = page.replace('<script src="/static/ngl.js"></script>',
                        "<script>\n" + ngl.replace("</script", "<\\/script") + "\n</script>")
    page = page.replace('<script src="/static/app.js"></script>',
                        f"<script>window.ARIADNE_EMBED = {payload};</script>\n"
                        f"<script>\n{js}\n</script>")
    Path(target).write_text(page)
    return {"bytes": len(page.encode()), "frames_3d": len(embed["coords"])}


def _compact_geometry(geom: dict, frames_3d: list[int]) -> dict:
    """Keep only the route-driver data the page can display.

    The page looks measures and their per-frame values up only through the
    ranking rows of a comparison, so measures that rank in no comparison are
    dropped. Closest-atom pairs of residue-pair measures are drawn only in the
    3D view of the selected frame, so they are kept only for frames that have
    3D coordinates in the export, as a {frame position: [atom, atom]} map.
    """
    if not geom or "measures" not in geom:
        return geom
    shown = {e["id"] for c in geom["comparisons"] for e in c["ranking"]}
    in_3d = set(frames_3d)
    positions = [k for k, f in enumerate(geom["frames"]) if f in in_3d]
    measures = []
    for m in geom["measures"]:
        if m["id"] not in shown:
            continue
        m = dict(m)
        if "closest_atoms" in m:
            m["closest_atoms"] = {str(k): m["closest_atoms"][k] for k in positions}
        measures.append(m)
    out = dict(geom)
    out["measures"] = measures
    out["values"] = {k: v for k, v in geom["values"].items() if k in shown}
    assert shown <= {m["id"] for m in measures}, "a ranked measure is missing"
    return out


def _export_subset(scene, state, radius, data, frames) -> list[int]:
    """Scene atoms worth shipping: whole residues near any path atom."""
    if not frames:
        return []
    path_keys = {a[0] for a in state["atoms"]}
    path_idx = [scene.index[k] for k in path_keys if k in scene.index]
    coords = array("f")
    coords.frombytes(data.aligned_coords(frames[0]))
    r2 = radius * radius
    near_res = set()
    pts = [(coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]) for i in path_idx]
    for i, atom in enumerate(scene.atoms):
        x, y, z = coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]
        for (px, py, pz) in pts:
            if (x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2 <= r2:
                near_res.add(geometry.residue_key(atom.segid, atom.resid))
                break
    return [i for i, a in enumerate(scene.atoms)
            if geometry.residue_key(a.segid, a.resid) in near_res]


# ---------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ariadne monitor",
        description="Live dashboard for an ARIADNE run directory.",
    )
    parser.add_argument("rundir", type=Path, help="ARIADNE output directory")
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--host", default="127.0.0.1",
                        help="address to bind (default 127.0.0.1, this machine only)")
    parser.add_argument("--export", type=Path, metavar="FILE",
                        help="write a self-contained HTML report instead of serving")
    parser.add_argument("--export-frames", metavar="start:stop:stride",
                        help="frames to include in the export's 3D view (default all)")
    parser.add_argument("--compact", action="store_true",
                        help="with --export: keep only the route-driver data the page "
                             "shows (ranked distances; closest atoms for the 3D frames). "
                             "Much smaller files for runs with many routes; the page "
                             "looks the same")
    parser.add_argument("--alias", action="append", metavar="RESNAME=LABEL",
                        help="display name for a residue name, e.g. --alias HD2=His "
                             "--alias HM1=heme (repeatable; labels only)")
    parser.add_argument("--block-ns", type=float, default=DEFAULT_BLOCK_NS,
                        help="bootstrap block length in ns for the summary intervals "
                             f"(default {DEFAULT_BLOCK_NS:g})")
    parser.add_argument("-p", "--prmtop", type=Path, default=None,
                        help="Open in VMD: topology, if the one in run.json has moved")
    parser.add_argument("-y", "--trajectory", type=Path, default=None,
                        help="Open in VMD: trajectory, if the one in run.json has moved")
    return parser


def main(argv: list[str]) -> int:
    args = build_parser().parse_args(argv)
    try:
        aliases = parse_aliases(args.alias)
    except ValueError as exc:
        print(f"ariadne monitor: {exc}", file=sys.stderr)
        return 2
    if args.block_ns <= 0:
        print("ariadne monitor: --block-ns must be positive", file=sys.stderr)
        return 2
    if not (args.rundir / "couplings.csv").exists() and not (args.rundir / "progress.json").exists():
        print(f"ariadne monitor: {args.rundir} does not look like an ARIADNE run "
              f"directory (no couplings.csv or progress.json yet)", file=sys.stderr)
        return 1
    if args.export:
        summary = export_html(args.rundir, args.export, args.export_frames,
                              compact=args.compact, aliases=aliases,
                              block_ns=args.block_ns)
        print(f"Wrote {args.export} ({summary['bytes'] / 1e6:.1f} MB, "
              f"3D for {summary['frames_3d']} frame(s))")
        return 0
    server = MonitorServer(args.rundir, host=args.host, port=args.port,
                           prmtop=args.prmtop, trajectory=args.trajectory,
                           aliases=aliases, block_ns=args.block_ns)
    print(f"ARIADNE monitor for {args.rundir}: {server.url}  (Ctrl-C to stop)", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.stop()
    return 0
