"""Turn a run directory into the dashboard's state: frames, paths, routes, layout.

Everything here reads the run's output files only, so it works the same on a
run in progress (progress.json present and growing), a finished run, and an
older run made before progress.json existed.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from . import viewconfig, writer
from .geometry import atom_key, distance, read_scene, residue_key
from .parse import STATUS_OK

__all__ = [
    "VMD_RGB", "vmd_hex", "load_state", "route_signature", "run_version",
    "coupling_params", "step_cost", "path_step_costs",
]

# VMD's default colour table (`colorinfo rgb`), so the dashboard draws paths
# in the same colours `ariadne view` uses.
VMD_RGB = {
    "blue": (0.0, 0.0, 1.0), "red": (1.0, 0.0, 0.0), "gray": (0.35, 0.35, 0.35),
    "orange": (1.0, 0.5, 0.0), "yellow": (1.0, 1.0, 0.0), "tan": (0.5, 0.5, 0.2),
    "silver": (0.6, 0.6, 0.6), "green": (0.0, 1.0, 0.0), "white": (1.0, 1.0, 1.0),
    "pink": (1.0, 0.6, 0.6), "cyan": (0.25, 0.75, 0.75), "purple": (0.65, 0.0, 0.65),
    "lime": (0.5, 0.9, 0.4), "mauve": (0.9, 0.4, 0.7), "ochre": (0.5, 0.3, 0.0),
    "iceblue": (0.5, 0.5, 0.75), "black": (0.0, 0.0, 0.0),
    "yellow2": (0.88, 0.97, 0.02), "yellow3": (0.55, 0.9, 0.02),
    "green2": (0.0, 0.9, 0.04), "green3": (0.0, 0.9, 0.5), "cyan2": (0.0, 0.88, 1.0),
    "cyan3": (0.0, 0.76, 1.0), "blue2": (0.02, 0.38, 0.67), "blue3": (0.01, 0.04, 0.93),
    "violet": (0.27, 0.0, 0.98), "violet2": (0.45, 0.0, 0.9), "magenta": (0.9, 0.0, 0.9),
    "magenta2": (1.0, 0.0, 0.66), "red2": (0.98, 0.0, 0.23), "red3": (0.81, 0.0, 0.0),
    "orange2": (0.89, 0.35, 0.0), "orange3": (0.96, 0.72, 0.0),
}

_BOND_CODE = {"covalent": "c", "hbond": "h", "through_space": "t", "": "-"}
_STATUS_CODE = {"ok": 0, "no_path": 1, "error": 2}


# ---- per-step coupling decomposition --------------------------------------
#
# pathcore (calcoupling.cpp) gives every edge a decay factor
#     eps = eps0 * exp(-beta * (r - r0))
# and minimises sum(-log10 eps) = -log10 T_DA along the path.  Covalent edges
# use (epsc, 0, 0), i.e. a constant factor; hydrogen bonds use
# (epsh, exph, r0h) and through-space contacts (epsts, expts, r0ts), with r the
# heavy-atom distance.  The parameters are the ones ARIADNE passed to pathcore,
# read back from run.json, so the decomposition matches the run exactly.

# A path whose step costs do not add up to -log10 T_DA within this tolerance
# is not decomposed (coordinates are float32 and T_DA is written with six
# significant digits; on the 1KBI runs the largest residual is 1e-5).
COST_TOLERANCE = 1e-3

_LN10 = math.log(10.0)


def coupling_params(params: dict) -> dict | None:
    """Per-bond-type (eps0, beta, r0) from run.json params, or None if absent."""
    try:
        return {
            "c": (float(params["epsc"]), 0.0, 0.0),
            "h": (float(params["epsh"]), float(params["exph"]), float(params["r0h"])),
            "t": (float(params["epsts"]), float(params["expts"]), float(params["r0ts"])),
        }
    except (KeyError, TypeError, ValueError):
        return None


def step_cost(code: str, r: float, cp: dict) -> float:
    """-log10 of one edge's decay factor."""
    eps0, beta, r0 = cp[code]
    return -math.log10(eps0) + beta * (r - r0) / _LN10


def path_step_costs(keys, codes: str, coords, index: dict, cp: dict):
    """Distances and costs of steps i-1 -> i (i >= 1), or None if an atom is
    missing from the coordinate store or a bond type is unknown."""
    dists, costs = [], []
    for i in range(1, len(keys)):
        a, b = index.get(keys[i - 1]), index.get(keys[i])
        code = codes[i]
        if a is None or b is None or code not in cp:
            return None
        r = distance(coords, a, b)
        dists.append(r)
        costs.append(step_cost(code, r, cp))
    return dists, costs


def vmd_hex(name: str) -> str:
    r, g, b = VMD_RGB.get(name, (0.5, 0.5, 0.5))
    return "#%02x%02x%02x" % (round(r * 255), round(g * 255), round(b * 255))


def route_signature(steps) -> tuple[str, ...]:
    """Residues a path visits, in order, with consecutive repeats collapsed."""
    out: list[str] = []
    for step in steps:
        key = residue_key(step.atom.segid, step.atom.resid)
        if not out or out[-1] != key:
            out.append(key)
    return tuple(out)


def run_version(outdir: Path) -> str:
    """Cheap change stamp: sizes and mtimes of the files the state reads."""
    outdir = Path(outdir)
    parts = []
    for name in ("couplings.csv", "paths.csv", "progress.json", "run.json"):
        path = outdir / name
        if path.exists():
            st = path.stat()
            parts.append(f"{name}:{st.st_size}:{st.st_mtime_ns}")
    coords = outdir / "coords"
    if coords.exists():
        parts.append(f"coords:{coords.stat().st_mtime_ns}")
    return str(abs(hash("|".join(parts))))


def _read_json(path: Path) -> dict:
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return {}


def load_state(outdir: Path) -> dict:
    outdir = Path(outdir)
    run = _read_json(outdir / "run.json")
    progress = _read_json(outdir / "progress.json")
    records = writer.read_records(outdir / "couplings.csv", outdir / "paths.csv")

    input_text = run.get("input_file", "")
    if not input_text and (outdir / "pathways.in").exists():
        input_text = (outdir / "pathways.in").read_text()
    try:
        view = viewconfig.parse_view_params(input_text)
    except Exception:  # presentation only; never block the dashboard on it
        view = viewconfig.ViewParams()

    traj = run.get("trajectory", {})
    n_frames = traj.get("n_frames") or progress.get("n_frames_trajectory")
    if not n_frames:
        n_frames = (max((r.frame for r in records), default=-1) + 1) or 1
    t0 = traj.get("first_time_ps")
    t1 = traj.get("last_time_ps")
    dt = (t1 - t0) / (n_frames - 1) if t0 is not None and t1 is not None and n_frames > 1 else None

    # ---- atoms, paths and routes ------------------------------------------
    atom_ids: dict[str, int] = {}
    atoms: list[list] = []
    paths: dict[str, list] = {}
    route_ids: dict[tuple[str, ...], int] = {}
    route_frames: dict[int, list[int]] = {}
    frame_route: dict[int, int] = {}
    residue_pos: dict[str, list[float]] = {}
    atom_pos: dict[int, list[float]] = {}
    residue_info: dict[str, tuple[str, int, str]] = {}

    # Route ids follow the order frames were computed in, so a route keeps its
    # id (and colour) while a live run grows.
    done_order = progress.get("done_in_order") or [r.frame for r in records]
    rank_of = {f: i for i, f in enumerate(done_order)}
    by_frame = {r.frame: r for r in records}
    for frame in sorted(by_frame, key=lambda f: (rank_of.get(f, math.inf), f)):
        record = by_frame[frame]
        if record.status != STATUS_OK or not record.paths:
            continue
        steps = record.paths[0].steps
        ids = []
        codes = []
        n = len(steps)
        for position, step in enumerate(steps):
            a = step.atom
            key = atom_key(a.segid, a.resid, a.atom_name)
            if key not in atom_ids:
                atom_ids[key] = len(atoms)
                atoms.append([key, a.resname, a.resid, a.atom_name, a.segid, a.index])
            aid = atom_ids[key]
            ids.append(aid)
            codes.append(_BOND_CODE.get(step.bond_type, "-"))
            x = position / (n - 1) if n > 1 else 0.0
            rkey = residue_key(a.segid, a.resid)
            residue_pos.setdefault(rkey, []).append(x)
            residue_info[rkey] = (a.resname, a.resid, a.segid)
            atom_pos.setdefault(aid, []).append(x)
        paths[str(frame)] = [ids, "".join(codes)]
        signature = route_signature(steps)
        if signature not in route_ids:
            route_ids[signature] = len(route_ids)
        rid = route_ids[signature]
        frame_route[frame] = rid
        route_frames.setdefault(rid, []).append(frame)

    routes = []
    for signature, rid in route_ids.items():
        frames = route_frames[rid]
        logs = [math.log10(by_frame[f].t_da) for f in frames if by_frame[f].t_da]
        routes.append({
            "id": rid,
            "residues": list(signature),
            "label": " → ".join(
                f"{residue_info[r][0]}{residue_info[r][1]}" for r in signature
            ),
            "count": len(frames),
            "mean_log10_t_da": sum(logs) / len(logs) if logs else None,
        })

    # Lanes: the most frequent route runs along the middle; each further route,
    # by frequency, puts its not-yet-placed residues on the next lane out,
    # alternating above and below.
    lanes: dict[str, int] = {}
    next_lane = 0
    for route in sorted(routes, key=lambda r: (-r["count"], r["id"])):
        new = [r for r in route["residues"] if r not in lanes]
        if not new:
            continue
        lane = 0 if next_lane == 0 else ((next_lane + 1) // 2) * (1 if next_lane % 2 else -1)
        next_lane += 1
        for r in new:
            lanes[r] = lane
    residues = []
    for rkey, xs in residue_pos.items():
        resname, resid, segid = residue_info[rkey]
        residues.append({
            "key": rkey, "resname": resname, "resid": resid, "segid": segid,
            "x": sum(xs) / len(xs), "lane": lanes.get(rkey, 0),
        })
    residues.sort(key=lambda r: (r["x"], r["key"]))
    atom_x = {aid: sum(xs) / len(xs) for aid, xs in atom_pos.items()}

    frames_table = []
    for frame in sorted(by_frame):
        r = by_frame[frame]
        frames_table.append([
            frame,
            r.time_ps,
            r.t_da,
            _STATUS_CODE.get(r.status, 2),
            frame_route.get(frame, -1),
        ])

    if not progress:
        progress = {
            "status": "finished" if records else "empty",
            "n_selected": len(records),
            "n_done": len(records),
            "order": [r.frame for r in records],
            "done_in_order": [r.frame for r in records],
            "workers": [],
            "eta_seconds": None,
        }

    params = run.get("params", {})
    coords_dir = outdir / "coords"

    # ---- per-step costs -----------------------------------------------------
    cp = coupling_params(params)
    step_dists: dict[str, list[float]] = {}
    step_costs: dict[str, list[float]] = {}
    check = {"n_paths": len(paths), "n_decomposed": 0, "n_rejected": 0,
             "n_no_coords": 0, "max_abs_residual": None,
             "tolerance": COST_TOLERANCE}
    scene = read_scene(coords_dir) if cp is not None else None
    if scene is not None:
        available = set(scene.frames())
        worst = 0.0
        for fkey, (ids, codes) in paths.items():
            frame = int(fkey)
            t_da = by_frame[frame].t_da
            if frame not in available or not t_da or t_da <= 0:
                check["n_no_coords"] += 1
                continue
            try:
                coords = scene.read(frame)
            except (OSError, ValueError):
                check["n_no_coords"] += 1
                continue
            got = path_step_costs([atoms[i][0] for i in ids], codes, coords,
                                  scene.index, cp)
            if got is None:
                check["n_no_coords"] += 1
                continue
            dists, costs = got
            residual = abs(sum(costs) + math.log10(t_da))
            worst = max(worst, residual)
            if residual > COST_TOLERANCE:
                check["n_rejected"] += 1
                continue
            step_dists[fkey] = [round(d, 3) for d in dists]
            step_costs[fkey] = [round(c, 6) for c in costs]  # 4 dp would bias Σ by ~5e-5 per covalent step
            check["n_decomposed"] += 1
        check["max_abs_residual"] = round(worst, 6)
    return {
        "version": run_version(outdir),
        "run": {
            "name": outdir.resolve().name,
            "donor": params.get("donor"),
            "acceptor": params.get("acceptor"),
            "npaths": params.get("npaths"),
            "status": progress.get("status") or run.get("status") or "finished",
            "frame_order": progress.get("frame_order") or run.get("frame_order"),
            "n_frames": n_frames,
            "t0_ps": t0,
            "dt_ps": dt,
            "colors": {
                "covalent": vmd_hex(view.view_color_covalent),
                "hbond": vmd_hex(view.view_color_hbond),
                "through_space": vmd_hex(view.view_color_through_space),
            },
            "view_radius": view.view_radius,
            "context_radius": view.view_context_radius,
            "coupling_params": (
                {k: list(v) for k, v in cp.items()} if cp is not None else None
            ),
            "cost_check": check,
        },
        "progress": {k: v for k, v in progress.items()
                     if k not in ("frame_finished_at",)},
        "atoms": atoms,
        "atom_x": {str(k): round(v, 4) for k, v in atom_x.items()},
        "residues": residues,
        "frames": frames_table,
        "paths": paths,
        # step_costs[f][i] / step_dists[f][i]: -log10 eps and distance (Å) of
        # the edge paths[f][0][i] -> paths[f][0][i+1]; frames whose costs do
        # not reproduce T_DA are left out.
        "step_costs": step_costs,
        "step_dists": step_dists,
        "routes": routes,
        "has_coords": (coords_dir / "scene.pdb").exists(),
    }
