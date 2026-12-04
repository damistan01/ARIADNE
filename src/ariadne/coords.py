"""The `ariadne coords` subcommand: store per-frame coordinates after the fact.

Runs made before coordinates were kept, or with --no-coords, or resumed in a
fresh container (coordinates are not checkpointed to git), have no coords/
store, so the dashboard has no 3D view and no route-switch geometry. This
fills it in with one headless VMD pass over the computed frames.

If coords/scene.pdb exists, the same atoms are written in the same order and
only frames without a .f32 file are computed (unless --force). Otherwise a new
scene is built: whole residues within --radius of any atom that appears on a
path, heavy atoms only.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path

from . import pathsio, writer
from .live import COORDS_DIR, SCENE_PDB
from .parse import read_pruned_pdb
from .view import ViewError, discover_run

__all__ = ["main"]

COORDS_TCL = Path(__file__).resolve().parent / "coords.tcl"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ariadne coords",
        description="Store per-frame coordinates for the 3D view and route geometry.",
    )
    parser.add_argument("rundir", type=Path)
    parser.add_argument("-p", "--prmtop", type=Path, default=None,
                        help="override the topology recorded in run.json")
    parser.add_argument("-y", "--trajectory", type=Path, default=None,
                        help="override the trajectory recorded in run.json")
    parser.add_argument("--radius", type=float, default=10.0,
                        help="new scenes: keep whole residues within this many "
                             "angstroms of any path atom (default 10)")
    parser.add_argument("--force", action="store_true",
                        help="rewrite frames that already have coordinates")
    return parser


def _tcl(value: object) -> str:
    return "{" + str(value) + "}"


def main(argv: list[str]) -> int:
    args = build_parser().parse_args(argv)
    try:
        run = discover_run(args.rundir, require_raw=False)
    except ViewError as exc:
        print(f"ariadne coords: {exc}", file=sys.stderr)
        return 1
    prmtop = args.prmtop or run.prmtop
    traj = args.trajectory or run.trajectory
    for label, path in (("topology", prmtop), ("trajectory", traj)):
        if not Path(path).exists():
            print(f"ariadne coords: {label} not found: {path}; pass -p/-y", file=sys.stderr)
            return 1
    if shutil.which("vmd") is None:
        print("ariadne coords: vmd is not on PATH", file=sys.stderr)
        return 1

    outdir = Path(args.rundir) / COORDS_DIR
    outdir.mkdir(parents=True, exist_ok=True)
    statuses = writer.read_completed_statuses(Path(args.rundir) / "couplings.csv")
    computed = sorted(f for f, s in statuses.items() if s in ("ok", "no_path", "error"))
    todo = [f for f in computed
            if args.force or not (outdir / f"f{f:06d}.f32").exists()]
    if not todo:
        print("Every computed frame already has coordinates.")
        return 0

    work = outdir / ".coords_work"
    work.mkdir(exist_ok=True)
    lines = [
        f"set CO_PRMTOP {_tcl(Path(prmtop).resolve())}",
        f"set CO_NC {_tcl(Path(traj).resolve())}",
        f"set CO_DIR {_tcl(outdir.resolve())}",
        f"set CO_FRAMES [list {' '.join(map(str, todo))}]",
        f"set CO_RADIUS {args.radius}",
    ]
    scene = outdir / SCENE_PDB
    if scene.exists():
        keys = work / "keys.txt"
        keys.write_text("".join(
            f"{a.segid} {a.resid} {a.atom_name}\n" for a in read_pruned_pdb(scene)
        ))
        lines.append(f"set CO_KEYS_FILE {_tcl(keys.resolve())}")
        print(f"Existing scene of {sum(1 for _ in read_pruned_pdb(scene))} atoms")
    else:
        rows = pathsio.read_paths_csv(Path(args.rundir) / "paths.csv")
        seen = {}
        for row in rows:
            seen[(row.segid, row.resid, row.atom_name)] = True
        keys = work / "path_keys.txt"
        keys.write_text("".join(f"{s} {r} {n}\n" for s, r, n in seen))
        lines.append(f"set CO_PATH_KEYS {_tcl(keys.resolve())}")
        print(f"Building a scene around {len(seen)} path atoms (radius {args.radius:g} Å)")
    params = work / "params.tcl"
    params.write_text("\n".join(lines) + "\n")

    print(f"Writing coordinates for {len(todo)} frame(s) ...", flush=True)
    proc = subprocess.run(
        ["vmd", "-dispdev", "text", "-e", str(COORDS_TCL), "-args", str(params)],
        stdin=subprocess.DEVNULL, capture_output=True, text=True,
    )
    log = proc.stdout + proc.stderr
    (work / "vmd.log").write_text(log)
    written = [f for f in todo if (outdir / f"f{f:06d}.f32").exists()]
    if proc.returncode != 0 or len(written) != len(todo) or "COORDS) ERROR" in log:
        errors = [ln for ln in log.splitlines() if "ERROR" in ln][:5]
        print("ariadne coords: VMD did not finish; " + ("; ".join(errors) or
              f"see {work / 'vmd.log'}"), file=sys.stderr)
        return 3
    shutil.rmtree(work, ignore_errors=True)
    print(f"Wrote {len(written)} frame(s) to {outdir}")
    return 0
