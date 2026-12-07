"""The `ariadne linkmap` subcommand: how strongly residues are linked, frame by frame.

The best path of a frame says which way the coupling went; it does not say
which other links were almost as good. For every pair of residues that any
best path visits, this finds in every frame the strongest single edge of
pathcore's graph between them (the largest decay factor eps over their atom
pairs) and summarises it over the run. A pair that is strongly linked in most
frames but rarely on the best path is a redundant route; a pair that is on
the path but weakly linked is a bottleneck.

The edges are pathcore's own (calcoupling.cpp, gengraph.cpp, pathcore.cpp):

* nodes: heavy atoms within |DA|/2 + procut of the donor-acceptor midpoint
  (per frame), coordinates rounded to 0.001 A as the plugin writes them;
* covalent pairs: eps = epsc;
* hydrogen-bond pairs: eps = epsh exp(-exph (R - r0h)); an H-bond with
  eps > 1 is dropped and the pair is treated like any other;
* any other pair with R <= tscut: eps = epsts exp(-expts (R - r0ts)), dropped
  if eps > 1.

Covalent and hydrogen-bond pairs are not stored by a run, so this recomputes
them the way the plugin does (linkmap.tcl): per frame, the donor + acceptor +
bridge selection is written to PDB and reloaded, `measure hbonds hcut hang`
is run on it with hydrogens, and covalent pairs are the topology's bonds
between heavy atoms. Every step of every best path is checked against them
(an H-bond step must be an H-bond, a covalent step covalent, a through-space
step neither, and its eps must equal what pathcore used); a run that fails
the check gets no map.

Writes RUNDIR/linkmap.json.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import shutil
import subprocess
import sys
from pathlib import Path

from . import analysis
from .geometry import read_scene
from .nodestats import _BlockSums, _resample_plan
from .parse import read_pruned_pdb
from .runstats import N_BOOT, SEED, _percentile
from .view import ViewError, discover_run

__all__ = ["main", "build_map", "LINKMAP_JSON"]

LINKMAP_TCL = Path(__file__).resolve().parent / "linkmap.tcl"
LINKMAP_JSON = "linkmap.json"
TOP_ATOM_PAIRS = 3
_LN10 = math.log(10.0)
_CODE = {"c": 0, "h": 1, "t": 2}


def read_pairs(path: Path) -> tuple[list[tuple[int, int]], dict[int, set], list[int], list[int]]:
    covalent: list[tuple[int, int]] = []
    hbonds: dict[int, set] = {}
    donor: list[int] = []
    acceptor: list[int] = []
    for line in path.read_text().splitlines():
        f = line.split()
        if not f:
            continue
        if f[0] == "C":
            v = list(map(int, f[1:]))
            covalent = [tuple(sorted(v[k:k + 2])) for k in range(0, len(v), 2)]
        elif f[0] == "D":
            donor = list(map(int, f[1:]))
        elif f[0] == "A":
            acceptor = list(map(int, f[1:]))
        elif f[0] == "H":
            v = list(map(int, f[2:]))
            hbonds[int(f[1])] = {tuple(sorted(v[k:k + 2])) for k in range(0, len(v), 2)}
    return covalent, hbonds, donor, acceptor


def _log10_eps(code: str, r: float, p: dict) -> float:
    if code == "c":
        return math.log10(p["epsc"])
    if code == "h":
        return math.log10(p["epsh"]) - p["exph"] * (r - p["r0h"]) / _LN10
    return math.log10(p["epsts"]) - p["expts"] * (r - p["r0ts"]) / _LN10


def _edge(i: int, j: int, r: float, cov: set, hb: set, p: dict) -> tuple[str, float] | None:
    """pathcore's edge between atoms i and j at distance r, or None."""
    pair = (i, j) if i < j else (j, i)
    if pair in cov:
        return "c", _log10_eps("c", r, p)
    if pair in hb:
        le = _log10_eps("h", r, p)
        if le <= 0.0:
            return "h", le
        # eps > 1: pathcore drops the H-bond and treats the pair as any other
    if r > p["tscut"]:
        return None
    le = _log10_eps("t", r, p)
    return ("t", le) if le <= 0.0 else None


def build_map(rundir: Path, pairs_file: Path, block_ns: float = 5.0) -> dict:
    rundir = Path(rundir)
    state = analysis.load_state(rundir, {}, block_ns)
    params = state["run"]["params"]
    keys = ("epsc", "epsh", "exph", "r0h", "epsts", "expts", "r0ts", "tscut", "procut")
    missing = [k for k in keys if params.get(k) is None]
    if missing:
        return {"error": f"run.json params lack {', '.join(missing)}"}
    p = {k: float(params[k]) for k in keys}
    scene = read_scene(rundir / "coords")
    if scene is None:
        return {"error": "no coordinate store (coords/scene.pdb)"}
    covalent, hbonds, donor, acceptor = read_pairs(pairs_file)
    if len(donor) != 1 or len(acceptor) != 1:
        return {"error": f"donor has {len(donor)} and acceptor {len(acceptor)} heavy atoms in the "
                         "scene; the per-frame atom sphere is defined here for one of each only"}
    cov = set(covalent)
    atoms = state["atoms"]
    t_by_frame = {row[0]: row[2] for row in state["frames"] if row[3] == 0 and row[2]}
    frames = sorted(int(f) for f in state["paths"] if int(f) in t_by_frame)
    missing_hb = [f for f in frames if f not in hbonds]
    if missing_hb:
        return {"error": f"{len(missing_hb)} frame(s) have no hydrogen-bond list (first {missing_hb[0]})"}

    def res_key(segid, resid) -> str:
        return f"{segid}:{resid}"

    # residues any best path visits, and their scene atoms
    path_res: list[str] = []
    for f in frames:
        for aid in state["paths"][str(f)][0]:
            rk = res_key(atoms[aid][4], atoms[aid][2])
            if rk not in path_res:
                path_res.append(rk)
    res_atoms = {rk: list(scene.residues.get(rk, [])) for rk in path_res}
    res_atoms = {rk: v for rk, v in res_atoms.items() if v}
    res_list = [r["key"] for r in state["residues"] if r["key"] in res_atoms]   # path order
    atom_res = {i: rk for rk, v in res_atoms.items() for i in v}

    n = len(frames)
    # per residue pair: per-frame strongest log10 eps (None = no edge), type,
    # atom pair, and whether the best path steps between the two residues
    best: dict[tuple[str, str], list] = {}
    check = {"steps": 0, "bad": []}
    for pos, f in enumerate(frames):
        xyz = scene.read(f)
        xyz = [round(v, 3) for v in xyz]

        def pt(i):
            return (xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2])

        d, a = pt(donor[0]), pt(acceptor[0])
        centre = tuple((d[k] + a[k]) / 2 for k in range(3))
        radcut = math.dist(centre, a) + p["procut"]
        hb = hbonds[f]

        # check the best path's steps against the recomputed lists
        ids, codes = state["paths"][str(f)]
        for k in range(1, len(ids)):
            i = scene.index.get(atoms[ids[k - 1]][0])
            j = scene.index.get(atoms[ids[k]][0])
            pair = (i, j) if i < j else (j, i)
            code = codes[k]
            ok = ((code == "c" and pair in cov) or
                  (code == "h" and pair in hb and pair not in cov) or
                  (code == "t" and pair not in cov and pair not in hb))
            e = _edge(i, j, math.dist(pt(i), pt(j)), cov, hb, p)
            if not ok or e is None or e[0] != code:
                check["bad"].append([f, atoms[ids[k - 1]][0], atoms[ids[k]][0], code,
                                     None if e is None else e[0]])
            check["steps"] += 1

        inside = {}
        for rk in res_list:
            v = [i for i in res_atoms[rk] if math.dist(pt(i), centre) <= radcut]
            if v:
                c = tuple(sum(pt(i)[k] for i in v) / len(v) for k in range(3))
                inside[rk] = (v, c, max(math.dist(pt(i), c) for i in v))
        rks = list(inside)
        path_pairs = set()
        for k in range(1, len(ids)):
            ra = res_key(atoms[ids[k - 1]][4], atoms[ids[k - 1]][2])
            rb = res_key(atoms[ids[k]][4], atoms[ids[k]][2])
            if ra != rb:
                path_pairs.add((ra, rb) if res_list.index(ra) < res_list.index(rb) else (rb, ra))
        for x in range(len(rks)):
            va, ca, ra_ = inside[rks[x]]
            for y in range(x + 1, len(rks)):
                vb, cb, rb_ = inside[rks[y]]
                key = (rks[x], rks[y])
                near = math.dist(ca, cb) <= ra_ + rb_ + p["tscut"]
                top = None
                if near:
                    for i in va:
                        pi = pt(i)
                        for j in vb:
                            e = _edge(i, j, math.dist(pi, pt(j)), cov, hb, p)
                            if e is not None and (top is None or e[1] > top[1]):
                                top = (e[0], e[1], i, j)
                else:   # no through-space edge possible; covalent/H-bond pairs only
                    for i in va:
                        for j in vb:
                            pair = (i, j) if i < j else (j, i)
                            if pair in cov or pair in hb:
                                e = _edge(i, j, math.dist(pt(i), pt(j)), cov, hb, p)
                                if e is not None and (top is None or e[1] > top[1]):
                                    top = (e[0], e[1], i, j)
                if top is None and key not in path_pairs:
                    continue
                rec = best.setdefault(key, [None] * n)
                rec[pos] = (top, key in path_pairs)
    if check["bad"]:
        return {"error": f"{len(check['bad'])} of {check['steps']} best-path steps do not match the "
                         f"recomputed bond lists (first: {check['bad'][0]})", "check": check}

    # ---- summaries -----------------------------------------------------------
    stats = state.get("stats") or {}
    b = stats.get("block_frames")
    ok_frames = sorted(t_by_frame)
    ci_note = None
    if not stats.get("ci95") or not b:
        ci_note = stats.get("series_note") or "The run's statistics have no intervals."
    elif frames != ok_frames:
        ci_note = "Some frames have no path, so the series has gaps and no intervals are given."
    rng_plans = None
    if ci_note is None:
        rng = random.Random(SEED)
        rng_plans = [_resample_plan(n, b, rng) for _ in range(N_BOOT)]

    out_pairs = []
    for (ra, rb), rec in best.items():
        linked = [0.0] * n
        lval = [0.0] * n
        used = 0
        types = {"c": 0, "h": 0, "t": 0}
        atom_pairs: dict[tuple[int, int], list] = {}
        vals = []
        for pos, item in enumerate(rec):
            if item is None:
                continue
            top, on_path = item
            used += on_path
            if top is None:
                continue
            code, le, i, j = top
            linked[pos] = 1.0
            lval[pos] = le
            vals.append(le)
            types[code] += 1
            ap = atom_pairs.setdefault((i, j), [0, 0.0])
            ap[0] += 1
            ap[1] += le
        n_linked = len(vals)
        if n_linked == 0:
            continue
        vals.sort()
        row = {
            "a": ra, "b": rb,
            "n_linked": n_linked,
            "linked": n_linked / n,
            "mean": math.fsum(vals) / n_linked,
            "p10": _percentile(vals, 0.10), "p50": _percentile(vals, 0.50),
            "p90": _percentile(vals, 0.90),
            "types": {k: v / n_linked for k, v in types.items()},
            "path": used / n,
            "atoms": [[scene.keys[i], scene.keys[j], c / n_linked, s / c]
                      for (i, j), (c, s) in sorted(atom_pairs.items(), key=lambda kv: -kv[1][0])
                      [:TOP_ATOM_PAIRS]],
            "ci95": None,
        }
        if rng_plans is not None and n_linked >= b:
            s_l, s_v = _BlockSums(linked, b), _BlockSums(lval, b)
            means, links = [], []
            for starts, ls, ll in rng_plans:
                get = _getter(starts)
                k = s_l.total(starts, get, ls, ll)
                links.append(k / n)
                if k > 0.5:
                    means.append(s_v.total(starts, get, ls, ll) / k)
            links.sort()
            ci = {"linked": [_percentile(links, 0.025), _percentile(links, 0.975)], "mean": None}
            if len(means) >= 0.95 * N_BOOT:
                means.sort()
                ci["mean"] = [_percentile(means, 0.025), _percentile(means, 0.975)]
            row["ci95"] = ci
        out_pairs.append(row)
    out_pairs.sort(key=lambda r: (res_list.index(r["a"]), res_list.index(r["b"])))
    return {
        "version": 1,
        "n": n, "residues": res_list, "pairs": out_pairs,
        "params": p, "check": {"steps": check["steps"], "bad": 0},
        "ci_note": ci_note, "n_boot": N_BOOT, "seed": SEED, "block_frames": b,
        "block_ns": block_ns,
    }


def _getter(starts):
    from operator import itemgetter
    if len(starts) > 1:
        return itemgetter(*starts)
    return lambda xs, s=starts: [xs[s[0]]] if s else []


def _tcl(value: object) -> str:
    return "{" + str(value) + "}"


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ariadne linkmap",
        description="Strongest single link between every pair of path residues, per frame.",
    )
    parser.add_argument("rundir", type=Path)
    parser.add_argument("-p", "--prmtop", type=Path, default=None)
    parser.add_argument("-y", "--trajectory", type=Path, default=None)
    parser.add_argument("--block-ns", type=float, default=5.0,
                        help="bootstrap block length in ns (default 5, as the report)")
    parser.add_argument("--keep-pairs", action="store_true",
                        help="keep the recomputed bond lists (linkmap_pairs.txt)")
    return parser


def main(argv: list[str]) -> int:
    args = build_parser().parse_args(argv)
    rundir = Path(args.rundir)
    try:
        run = discover_run(rundir, require_raw=False)
    except ViewError as exc:
        print(f"ariadne linkmap: {exc}", file=sys.stderr)
        return 1
    prmtop = args.prmtop or run.prmtop
    traj = args.trajectory or run.trajectory
    for label, path in (("topology", prmtop), ("trajectory", traj)):
        if not Path(path).exists():
            print(f"ariadne linkmap: {label} not found: {path}; pass -p/-y", file=sys.stderr)
            return 1
    if shutil.which("vmd") is None:
        print("ariadne linkmap: vmd is not on PATH", file=sys.stderr)
        return 1
    scene_pdb = rundir / "coords" / "scene.pdb"
    if not scene_pdb.exists():
        print("ariadne linkmap: no coords/scene.pdb; run `ariadne coords` first", file=sys.stderr)
        return 1
    meta = json.loads((rundir / "run.json").read_text())
    prm = meta.get("params", {})
    bridge = meta.get("effective_bridge") or prm.get("bridge")
    state = analysis.load_state(rundir, {}, args.block_ns)
    frames = sorted(int(f) for f in state["paths"])

    work = rundir / ".linkmap_work"
    work.mkdir(exist_ok=True)
    keys = work / "keys.txt"
    keys.write_text("".join(f"{a.segid} {a.resid} {a.atom_name}\n"
                            for a in read_pruned_pdb(scene_pdb)))
    pairs = work / "pairs.txt"
    (work / "params.tcl").write_text("\n".join([
        f"set LM_PRMTOP {_tcl(Path(prmtop).resolve())}",
        f"set LM_NC {_tcl(Path(traj).resolve())}",
        f"set LM_FRAMES [list {' '.join(map(str, frames))}]",
        f"set LM_DONOR {_tcl(prm['donor'])}",
        f"set LM_ACCEPTOR {_tcl(prm['acceptor'])}",
        f"set LM_BRIDGE {_tcl(bridge)}",
        f"set LM_HCUT {float(prm.get('hcut', 3.0))}",
        f"set LM_HANG {float(prm.get('hang', 30.0))}",
        f"set LM_KEYS_FILE {_tcl(keys.resolve())}",
        f"set LM_WORK {_tcl(work.resolve())}",
        f"set LM_OUT {_tcl(pairs.resolve())}",
    ]) + "\n")
    print(f"Recomputing bond lists for {len(frames)} frame(s) with VMD ...", flush=True)
    proc = subprocess.run(
        ["vmd", "-dispdev", "text", "-e", str(LINKMAP_TCL), "-args", str(work / "params.tcl")],
        stdin=subprocess.DEVNULL, capture_output=True, text=True,
    )
    log = proc.stdout + proc.stderr
    (work / "vmd.log").write_text(log)
    if proc.returncode != 0 or "LINKMAP) DONE" not in log or "LINKMAP) ERROR" in log:
        errors = [ln for ln in log.splitlines() if "ERROR" in ln][:5]
        print("ariadne linkmap: VMD did not finish; " + ("; ".join(errors) or
              f"see {work / 'vmd.log'}"), file=sys.stderr)
        return 3
    print("Building the map ...", flush=True)
    result = build_map(rundir, pairs, args.block_ns)
    if "error" in result:
        print(f"ariadne linkmap: {result['error']}", file=sys.stderr)
        return 4
    out = rundir / LINKMAP_JSON
    out.write_text(json.dumps(result, separators=(",", ":")))
    if args.keep_pairs:
        shutil.copyfile(pairs, rundir / "linkmap_pairs.txt")
    shutil.rmtree(work, ignore_errors=True)
    print(f"Wrote {out}: {len(result['pairs'])} residue pairs over {result['n']} frames; "
          f"all {result['check']['steps']} best-path steps match the recomputed bond lists.")
    return 0
