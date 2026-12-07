"""Per-residue and per-atom statistics of the best paths, standard library only.

For every residue and atom that any best path visits, over the frames whose
step costs were rebuilt (stepcost.py), this gives:

use        share of frames whose best path visits it
use_t2     its share of sum(T_DA^2) over those frames: how much of the rate
           comes from frames whose path visits it
delta      mean log10 T_DA of frames whose path visits it minus that of
           frames whose path does not (an association within this
           trajectory, not the effect of removing it)
bottleneck share of frames whose weakest step (most negative log10 eps) has
           it at one end
worst      mean log10 eps of the weakest step touching it, over the frames
           that visit it (conditional on being used, so it is biased towards
           the geometries in which the path chose it)
inside     mean summed log10 eps of the steps with both ends inside the
           residue (residues only), over the frames that visit it

The donor and acceptor residues (and the first and last path atoms) are on
every path and are left out.

95% intervals use the same circular moving-block bootstrap as runstats
(blocks of the run's block length, fixed seed, percentile intervals). They are
given only when the run's own statistics have intervals (a finished, evenly
spaced, gap-free series) and every frame has step costs; otherwise `ci_note`
says why. As in runstats, they describe sampling noise within this one
trajectory, not differences between independent replicas. delta gets no
interval when fewer than one block of frames visit, or do not visit, the node.
"""

from __future__ import annotations

import math
import random
from operator import itemgetter

from .runstats import N_BOOT, SEED, _percentile

__all__ = ["node_stats", "ATOM_CI_MIN_USE"]

ATOM_CI_MIN_USE = 0.05     # atoms on fewer paths than this get no intervals


def _resample_plan(n: int, b: int, rng: random.Random) -> tuple[list[int], int, int]:
    """Block starts of one resample, as runstats.circular_block_indices draws
    them: full blocks of b, the last one cut to fill n. Returns (starts of the
    full blocks, start of the last block, its length)."""
    starts = []
    filled = 0
    while filled < n:
        starts.append(rng.randrange(n))
        filled += b
    last_len = n - b * (len(starts) - 1)
    return starts[:-1], starts[-1], last_len


class _BlockSums:
    """Sums of a per-frame series over circular blocks, in O(1) per block."""

    def __init__(self, v: list[float], b: int) -> None:
        n = len(v)
        prefix = [0.0]
        for x in v + v:
            prefix.append(prefix[-1] + x)
        self.prefix = prefix
        self.full = [prefix[s + b] - prefix[s] for s in range(n)] if b <= n else None

    def total(self, starts, getter, last_start: int, last_len: int) -> float:
        s = math.fsum(getter(self.full)) if starts else 0.0
        return s + self.prefix[last_start + last_len] - self.prefix[last_start]


def node_stats(state: dict, steps: dict) -> dict:
    """Statistics per residue and per atom; see the module docstring.

    state: the dashboard state (atoms, paths, frames, residues, stats).
    steps: stepcost.step_costs(...) output.
    """
    if not steps or steps.get("error") or not steps.get("frames"):
        return {"error": "no step costs"}
    atoms = state["atoms"]
    t_by_frame = {row[0]: row[2] for row in state["frames"] if row[3] == 0 and row[2]}
    frames = sorted(int(f) for f in steps["frames"] if int(f) in t_by_frame)
    n = len(frames)
    if n == 0:
        return {"error": "no frames with step costs"}

    def res_of(aid: int) -> str:
        a = atoms[aid]
        return f"{a[4]}:{a[2]}"

    ends_res: set[str] = set()
    ends_atom: set[int] = set()
    for f in frames:
        ids = state["paths"][str(f)][0]
        ends_atom.update((ids[0], ids[-1]))
        ends_res.update((res_of(ids[0]), res_of(ids[-1])))

    # per-frame indicators and values
    t2 = [t_by_frame[f] ** 2 for f in frames]
    y = [math.log10(t_by_frame[f]) for f in frames]
    used: dict[tuple[str, object], list[int]] = {}       # node -> positions
    bott: dict[tuple[str, object], list[int]] = {}
    worst: dict[tuple[str, object], list[float]] = {}
    inside: dict[str, list[float]] = {}
    for pos, f in enumerate(frames):
        ids = state["paths"][str(f)][0]
        c = steps["frames"][str(f)]["c"]
        w = min(range(len(c)), key=lambda i: c[i])        # step w joins ids[w], ids[w+1]
        nodes_here: set = set()
        worst_here: dict = {}
        inside_here: dict[str, float] = {}
        for i, cost in enumerate(c):
            a, b = ids[i], ids[i + 1]
            ra, rb = res_of(a), res_of(b)
            touched = {("atom", a), ("atom", b), ("res", ra), ("res", rb)}
            for node in touched:
                if node not in worst_here or cost < worst_here[node]:
                    worst_here[node] = cost
            if ra == rb:
                inside_here[ra] = inside_here.get(ra, 0.0) + cost
            if i == w:
                for node in touched:
                    bott.setdefault(node, []).append(pos)
        for aid in ids:
            nodes_here.add(("atom", aid))
            nodes_here.add(("res", res_of(aid)))
        for node in nodes_here:
            used.setdefault(node, []).append(pos)
            worst.setdefault(node, []).append(worst_here[node])
            if node[0] == "res":
                inside.setdefault(node[1], []).append(inside_here.get(node[1], 0.0))

    sum_t2 = math.fsum(t2)
    sum_y = math.fsum(y)

    def point(node) -> dict:
        pos = used[node]
        u = len(pos)
        u_t2 = math.fsum(t2[p] for p in pos)
        u_y = math.fsum(y[p] for p in pos)
        out = {
            "n_used": u,
            "use": u / n,
            "use_t2": u_t2 / sum_t2,
            "delta": (u_y / u - (sum_y - u_y) / (n - u)) if 0 < u < n else None,
            "bottleneck": len(bott.get(node, [])) / n,
            "worst": math.fsum(worst[node]) / u,
        }
        if node[0] == "res":
            out["inside"] = math.fsum(inside[node[1]]) / u
        return out

    residues, atom_rows = {}, {}
    for node in used:
        kind, key = node
        if kind == "res" and key not in ends_res:
            residues[key] = point(node)
        elif kind == "atom" and key not in ends_atom:
            atom_rows[str(key)] = point(node)

    result = {
        "n": n, "residues": residues, "atoms": atom_rows,
        "excluded_residues": sorted(ends_res),
        "ci_note": None, "n_boot": N_BOOT, "seed": SEED,
        "atom_ci_min_use": ATOM_CI_MIN_USE,
    }

    # ---- intervals ---------------------------------------------------------
    stats = state.get("stats") or {}
    b = stats.get("block_frames")
    ok_frames = sorted(t_by_frame)
    if not stats.get("ci95") or not b:
        result["ci_note"] = stats.get("series_note") or "The run's statistics have no intervals."
        return result
    if frames != ok_frames:
        result["ci_note"] = (f"{len(ok_frames) - n} frame(s) have no step costs, so the "
                             "series has gaps and no intervals are given.")
        return result
    result["block_frames"] = b

    def indicator(pos: list[int]) -> list[float]:
        v = [0.0] * n
        for p in pos:
            v[p] = 1.0
        return v

    tot_t2 = _BlockSums(t2, b)
    tot_y = _BlockSums(y, b)
    targets = [("res", k) for k in residues] + \
              [("atom", int(k)) for k, r in atom_rows.items() if r["use"] >= ATOM_CI_MIN_USE]
    sums = {}
    for node in targets:
        ind = indicator(used[node])
        sums[node] = (
            _BlockSums(ind, b),
            _BlockSums([i * v for i, v in zip(ind, t2)], b),
            _BlockSums([i * v for i, v in zip(ind, y)], b),
            _BlockSums(indicator(bott.get(node, [])), b),
        )
    boots = {node: {"use": [], "use_t2": [], "delta": [], "bottleneck": []} for node in targets}
    rng = random.Random(SEED)
    for _ in range(N_BOOT):
        starts, ls, ll = _resample_plan(n, b, rng)
        get = itemgetter(*starts) if len(starts) > 1 else (lambda xs, s=starts: [xs[s[0]]] if s else [])
        all_t2 = tot_t2.total(starts, get, ls, ll)
        all_y = tot_y.total(starts, get, ls, ll)
        for node in targets:
            s_u, s_t2, s_y, s_b = sums[node]
            u = s_u.total(starts, get, ls, ll)
            bt = boots[node]
            bt["use"].append(u / n)
            bt["use_t2"].append(s_t2.total(starts, get, ls, ll) / all_t2)
            bt["bottleneck"].append(s_b.total(starts, get, ls, ll) / n)
            if 0.5 < u < n - 0.5:
                uy = s_y.total(starts, get, ls, ll)
                bt["delta"].append(uy / u - (all_y - uy) / (n - u))
    for node in targets:
        row = residues[node[1]] if node[0] == "res" else atom_rows[str(node[1])]
        ci = {}
        for k, v in boots[node].items():
            if k == "delta" and (min(row["n_used"], n - row["n_used"]) < b
                                 or len(v) < 0.95 * N_BOOT):
                # fewer than one block of frames on one side: the resamples
                # hold too few independent stretches for an interval
                ci[k] = None
                continue
            v.sort()
            ci[k] = [_percentile(v, 0.025), _percentile(v, 0.975)]
        row["ci95"] = ci
    return result
