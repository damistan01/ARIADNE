"""The `ariadne compare` subcommand: two finished runs side by side.

Run A is the reference (e.g. wild type) and run B the variant (e.g. a
mutant); every difference is B minus A and every ratio is B over A. Both runs
must use the same donor, acceptor and Pathways parameters, and each must be a
finished, gap-free, evenly spaced series (the conditions under which
`runstats.summarise` gives intervals).

Statistics
----------
Each run is one trajectory, so frames are correlated and the two runs are
independent of each other. Intervals come from a circular moving-block
bootstrap of each run separately (run A with seed SEED, run B with seed
SEED + 1, so their resamples are independent), N_BOOT resamples, percentile
95% intervals, repeated at several block lengths. A difference "holds" at a
block length when its interval there excludes the null value (0 for a
difference, 1 for a ratio). Families of many tests (residue occupancy, the
identity of the worst step) also get a two-sided bootstrap p-value at the main
block length, 2 * min(P(d* <= 0), P(d* >= 0)), Holm-corrected within the
family.

Every statistic is a function of per-run means of per-frame columns, so a
resample is computed from block sums of prefix sums instead of indexing every
frame; the blocks drawn are exactly those of `runstats.circular_block_indices`
with the same generator.

Coupling at equal distance: ordinary least squares log10 T = a + b R + c g
over both runs pooled, with g = 0 for A and 1 for B and R the donor-acceptor
distance of the frame; c is the difference in log10 T at equal R (a common-slope
ANCOVA). It needs coordinates for every frame of both runs.

Step costs come from `stepcost`, which only decomposes the plugin's T_DA and
checks that the parts add up; no coupling is computed here.

Every interval describes sampling noise within these two trajectories. One
trajectory per system cannot show how much a replica would differ.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path

from . import analysis, geometry, runstats, stepcost
from .labels import parse_aliases

__all__ = ["CompareError", "compare_runs", "export_html", "build_parser", "main",
           "MAIN_BLOCK_NS", "CHECK_BLOCKS_NS", "TEST_MIN_SHARE", "ALPHA", "TRIM_TOP"]

# Main bootstrap block length (ns), the same default as the run report, and the
# block lengths every interval is repeated at. Shown on the page; set with
# --block-ns and --check-blocks-ns.
MAIN_BLOCK_NS = 5.0
CHECK_BLOCKS_NS = (2.0, 10.0)
# A residue (or worst step) is tested when it is on the best path in at least
# this share of frames of either run.
TEST_MIN_SHARE = 0.10
ALPHA = 0.05
# Tail sensitivity: <T^2> ratio after dropping this share of each run's
# strongest frames (point estimate only).
TRIM_TOP = 0.05

N_BOOT = runstats.N_BOOT
SEED = runstats.SEED
_CODE_NAME = {"c": "covalent", "h": "H-bond", "t": "through-space"}


class CompareError(ValueError):
    """The two runs cannot be compared; the message says why."""


# ---------------------------------------------------------------- per-run data


def _run_columns(outdir: Path, aliases: dict[str, str], block_ns: float) -> dict:
    """The run's state plus per-frame columns, in frame order."""
    state = analysis.load_state(outdir, aliases, block_ns)
    stats = state["stats"]
    name = state["run"]["name"]
    if state["run"]["status"] != "finished":
        raise CompareError(f"{name}: the run has not finished")
    if stats.get("ci95") is None:
        raise CompareError(f"{name}: {stats.get('series_note') or 'no intervals'}")
    rows = [r for r in state["frames"] if r[3] == 0]
    frames = [r[0] for r in rows]
    t = [r[2] for r in rows]
    if len(frames) != stats["n"]:
        raise CompareError(f"{name}: frame table and statistics disagree")
    atoms = state["atoms"]
    res_label = {r["key"]: r["label"] for r in state["residues"]}
    res_name = {r["key"]: r["resname"] for r in state["residues"]}

    on_path: list[set[str]] = []
    n_steps, n_h, n_t = [], [], []
    for f in frames:
        ids, codes = state["paths"][str(f)]
        on_path.append({geometry.residue_key(atoms[a][4], atoms[a][2]) for a in ids})
        n_steps.append(len(ids) - 1)
        n_h.append(codes.count("h"))
        n_t.append(codes.count("t"))

    # Step costs and distances need coordinates of every frame.
    steps = None
    steps_note = None
    coords = Path(outdir) / "coords"
    if not (coords / "scene.pdb").exists():
        steps_note = f"{name}: no stored coordinates"
    else:
        scene = geometry.read_scene(coords)
        sc = stepcost.step_costs(scene, state, state["run"]["params"])
        if "error" in sc:
            steps_note = f"{name}: {sc['error']}"
        elif sc["failed"]:
            steps_note = (f"{name}: step costs failed the T_DA check in "
                          f"{len(sc['failed'])} frame(s), e.g. frame {sc['failed'][0][0]}: "
                          f"{sc['failed'][0][1]}")
        elif len(sc["frames"]) != len(frames):
            steps_note = (f"{name}: coordinates cover {len(sc['frames'])} of "
                          f"{len(frames)} frames")
        else:
            steps = sc
    cols = {"frames": frames, "t": t, "y": [math.log10(v) for v in t],
            "on_path": on_path, "n_steps": n_steps, "n_h": n_h, "n_t": n_t}
    if steps is not None:
        cost = {"c": [], "h": [], "t": []}
        worst_cost, worst_id, r_da = [], [], []
        for f in frames:
            ids, codes = state["paths"][str(f)]
            c = steps["frames"][str(f)]["c"]
            for code in cost:
                cost[code].append(math.fsum(v for v, k in zip(c, codes[1:]) if k == code))
            k = min(range(len(c)), key=lambda i: c[i])
            a, b = atoms[ids[k]], atoms[ids[k + 1]]
            ra = geometry.residue_key(a[4], a[2])
            rb = geometry.residue_key(b[4], b[2])
            worst_cost.append(c[k])
            worst_id.append(f"{ra}>{rb}>{codes[k + 1]}")
            r_da.append(steps["frames"][str(f)]["r_da"])
        cols.update({"cost_c": cost["c"], "cost_h": cost["h"], "cost_t": cost["t"],
                     "worst_cost": worst_cost, "worst_id": worst_id, "r_da": r_da})
    return {"state": state, "cols": cols, "steps_note": steps_note,
            "res_label": res_label, "res_name": res_name,
            "max_step_error": steps["max_error"] if steps else None}


def _check_compatible(a: dict, b: dict) -> list[str]:
    """Raise if the runs are not the same calculation; return residue renames."""
    pa, pb = a["state"]["run"]["params"], b["state"]["run"]["params"]
    differ = sorted(k for k in set(pa) | set(pb) if pa.get(k) != pb.get(k))
    if differ:
        raise CompareError("the runs differ in Pathways parameters: " + ", ".join(
            f"{k} ({pa.get(k)!r} vs {pb.get(k)!r})" for k in differ))
    renamed = []
    for key in sorted(set(a["res_name"]) & set(b["res_name"]), key=_res_sort):
        if a["res_name"][key] != b["res_name"][key]:
            renamed.append(f"{key} {a['res_name'][key]}/{b['res_name'][key]}")
    return renamed


def _res_sort(key: str):
    seg, _, resid = key.rpartition(":")
    return (seg, int(resid))


# ---------------------------------------------------------------- bootstrap


def block_starts(n: int, b: int, rng: random.Random) -> list[tuple[int, int]]:
    """(start, length) of the blocks of one circular moving-block resample.

    Draws from `rng` exactly as `runstats.circular_block_indices` does, and
    covers the same positions in the same order.
    """
    out = []
    left = n
    while left > 0:
        s = rng.randrange(n)
        out.append((s, min(b, left)))
        left -= b
    return out


class _Means:
    """Means of per-frame columns over resamples, from circular prefix sums."""

    def __init__(self, columns: dict[str, list[float]]) -> None:
        self.n = len(next(iter(columns.values())))
        self.prefix = {}
        for name, v in columns.items():
            if len(v) != self.n:
                raise ValueError(f"column {name} has {len(v)} values, not {self.n}")
            p = [0.0]
            acc = 0.0
            for x in v + v:           # doubled, so a block may wrap around
                acc += x
                p.append(acc)
            self.prefix[name] = p

    def full(self) -> dict[str, float]:
        return {k: p[self.n] / self.n for k, p in self.prefix.items()}

    def resample(self, blocks: list[tuple[int, int]]) -> dict[str, float]:
        return {k: sum(p[s + ln] - p[s] for s, ln in blocks) / self.n
                for k, p in self.prefix.items()}


def _columns_for_means(run: dict, residues: list[str], worst_ids: list[str],
                       y0: float, r0: float | None) -> dict[str, list[float]]:
    """Per-frame columns whose means give every compared statistic.

    y and R are centred on constants (run A's means) so that variances and
    covariances from mean products do not lose precision.
    """
    c = run["cols"]
    y = [v - y0 for v in c["y"]]
    out = {"y": y, "y2": [v * v for v in y], "t": c["t"], "t2": [v * v for v in c["t"]],
           "n_steps": [float(v) for v in c["n_steps"]],
           "n_h": [float(v) for v in c["n_h"]], "n_t": [float(v) for v in c["n_t"]]}
    for key in residues:
        out["occ:" + key] = [1.0 if key in s else 0.0 for s in c["on_path"]]
    if r0 is not None:
        r = [v - r0 for v in c["r_da"]]
        out.update({"r": r, "r2": [v * v for v in r], "ry": [u * v for u, v in zip(r, y)],
                    "cost_c": c["cost_c"], "cost_h": c["cost_h"], "cost_t": c["cost_t"],
                    "worst_cost": c["worst_cost"]})
        for wid in worst_ids:
            out["worst:" + wid] = [1.0 if w == wid else 0.0 for w in c["worst_id"]]
    return out


def _per_run(m: dict[str, float], n: int, y0: float, has_r: bool) -> dict[str, float]:
    """Statistics of one run from its column means."""
    var_y = (m["y2"] - m["y"] ** 2) * n / (n - 1)
    out = {"mean_log10_T": m["y"] + y0, "log10_mean_T": math.log10(m["t"]),
           "log10_mean_T2": math.log10(m["t2"]), "coherence": m["t"] ** 2 / m["t2"],
           "sd_log10_T": math.sqrt(max(var_y, 0.0)),
           "n_steps": m["n_steps"], "n_h": m["n_h"], "n_t": m["n_t"]}
    if has_r:
        sxx = (m["r2"] - m["r"] ** 2) * n
        sxy = (m["ry"] - m["r"] * m["y"]) * n
        out.update({"sxx": sxx, "sxy": sxy, "slope": sxy / sxx, "r_mean": m["r"],
                    "y_mean_c": m["y"], "cost_c": m["cost_c"], "cost_h": m["cost_h"],
                    "cost_t": m["cost_t"], "worst_cost": m["worst_cost"]})
    for k, v in m.items():
        if k.startswith(("occ:", "worst:")):
            out[k] = v
    return out


def _differences(a: dict, b: dict, r0: float | None) -> dict[str, float]:
    """B minus A (log10 ratios for the coupling averages)."""
    out = {
        "log10_ratio_mean_T2": b["log10_mean_T2"] - a["log10_mean_T2"],
        "log10_ratio_mean_T": b["log10_mean_T"] - a["log10_mean_T"],
        "diff_mean_log10_T": b["mean_log10_T"] - a["mean_log10_T"],
        "diff_coherence": b["coherence"] - a["coherence"],
        "diff_sd_log10_T": b["sd_log10_T"] - a["sd_log10_T"],
        "diff_n_steps": b["n_steps"] - a["n_steps"],
        "diff_n_h": b["n_h"] - a["n_h"],
        "diff_n_t": b["n_t"] - a["n_t"],
    }
    if r0 is not None:
        slope = (a["sxy"] + b["sxy"]) / (a["sxx"] + b["sxx"])
        out.update({
            "diff_r_da": b["r_mean"] - a["r_mean"],
            "effect_at_equal_r": (b["y_mean_c"] - slope * b["r_mean"])
            - (a["y_mean_c"] - slope * a["r_mean"]),
            "pooled_slope": slope,
            "slope_a": a["slope"], "slope_b": b["slope"],
            "diff_cost_c": b["cost_c"] - a["cost_c"],
            "diff_cost_h": b["cost_h"] - a["cost_h"],
            "diff_cost_t": b["cost_t"] - a["cost_t"],
            "diff_worst_cost": b["worst_cost"] - a["worst_cost"],
        })
    for k in a:
        if k.startswith(("occ:", "worst:")):
            out[k] = b[k] - a[k]
    return out


def _block_frames(run: dict, block_ns: float) -> int:
    """Block length in frames for this run; raises if it leaves < 10 blocks."""
    frames = run["cols"]["frames"]
    dt = run["state"]["run"]["dt_ps"]
    step_ps = (frames[1] - frames[0]) * dt
    b = max(1, round(block_ns * 1000.0 / step_ps))
    if len(frames) < 10 * b:
        raise CompareError(f"{run['state']['run']['name']}: {len(frames)} frames are fewer "
                           f"than 10 blocks of {block_ns:g} ns")
    return b


def _percentile(v: list[float], q: float) -> float:
    s = sorted(v)
    pos = q * (len(s) - 1)
    lo = math.floor(pos)
    hi = min(lo + 1, len(s) - 1)
    return s[lo] + (s[hi] - s[lo]) * (pos - lo)


def holm(pvals: list[float]) -> list[float]:
    """Holm step-down adjusted p-values, in the input order."""
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (m - rank) * pvals[i])
        adj[i] = min(1.0, running)
    return adj


# ---------------------------------------------------------------- comparison


def compare_runs(dir_a: Path, dir_b: Path, names: tuple[str, str], aliases: dict[str, str],
                 main_block_ns: float, check_blocks_ns: tuple[float, ...]) -> dict:
    """Everything the comparison page shows, as one JSON-able dict."""
    blocks_ns = sorted({main_block_ns, *check_blocks_ns})
    a = _run_columns(dir_a, aliases, main_block_ns)
    b = _run_columns(dir_b, aliases, main_block_ns)
    renamed = _check_compatible(a, b)
    has_r = a["steps_note"] is None and b["steps_note"] is None
    notes = [n for n in (a["steps_note"], b["steps_note"]) if n]
    if notes:
        notes.append("Distances, step costs and worst steps need step costs for every "
                     "frame of both runs, so those parts are left out.")

    n_a, n_b = len(a["cols"]["y"]), len(b["cols"]["y"])
    share = {}
    for run, n in ((a, n_a), (b, n_b)):
        counts: dict[str, int] = {}
        for s in run["cols"]["on_path"]:
            for key in s:
                counts[key] = counts.get(key, 0) + 1
        share[id(run)] = {k: v / n for k, v in counts.items()}
    all_res = sorted(set(share[id(a)]) | set(share[id(b)]), key=_res_sort)
    always = [k for k in all_res if share[id(a)].get(k) == 1.0 and share[id(b)].get(k) == 1.0]
    tested_res = [k for k in all_res if k not in always
                  and max(share[id(a)].get(k, 0), share[id(b)].get(k, 0)) >= TEST_MIN_SHARE]
    worst_share = {id(a): {}, id(b): {}}
    tested_worst: list[str] = []
    if has_r:
        for run, n in ((a, n_a), (b, n_b)):
            for w in run["cols"]["worst_id"]:
                worst_share[id(run)][w] = worst_share[id(run)].get(w, 0) + 1 / n
        ids = sorted(set(worst_share[id(a)]) | set(worst_share[id(b)]))
        tested_worst = [w for w in ids if max(worst_share[id(a)].get(w, 0),
                                              worst_share[id(b)].get(w, 0)) >= TEST_MIN_SHARE]

    y0 = sum(a["cols"]["y"]) / n_a
    r0 = sum(a["cols"]["r_da"]) / n_a if has_r else None
    ma = _Means(_columns_for_means(a, tested_res, tested_worst, y0, r0))
    mb = _Means(_columns_for_means(b, tested_res, tested_worst, y0, r0))
    pa = _per_run(ma.full(), n_a, y0, has_r)
    pb = _per_run(mb.full(), n_b, y0, has_r)
    point = _differences(pa, pb, r0)
    boot: dict[float, dict[str, list[float]]] = {}
    for bns in blocks_ns:
        ba, bb = _block_frames(a, bns), _block_frames(b, bns)
        rng_a, rng_b = random.Random(SEED), random.Random(SEED + 1)
        draws: dict[str, list[float]] = {k: [] for k in point}
        for _ in range(N_BOOT):
            ra = _per_run(ma.resample(block_starts(n_a, ba, rng_a)), n_a, y0, has_r)
            rb = _per_run(mb.resample(block_starts(n_b, bb, rng_b)), n_b, y0, has_r)
            for k, v in _differences(ra, rb, r0).items():
                draws[k].append(v)
        boot[bns] = draws

    def interval(key: str, bns: float) -> list[float]:
        d = boot[bns][key]
        return [_percentile(d, 0.025), _percentile(d, 0.975)]

    def p_boot(key: str) -> float:
        d = boot[main_block_ns][key]
        frac = min(sum(v <= 0 for v in d), sum(v >= 0 for v in d)) / len(d)
        return min(1.0, 2 * frac)

    def row(key: str) -> dict:
        ci = {f"{bns:g}": interval(key, bns) for bns in blocks_ns}
        return {"key": key, "estimate": point[key], "ci": ci,
                "holds": {k: (lo > 0 or hi < 0) for k, (lo, hi) in ci.items()}}

    rows = {k: row(k) for k in point}
    for family in ("occ:", "worst:"):
        keys = [k for k in rows if k.startswith(family)]
        for k, p in zip(keys, holm([p_boot(k) for k in keys])):
            rows[k]["p_boot"] = p_boot(k)
            rows[k]["p_holm"] = p

    def trimmed(t: list[float]) -> float:
        k = round(TRIM_TOP * len(t))
        kept = sorted(t)[:len(t) - k]
        return math.fsum(v * v for v in kept) / len(kept)

    def label(key: str) -> str:
        la, lb = a["res_label"].get(key), b["res_label"].get(key)
        if la and lb and la != lb:
            return f"{la} / {lb}"
        return la or lb or key

    def worst_label(wid: str, run: dict | None = None) -> str:
        """A worst step; with `run`, in that run's own residue names."""
        ra, rb, code = wid.split(">")
        name = (lambda k: run["res_label"][k]) if run else label
        step = name(ra) if ra == rb else f"{name(ra)} → {name(rb)}"
        return f"{step} ({_CODE_NAME[code]})"

    def run_summary(run: dict, name: str, per: dict) -> dict:
        st = run["state"]
        c = run["cols"]
        t0 = st["run"]["t0_ps"] or 0.0
        dt = st["run"]["dt_ps"]
        out = {
            "name": name, "dir": st["run"]["name"], "donor": st["run"]["donor"],
            "acceptor": st["run"]["acceptor"], "n": len(c["y"]),
            "n_frames": st["run"]["n_frames"], "dt_ps": dt,
            "time_ns": [round((t0 + f * dt) / 1000.0, 3) for f in c["frames"]],
            "y": [round(v, 5) for v in c["y"]],
            "r_da": c.get("r_da"),
            "stats": st["stats"], "per_run": {k: per[k] for k in
                                              ("mean_log10_T", "log10_mean_T",
                                               "log10_mean_T2", "coherence",
                                               "sd_log10_T", "n_steps", "n_h", "n_t")},
            "log10_mean_T2_trimmed": math.log10(trimmed(c["t"])),
            "params": st["run"]["params"], "details": st["run"]["details"],
            "input_file": st["run"]["input_file"], "aliases": st["run"]["aliases"],
            "max_step_error": run["max_step_error"],
        }
        if has_r:
            out["per_run"].update({k: per[k] for k in ("cost_c", "cost_h", "cost_t",
                                                       "worst_cost", "slope")})
            out["per_run"]["mean_r_da"] = per["r_mean"] + r0
            ws = worst_share[id(run)]
            out["worst_top"] = [{"id": w, "label": worst_label(w, run), "share": s}
                                for w, s in sorted(ws.items(), key=lambda kv: -kv[1])[:6]]
        return out

    occupancy = [{"key": k, "label": label(k), "a": share[id(a)].get(k, 0.0),
                  "b": share[id(b)].get(k, 0.0), **rows["occ:" + k]} for k in tested_res]
    worst = [{"id": w, "label": worst_label(w), "a": worst_share[id(a)].get(w, 0.0),
              "b": worst_share[id(b)].get(w, 0.0), **rows["worst:" + w]}
             for w in tested_worst]
    return {
        "kind": "ariadne-compare",
        "config": {"main_block_ns": main_block_ns, "blocks_ns": blocks_ns, "n_boot": N_BOOT,
                   "seed_a": SEED, "seed_b": SEED + 1, "test_min_share": TEST_MIN_SHARE,
                   "alpha": ALPHA, "trim_top": TRIM_TOP, "sokal_c": runstats.SOKAL_C,
                   "python": sys.version.split()[0]},
        "runs": [run_summary(a, names[0], pa), run_summary(b, names[1], pb)],
        "rows": {k: v for k, v in rows.items() if not k.startswith(("occ:", "worst:"))},
        "occupancy": occupancy,
        "always_on_path": [label(k) for k in always],
        "worst": worst,
        "has_distance": has_r,
        "renamed": renamed,
        "notes": notes,
        "step_tolerance": stepcost.TOLERANCE,
    }


# ---------------------------------------------------------------- export

STATIC_DIR = Path(__file__).resolve().parent / "monitor"


def export_html(result: dict, target: Path) -> int:
    """Write the comparison page as one self-contained file; returns its size."""
    page = (STATIC_DIR / "compare.html").read_text()
    css = (STATIC_DIR / "style.css").read_text()
    js = (STATIC_DIR / "compare.js").read_text()
    payload = json.dumps(result, separators=(",", ":"), allow_nan=False).replace("</", "<\\/")
    page = page.replace('<link rel="stylesheet" href="style.css">', f"<style>\n{css}\n</style>")
    page = page.replace('<script src="compare.js"></script>',
                        f"<script>window.ARIADNE_COMPARE = {payload};</script>\n"
                        f"<script>\n{js}\n</script>")
    Path(target).write_text(page)
    return len(page.encode())


# ---------------------------------------------------------------- CLI


def _block_list(text: str) -> tuple[float, ...]:
    out = tuple(float(v) for v in text.split(",") if v.strip())
    if not out or any(v <= 0 for v in out):
        raise argparse.ArgumentTypeError("block lengths must be positive numbers")
    return out


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ariadne compare",
        description="Compare two finished ARIADNE runs (B against reference A) and "
                    "write a self-contained HTML report.",
    )
    parser.add_argument("run_a", type=Path, help="reference run directory (e.g. wild type)")
    parser.add_argument("run_b", type=Path, help="variant run directory (e.g. mutant)")
    parser.add_argument("--export", type=Path, metavar="FILE", required=True,
                        help="HTML report to write")
    parser.add_argument("--names", nargs=2, metavar=("A", "B"),
                        help="names of the two runs on the page (default: directory names)")
    parser.add_argument("--alias", action="append", metavar="RESNAME=LABEL",
                        help="display name for a residue name, as in `ariadne monitor`")
    parser.add_argument("--block-ns", type=float, default=MAIN_BLOCK_NS,
                        help=f"main bootstrap block length in ns (default {MAIN_BLOCK_NS:g})")
    parser.add_argument("--check-blocks-ns", type=_block_list,
                        default=CHECK_BLOCKS_NS, metavar="X,Y",
                        help="further block lengths every interval is repeated at "
                             "(default " + ",".join(f"{v:g}" for v in CHECK_BLOCKS_NS) + ")")
    parser.add_argument("--json", type=Path, metavar="FILE",
                        help="also write the numbers as JSON")
    return parser


def main(argv: list[str]) -> int:
    args = build_parser().parse_args(argv)
    try:
        aliases = parse_aliases(args.alias)
    except ValueError as exc:
        print(f"ariadne compare: {exc}", file=sys.stderr)
        return 2
    if args.block_ns <= 0:
        print("ariadne compare: --block-ns must be positive", file=sys.stderr)
        return 2
    for d in (args.run_a, args.run_b):
        if not (d / "couplings.csv").exists():
            print(f"ariadne compare: {d} has no couplings.csv", file=sys.stderr)
            return 1
    names = tuple(args.names) if args.names else (args.run_a.resolve().name,
                                                  args.run_b.resolve().name)
    try:
        result = compare_runs(args.run_a, args.run_b, names, aliases, args.block_ns,
                              args.check_blocks_ns)
    except CompareError as exc:
        print(f"ariadne compare: {exc}", file=sys.stderr)
        return 1
    size = export_html(result, args.export)
    print(f"Wrote {args.export} ({size / 1e3:.0f} kB)")
    if args.json:
        args.json.write_text(json.dumps(result, indent=1, allow_nan=False))
        print(f"Wrote {args.json}")
    for note in result["notes"]:
        print(f"note: {note}")
    return 0
