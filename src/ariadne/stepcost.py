"""Per-step decay of each best path, read back from the stored coordinates.

This does not search for paths or decide anything about them; the plugin did
that. It splits the plugin's T_DA into the factors of its steps so a report can
show where the coupling is lost. Each factor uses the Pathways decay rules with
the run's own parameters (run.json):

    covalent       eps = epsc
    H-bond         eps = epsh  * exp(-exph  * (R - r0h))
    through-space  eps = epsts * exp(-expts * (R - r0ts))

R is the distance in angstrom between the two atoms of the step, from
coordinates rounded to 0.001 A as the plugin reads them. The cost of a step is
log10 eps (<= 0) and the costs of a path add up to log10 T_DA.

Every frame is checked: when its step costs do not add up to the plugin's
log10 T_DA within TOLERANCE, the frame is reported as failed and gets no step
costs, so a mismatch is visible rather than silently drawn.
"""

from __future__ import annotations

import math

from .geometry import Scene

__all__ = ["TOLERANCE", "PARAM_KEYS", "step_costs"]

TOLERANCE = 1e-4          # log10 units; agreement on real runs is about 2e-6
PARAM_KEYS = ("epsc", "epsh", "exph", "r0h", "epsts", "expts", "r0ts")
_LN10 = math.log(10.0)


def _cost(code: str, r: float, p: dict) -> float:
    if code == "c":
        return math.log10(p["epsc"])
    if code == "h":
        return math.log10(p["epsh"]) - p["exph"] * (r - p["r0h"]) / _LN10
    if code == "t":
        return math.log10(p["epsts"]) - p["expts"] * (r - p["r0ts"]) / _LN10
    raise ValueError(f"unknown bond code {code!r}")


def step_costs(scene: Scene, state: dict, params: dict) -> dict:
    """Step costs and distances for every frame that has coordinates.

    Returns {"frames": {frame: {"c": [cost per step], "r": [R per step],
    "r_da": donor-acceptor distance}}, "failed": [[frame, error], ...],
    "max_error", "n_checked", "tolerance", "params"}, or {"error": reason}
    when the run's parameters are not recorded. Step k joins path
    atoms k-1 and k; lists have one entry per step (path length - 1).
    """
    missing = [k for k in PARAM_KEYS if params.get(k) is None]
    if missing:   # shown on the page instead of step costs
        return {"error": f"run.json params lack {', '.join(missing)}"}
    p = {k: float(params[k]) for k in PARAM_KEYS}
    atoms = state["atoms"]
    t_by_frame = {row[0]: row[2] for row in state["frames"] if row[3] == 0 and row[2]}
    frames: dict[str, dict] = {}
    failed: list[list] = []
    max_error = 0.0
    n_checked = 0
    for fkey, (ids, codes) in state["paths"].items():
        frame = int(fkey)
        if frame not in t_by_frame or not scene.path_for(frame).exists():
            continue
        idx = [scene.index.get(atoms[a][0]) for a in ids]
        if any(i is None for i in idx):
            failed.append([frame, "path atom missing from the coordinate store"])
            continue
        xyz = scene.read(frame)
        pts = [(round(xyz[3 * i], 3), round(xyz[3 * i + 1], 3), round(xyz[3 * i + 2], 3))
               for i in idx]
        rs, cs = [], []
        for k in range(1, len(pts)):
            r = math.dist(pts[k - 1], pts[k])
            rs.append(r)
            cs.append(_cost(codes[k], r, p))
        error = abs(math.fsum(cs) - math.log10(t_by_frame[frame]))
        n_checked += 1
        max_error = max(max_error, error)
        if error > TOLERANCE:
            failed.append([frame, f"step costs miss log10 T_DA by {error:.2e}"])
            continue
        # 6 decimals: rounding every covalent step (log10 0.6 = -0.221849) to 4
        # decimals biased long paths' sums by up to 3e-3 against log10 T_DA
        frames[fkey] = {"c": [round(c, 6) for c in cs], "r": [round(r, 3) for r in rs],
                        "r_da": round(math.dist(pts[0], pts[-1]), 3)}
    return {"frames": frames, "failed": failed, "max_error": max_error,
            "n_checked": n_checked, "tolerance": TOLERANCE, "params": p}
