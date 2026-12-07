"""Summary statistics of one run's couplings, standard library only.

Everything is computed on y = log10 T_DA of the frames whose best path was
found. Frames of an MD trajectory are correlated in time, so:

* the integrated autocorrelation time tau_int uses Sokal's automatic window
  (the smallest window W with W >= SOKAL_C * tau_int(W));
* the 95% intervals come from a circular moving-block bootstrap with blocks of
  `block_ns` nanoseconds, a fixed seed and N_BOOT resamples (percentile
  intervals);
* the standard error of the mean is also given against block length (block
  averaging), so a reader can see whether it levels off.

Interval statistics need an evenly spaced series. When frames are missing
(a run still computing, or frames without a path), the time-series fields are
None and `series_note` says why, rather than resampling a series with holes.

Every interval describes sampling noise within this one trajectory, not
differences between independent replicas.
"""

from __future__ import annotations

import math
import random
from collections.abc import Sequence

__all__ = ["SOKAL_C", "N_BOOT", "SEED", "summarise", "tau_int", "block_sem",
           "circular_block_indices"]

SOKAL_C = 5.0
N_BOOT = 4000
SEED = 20261204
TOP_SHARE = 0.05          # share of <T^2> carried by the strongest 5% of frames


def _mean(x: Sequence[float]) -> float:
    return math.fsum(x) / len(x)


def _var(x: Sequence[float]) -> float:
    m = _mean(x)
    return math.fsum((v - m) ** 2 for v in x) / (len(x) - 1)


def _median(x: Sequence[float]) -> float:
    s = sorted(x)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def _percentile(sorted_x: Sequence[float], q: float) -> float:
    """Linear interpolation between closest ranks (numpy's default)."""
    pos = q * (len(sorted_x) - 1)
    lo = math.floor(pos)
    hi = min(lo + 1, len(sorted_x) - 1)
    return sorted_x[lo] + (sorted_x[hi] - sorted_x[lo]) * (pos - lo)


def tau_int(y: Sequence[float], c: float) -> tuple[float, int]:
    """Integrated autocorrelation time in frames, and the window used."""
    n = len(y)
    m = _mean(y)
    d = [v - m for v in y]
    c0 = math.fsum(v * v for v in d)
    if c0 == 0:
        raise ValueError("tau_int: the series is constant")
    tau = 0.5
    for w in range(1, n):
        rho = math.fsum(d[i] * d[i + w] for i in range(n - w)) / c0
        tau += rho
        if w >= c * tau:
            return tau, w
    raise ValueError("tau_int: Sokal window did not converge; the series is too "
                     "short for its correlation time")


def block_sem(y: Sequence[float], size: int) -> float:
    """Standard error of the mean from non-overlapping blocks of `size` frames."""
    nb = len(y) // size
    if nb < 2:
        raise ValueError(f"block_sem: {len(y)} frames make fewer than 2 blocks of {size}")
    means = [_mean(y[k * size:(k + 1) * size]) for k in range(nb)]
    return math.sqrt(_var(means) / nb)


def circular_block_indices(n: int, b: int, rng: random.Random) -> list[int]:
    """One circular moving-block resample of positions 0..n-1."""
    out: list[int] = []
    while len(out) < n:
        s = rng.randrange(n)
        out.extend((s + j) % n for j in range(b))
    return out[:n]


def _point(t: Sequence[float], y: Sequence[float]) -> dict:
    mt = _mean(t)
    mt2 = _mean([v * v for v in t])
    return {"mean_log10_T": _mean(y), "log10_mean_T": math.log10(mt),
            "log10_mean_T2": math.log10(mt2), "coherence": mt * mt / mt2}


def _evenly_spaced(frames: Sequence[int]) -> int | None:
    """The common frame stride, or None if the frames are not evenly spaced."""
    if len(frames) < 2:
        return None
    stride = frames[1] - frames[0]
    if stride <= 0 or any(b - a != stride for a, b in zip(frames, frames[1:])):
        return None
    return stride


def summarise(frames: Sequence[int], t_da: Sequence[float], dt_ps: float | None,
              block_ns: float, n_selected: int, complete: bool) -> dict:
    """Statistics of a run's couplings.

    frames, t_da: frames with a path, in time order, and their T_DA (> 0).
    dt_ps: time between consecutive trajectory frames, or None if unknown.
    block_ns: bootstrap block length in nanoseconds.
    n_selected: frames the run was asked to compute.
    complete: True once the run has finished.
    """
    if len(frames) != len(t_da):
        raise ValueError("summarise: frames and t_da differ in length")
    if any(v <= 0 for v in t_da):
        raise ValueError("summarise: T_DA must be positive")
    n = len(t_da)
    if n == 0:
        return {"n": 0}
    y = [math.log10(v) for v in t_da]
    ordered = sorted(t_da, key=lambda v: -v * v)
    k_top = max(1, int(n * TOP_SHARE))
    out = {
        "n": n,
        "n_selected": n_selected,
        "geometric_mean_T": 10 ** _mean(y),
        "mean_T": _mean(t_da),
        "mean_T2": _mean([v * v for v in t_da]),
        "median_log10_T": _median(y),
        "sd_log10_T": math.sqrt(_var(y)) if n > 1 else None,
        "share_T2_top": math.fsum(v * v for v in ordered[:k_top])
        / math.fsum(v * v for v in t_da),
        "top_share": TOP_SHARE,
        **_point(t_da, y),
        "block_ns": block_ns, "n_boot": N_BOOT, "seed": SEED, "sokal_c": SOKAL_C,
        "ci95": None, "tau_int_ns": None, "n_eff_sokal": None,
        "n_eff_block": None, "block_for_n_eff_ns": None, "block_sem": None,
        "first_half_mean_log10_T": None, "second_half_mean_log10_T": None,
        "series_note": None,
    }
    stride = _evenly_spaced(list(frames))
    if not complete:
        out["series_note"] = "The run has not finished; intervals appear once it has."
        return out
    if n < n_selected:
        out["series_note"] = (f"{n_selected - n} selected frame(s) have no path, so the "
                              "series has gaps and no intervals are given.")
        return out
    if stride is None or dt_ps is None:
        out["series_note"] = "Frames are not evenly spaced in time; no intervals are given."
        return out
    step_ps = stride * dt_ps
    b = max(1, round(block_ns * 1000.0 / step_ps))
    if n < 10 * b:
        out["series_note"] = (f"{n} frames are fewer than 10 blocks of {block_ns:g} ns; "
                              "no intervals are given.")
        return out

    tau, _w = tau_int(y, SOKAL_C)
    out["tau_int_ns"] = tau * step_ps / 1000.0
    out["n_eff_sokal"] = n / (2.0 * tau)
    sizes = [s for s in (1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000)
             if n // s >= 5]
    out["block_sem"] = [[s * step_ps / 1000.0, block_sem(y, s)] for s in sizes]
    big = sizes[-1]
    out["block_for_n_eff_ns"] = big * step_ps / 1000.0
    out["n_eff_block"] = _var(y) / block_sem(y, big) ** 2
    half = n // 2
    out["first_half_mean_log10_T"] = _mean(y[:half])
    out["second_half_mean_log10_T"] = _mean(y[half:])

    rng = random.Random(SEED)
    boots: dict[str, list[float]] = {k: [] for k in _point(t_da, y)}
    for _ in range(N_BOOT):
        idx = circular_block_indices(n, b, rng)
        p = _point([t_da[i] for i in idx], [y[i] for i in idx])
        for k, v in p.items():
            boots[k].append(v)
    out["ci95"] = {k: [_percentile(sorted(v), 0.025), _percentile(sorted(v), 0.975)]
                   for k, v in boots.items()}
    out["block_frames"] = b
    return out
