"""Coordinates, superposition and route-switch geometry, standard library only.

A run keeps per-frame coordinates of a fixed "scene" of atoms:
`coords/scene.pdb` names the atoms, in order, and `coords/fNNNNNN.f32` holds
each frame's float32 little-endian x y z. For runs made by the workers the
scene is the plugin's pruned subsystem, so scene index == atom_index; for
scenes written by `ariadne coords` it is a shell around the paths. Atoms are
therefore always matched by key, "segid:resid:name", never by position.

Route-switch drivers: for every distance worth watching -- each jump the paths
ever make between two residues, and the closest approach of every pair of
path residues -- this measures the distance in every computed frame, including
frames that did not use it, then ranks distances by how well they separate the
frames taking one route from the others (area under the ROC curve).
"""

from __future__ import annotations

import bisect
import math
from array import array
from collections.abc import Iterable, Sequence
from pathlib import Path

from .labels import residue_label
from .parse import AtomInfo, read_pruned_pdb

__all__ = [
    "atom_key",
    "residue_key",
    "Scene",
    "read_scene",
    "read_frame",
    "superpose",
    "apply_transform",
    "auc",
    "best_threshold",
    "route_drivers",
]


def atom_key(segid: str, resid: int, name: str) -> str:
    return f"{segid}:{resid}:{name}"


def residue_key(segid: str, resid: int) -> str:
    return f"{segid}:{resid}"


class Scene:
    """Atom names and per-frame coordinates of a run's coordinate store."""

    def __init__(self, directory: Path, atoms: Sequence[AtomInfo]) -> None:
        self.directory = Path(directory)
        self.atoms = tuple(atoms)
        self.keys = [atom_key(a.segid, a.resid, a.atom_name) for a in self.atoms]
        self.index = {k: i for i, k in enumerate(self.keys)}
        self.residues: dict[str, list[int]] = {}
        for i, a in enumerate(self.atoms):
            self.residues.setdefault(residue_key(a.segid, a.resid), []).append(i)

    def frames(self) -> list[int]:
        out = []
        for path in self.directory.glob("f*.f32"):
            try:
                out.append(int(path.stem[1:]))
            except ValueError:
                continue
        return sorted(out)

    def path_for(self, frame: int) -> Path:
        return self.directory / f"f{frame:06d}.f32"

    def read(self, frame: int) -> array:
        return read_frame(self.path_for(frame), len(self.atoms))


def read_scene(directory: Path) -> Scene | None:
    """The coordinate store under `directory`, or None if there is none."""
    directory = Path(directory)
    pdb = directory / "scene.pdb"
    if not pdb.exists():
        return None
    return Scene(directory, read_pruned_pdb(pdb))


def read_frame(path: Path, n_atoms: int) -> array:
    data = array("f")
    data.frombytes(Path(path).read_bytes())
    if len(data) != 3 * n_atoms:
        raise ValueError(
            f"{path}: holds {len(data) // 3} atoms, the scene has {n_atoms}"
        )
    return data


# ---------------------------------------------------------------- superposition


def _jacobi_max_eigenvector(m: list[list[float]]) -> list[float]:
    """Eigenvector of the largest eigenvalue of a symmetric 4x4 matrix."""
    a = [row[:] for row in m]
    v = [[1.0 if i == j else 0.0 for j in range(4)] for i in range(4)]
    for _sweep in range(100):
        off = sum(a[i][j] ** 2 for i in range(4) for j in range(4) if i != j)
        if off < 1e-22:
            break
        for p in range(3):
            for q in range(p + 1, 4):
                if abs(a[p][q]) < 1e-30:
                    continue
                theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta) + math.sqrt(theta * theta + 1.0))
                c = 1.0 / math.sqrt(t * t + 1.0)
                s = t * c
                for k in range(4):
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = c * akp - s * akq
                    a[k][q] = s * akp + c * akq
                for k in range(4):
                    apk, aqk = a[p][k], a[q][k]
                    a[p][k] = c * apk - s * aqk
                    a[q][k] = s * apk + c * aqk
                for k in range(4):
                    vkp, vkq = v[k][p], v[k][q]
                    v[k][p] = c * vkp - s * vkq
                    v[k][q] = s * vkp + c * vkq
    best = max(range(4), key=lambda i: a[i][i])
    return [v[k][best] for k in range(4)]


def superpose(
    mobile: Sequence[tuple[float, float, float]],
    reference: Sequence[tuple[float, float, float]],
) -> tuple[list[list[float]], tuple[float, float, float], tuple[float, float, float]]:
    """Least-squares rigid fit of `mobile` onto `reference` (Horn, 1987).

    Returns (R, mobile_centroid, reference_centroid): a point x maps to
    R (x - mobile_centroid) + reference_centroid.
    """
    n = len(mobile)
    if n != len(reference) or n < 3:
        raise ValueError("superpose needs at least 3 matched points")
    cm = tuple(sum(p[i] for p in mobile) / n for i in range(3))
    cr = tuple(sum(p[i] for p in reference) / n for i in range(3))
    s = [[0.0] * 3 for _ in range(3)]
    for p, q in zip(mobile, reference):
        a = (p[0] - cm[0], p[1] - cm[1], p[2] - cm[2])
        b = (q[0] - cr[0], q[1] - cr[1], q[2] - cr[2])
        for i in range(3):
            for j in range(3):
                s[i][j] += a[i] * b[j]
    (sxx, sxy, sxz), (syx, syy, syz), (szx, szy, szz) = s
    n4 = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ]
    q0, q1, q2, q3 = _jacobi_max_eigenvector(n4)
    r = [
        [q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 - q0*q3), 2*(q1*q3 + q0*q2)],
        [2*(q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2*(q2*q3 - q0*q1)],
        [2*(q1*q3 - q0*q2), 2*(q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3],
    ]
    return r, cm, cr


def apply_transform(coords: array, r, cm, cr) -> array:
    """Apply a superpose() transform to a flat x y z array, returning a copy."""
    out = array("f", bytes(4 * len(coords)))
    (r00, r01, r02), (r10, r11, r12), (r20, r21, r22) = r
    for i in range(0, len(coords), 3):
        x = coords[i] - cm[0]
        y = coords[i + 1] - cm[1]
        z = coords[i + 2] - cm[2]
        out[i] = r00 * x + r01 * y + r02 * z + cr[0]
        out[i + 1] = r10 * x + r11 * y + r12 * z + cr[1]
        out[i + 2] = r20 * x + r21 * y + r22 * z + cr[2]
    return out


def points(coords: array, indices: Iterable[int]) -> list[tuple[float, float, float]]:
    return [(coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]) for i in indices]


def distance(coords: array, i: int, j: int) -> float:
    dx = coords[3 * i] - coords[3 * j]
    dy = coords[3 * i + 1] - coords[3 * j + 1]
    dz = coords[3 * i + 2] - coords[3 * j + 2]
    return math.sqrt(dx * dx + dy * dy + dz * dz)


def min_distance(coords: array, a: Sequence[int], b: Sequence[int]) -> tuple[float, int, int]:
    best = (math.inf, -1, -1)
    for i in a:
        xi, yi, zi = coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]
        for j in b:
            dx = xi - coords[3 * j]
            dy = yi - coords[3 * j + 1]
            dz = zi - coords[3 * j + 2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < best[0]:
                best = (d2, i, j)
    return math.sqrt(best[0]), best[1], best[2]


# ---------------------------------------------------------------- statistics


def auc(positives: Sequence[float], negatives: Sequence[float]) -> float:
    """P(a positive value < a negative value), ties counting half.

    The Mann-Whitney U statistic divided by n_pos * n_neg. 1.0 means every
    frame of the route has the shorter distance; 0.0 the longer; 0.5 no
    separation.
    """
    if not positives or not negatives:
        return 0.5
    tagged = sorted([(v, 1) for v in positives] + [(v, 0) for v in negatives])
    rank_sum = 0.0
    i = 0
    while i < len(tagged):
        j = i
        while j + 1 < len(tagged) and tagged[j + 1][0] == tagged[i][0]:
            j += 1
        mean_rank = (i + j) / 2.0 + 1.0
        rank_sum += mean_rank * sum(1 for k in range(i, j + 1) if tagged[k][1] == 1)
        i = j + 1
    n_pos, n_neg = len(positives), len(negatives)
    u_pos = rank_sum - n_pos * (n_pos + 1) / 2.0
    # u_pos counts pairs where the positive is LARGER; flip to "shorter".
    return 1.0 - u_pos / (n_pos * n_neg)


def best_threshold(
    positives: Sequence[float], negatives: Sequence[float], shorter: bool
) -> tuple[float, float, float]:
    """Cut maximising sensitivity + specificity (Youden's J).

    Returns (threshold, sensitivity, specificity) for the rule
    "route taken when d < threshold" (shorter) or "d > threshold".

    Candidate cuts are the midpoints between consecutive distinct values, scanned
    in increasing order; the first cut reaching the maximum wins. Counts come from
    binary search in the sorted samples, so the cost is O(n log n) rather than
    O(n^2); the result is identical to counting every value at every cut.
    """
    values = sorted(set(positives) | set(negatives))
    if not values:
        return (math.nan, 0.0, 0.0)
    cuts = [(values[k] + values[k + 1]) / 2.0 for k in range(len(values) - 1)] or values
    best = (cuts[0], 0.0, 0.0, -1.0)
    n_pos, n_neg = len(positives), len(negatives)
    pos, neg = sorted(positives), sorted(negatives)
    for cut in cuts:
        if shorter:
            sens = bisect.bisect_left(pos, cut) / n_pos            # v < cut
            spec = (n_neg - bisect.bisect_left(neg, cut)) / n_neg  # v >= cut
        else:
            sens = (n_pos - bisect.bisect_right(pos, cut)) / n_pos  # v > cut
            spec = bisect.bisect_right(neg, cut) / n_neg            # v <= cut
        if sens + spec > best[3]:
            best = (cut, sens, spec, sens + spec)
    return best[0], best[1], best[2]


def _median(values: Sequence[float]) -> float:
    s = sorted(values)
    n = len(s)
    if not n:
        return math.nan
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2.0


# ---------------------------------------------------------------- drivers


def route_drivers(
    scene: Scene,
    frame_routes: dict[int, int],
    route_labels: dict[int, str],
    jumps: Iterable[tuple[str, str, str]],
    path_residues: Iterable[str],
    min_frames: int = 5,
    top: int = 12,
    aliases: dict[str, str] | None = None,
) -> dict:
    """Rank distances by how well they separate one route from the others.

    frame_routes: frame -> route id, for frames with coordinates and a path.
    jumps: (atom_key_a, atom_key_b, bond_type) for inter-residue jumps seen.
    path_residues: residue keys that appear on any path.
    """
    frames = sorted(f for f in frame_routes if scene.path_for(f).exists())
    measures: list[dict] = []
    for a, b, bond in jumps:
        if a in scene.index and b in scene.index:
            measures.append({
                "id": f"jump:{a}|{b}",
                "kind": "jump",
                "bond_type": bond,
                "a": a,
                "b": b,
                "label": f"{_short(scene, a, aliases)} – {_short(scene, b, aliases)}",
                "_ia": scene.index[a],
                "_ib": scene.index[b],
            })
    residues = [r for r in path_residues if r in scene.residues]
    for x in range(len(residues)):
        for y in range(x + 1, len(residues)):
            ra, rb = residues[x], residues[y]
            heavy_a = scene.residues[ra]
            heavy_b = scene.residues[rb]
            measures.append({
                "id": f"residues:{ra}|{rb}",
                "kind": "residue_pair",
                "a": ra,
                "b": rb,
                "label": f"{_res_label(scene, ra, aliases)} ↔ {_res_label(scene, rb, aliases)} (closest)",
                "_ra": heavy_a,
                "_rb": heavy_b,
            })

    values: dict[str, list[float]] = {m["id"]: [] for m in measures}
    closest: dict[str, list[tuple[str, str]]] = {m["id"]: [] for m in measures}
    for frame in frames:
        coords = scene.read(frame)
        for m in measures:
            if m["kind"] == "jump":
                values[m["id"]].append(round(distance(coords, m["_ia"], m["_ib"]), 3))
            else:
                d, i, j = min_distance(coords, m["_ra"], m["_rb"])
                values[m["id"]].append(round(d, 3))
                closest[m["id"]].append((scene.keys[i], scene.keys[j]))

    counts: dict[int, int] = {}
    for f in frames:
        counts[frame_routes[f]] = counts.get(frame_routes[f], 0) + 1
    frequent = sorted(
        (r for r, c in counts.items() if c >= min_frames and c <= len(frames) - min_frames),
        key=lambda r: -counts[r],
    )

    # Residue pairs that are bonded to each other (heme and its iron, say) sit
    # at bond length in every frame and separate nothing; drop them.
    bonded = {
        m["id"] for m in measures
        if m["kind"] == "residue_pair" and values[m["id"]]
        and max(values[m["id"]]) < 2.4
    }
    measures = [m for m in measures if m["id"] not in bonded]

    comparisons = []
    pairs: list[tuple[int, int | None]] = [(r, None) for r in frequent]
    pairs += [(frequent[i], frequent[j])
              for i in range(min(3, len(frequent)))
              for j in range(i + 1, min(3, len(frequent)))]
    for route, other in pairs:
        pos_idx = [k for k, f in enumerate(frames) if frame_routes[f] == route]
        if other is None:
            neg_idx = [k for k, f in enumerate(frames) if frame_routes[f] != route]
        else:
            neg_idx = [k for k, f in enumerate(frames) if frame_routes[f] == other]
        ranking = []
        for m in measures:
            vals = values[m["id"]]
            pos = [vals[k] for k in pos_idx]
            neg = [vals[k] for k in neg_idx]
            a = auc(pos, neg)
            shorter = a >= 0.5
            cut, sens, spec = best_threshold(pos, neg, shorter)
            ranking.append({
                "id": m["id"],
                "auc": round(max(a, 1.0 - a), 4),
                "direction": "shorter" if shorter else "longer",
                "median_route": round(_median(pos), 3),
                "median_other": round(_median(neg), 3),
                "threshold": round(cut, 3),
                "sensitivity": round(sens, 3),
                "specificity": round(spec, 3),
            })
        ranking.sort(key=lambda e: (-e["auc"], -abs(e["median_route"] - e["median_other"])))
        comparisons.append({
            "route": route,
            "versus": other,
            "label": route_labels.get(route, str(route))
            + (" vs all other frames" if other is None
               else f" vs {route_labels.get(other, str(other))}"),
            "n_route": len(pos_idx),
            "n_other": len(neg_idx),
            "ranking": ranking[:top],
        })

    public = []
    for m in measures:
        entry = {k: v for k, v in m.items() if not k.startswith("_")}
        if m["kind"] == "residue_pair":
            entry["closest_atoms"] = closest[m["id"]]
        public.append(entry)
    return {
        "frames": frames,
        "routes": [frame_routes[f] for f in frames],
        "measures": public,
        "values": values,
        "comparisons": comparisons,
        "note": (
            "Frames of an MD trajectory are correlated in time, so these AUC values "
            "describe how cleanly a distance separates the routes in this run; they "
            "are not significance tests."
        ),
    }


def _short(scene: Scene, key: str, aliases: dict[str, str] | None) -> str:
    atom = scene.atoms[scene.index[key]]
    return f"{residue_label(atom.resname, atom.resid, aliases or {})} {atom.atom_name}"


def _res_label(scene: Scene, rkey: str, aliases: dict[str, str] | None) -> str:
    first = scene.atoms[scene.residues[rkey][0]]
    return residue_label(first.resname, first.resid, aliases or {})
