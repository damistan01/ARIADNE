"""Ingest worker output frame by frame while a run is in progress.

The workers append one line to their chunk's frames.tsv as each frame
finishes. The Collector polls those files, parses only the frames it has not
seen yet, and rewrites the run's durable outputs, so couplings.csv, paths.csv,
summary.txt and progress.json are never more than one poll behind the workers.
"""

from __future__ import annotations

import json
import shutil
import time
from collections.abc import Callable, Sequence
from pathlib import Path

from . import parse, runner, writer
from .ncmeta import TrajectoryMeta
from .plan import Chunk

__all__ = ["Collector", "PROGRESS_JSON", "COORDS_DIR", "SCENE_PDB", "coords_path"]

PROGRESS_JSON = "progress.json"
COORDS_DIR = "coords"
SCENE_PDB = "scene.pdb"


def coords_path(outdir: Path, frame: int) -> Path:
    """Where a frame's float32 x y z coordinates are kept."""
    return Path(outdir) / COORDS_DIR / f"f{frame:06d}.f32"


class Collector:
    """Incrementally turn chunk directories into the run's output files."""

    def __init__(
        self,
        outdir: Path,
        meta: TrajectoryMeta,
        selected: Sequence[int],
        order: Sequence[int],
        preserved: Sequence[parse.FrameRecord] = (),
        keep_coords: bool = True,
        frame_order_name: str = "halving",
        on_update: Callable[["Collector"], None] | None = None,
    ) -> None:
        self.outdir = Path(outdir)
        self.meta = meta
        self.selected = list(selected)
        self.order = list(order)
        self.keep_coords = keep_coords
        self.frame_order_name = frame_order_name
        self.on_update = on_update

        self.records: dict[int, parse.FrameRecord] = {r.frame: r for r in preserved}
        self.preserved_frames = set(self.records)
        self.finished_at: dict[int, float] = {}
        self.seconds: dict[int, float] = {}
        self.phases: list[tuple[str, Path, list[Chunk]]] = []
        self.reference: dict | None = None
        self._atoms: tuple[parse.AtomInfo, ...] = ()
        self._covalent: frozenset[tuple[int, int]] = frozenset()
        self._donor: set[int] = set()
        self._acceptor: set[int] = set()
        self.started_at = time.time()
        self.rest_started_at: float | None = None
        self.n_new = 0
        self.status = "running"

    # ---------------------------------------------------------------- setup

    def watch(self, name: str, scratch: Path, chunks: Sequence[Chunk]) -> None:
        """Register one invocation of runner.run_chunks to poll."""
        self.phases.append((name, Path(scratch), list(chunks)))
        if name == "rest" and self.rest_started_at is None:
            self.rest_started_at = time.time()

    def set_reference(self, probe_chunkdir: Path) -> None:
        """Load the frame-invariant artifacts every frame is labelled with."""
        probe_chunkdir = Path(probe_chunkdir)
        self._atoms = parse.read_pruned_pdb(probe_chunkdir / "ref.pdb")
        self._covalent = parse.read_bond_pairs(probe_chunkdir / "ref.cb")
        lines = (probe_chunkdir / "ref.da").read_text().splitlines()
        self._donor = {int(t) - 1 for t in lines[0].split()} if lines else set()
        self._acceptor = (
            {int(t) - 1 for t in lines[1].split()} if len(lines) > 1 else set()
        )
        self.reference = {
            "n_atoms": len(self._atoms),
            "donor_indices": sorted(self._donor),
            "acceptor_indices": sorted(self._acceptor),
        }
        if self.keep_coords:
            target = self.outdir / COORDS_DIR / SCENE_PDB
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(probe_chunkdir / "ref.pdb", target)

    # ---------------------------------------------------------------- polling

    def _ingest(self, chunkdir: Path, frame: int, row: tuple[int, str, float]) -> None:
        n_atoms_pruned, status, elapsed = row
        time_ps = self.meta.times[frame] if frame < len(self.meta.times) else None
        self.seconds[frame] = elapsed
        self.finished_at[frame] = time.time()
        if status != "ok":
            self.records[frame] = parse.FrameRecord(
                frame=frame, time_ps=time_ps, status=parse.STATUS_ERROR,
                t_da=None, n_atoms_pruned=n_atoms_pruned,
                message="worker reported an error; see worker.log",
            )
            return
        if n_atoms_pruned != len(self._atoms):
            raise parse.ParseError(
                f"frame {frame}: the pruned subsystem has {n_atoms_pruned} atoms "
                f"but the reference has {len(self._atoms)}. The bridge selection is not "
                f"frame-invariant, so atom indices cannot be compared across "
                f"frames. Use a bridge selection that does not depend on distance."
            )
        out_file = chunkdir / f"f{frame:06d}1.out"
        hb_file = chunkdir / f"f{frame:06d}.hb"
        out_text = out_file.read_text() if out_file.exists() else ""
        hbonds = parse.read_bond_pairs(hb_file) if hb_file.exists() else frozenset()
        try:
            record = parse.build_frame_record(
                frame=frame, time_ps=time_ps, out_text=out_text, atoms=self._atoms,
                covalent=self._covalent, hbonds=hbonds,
                donor_indices=self._donor, acceptor_indices=self._acceptor,
                n_atoms_pruned=n_atoms_pruned,
            )
        except parse.ParseError as exc:
            record = parse.FrameRecord(
                frame=frame, time_ps=time_ps, status=parse.STATUS_ERROR,
                t_da=None, n_atoms_pruned=n_atoms_pruned, message=str(exc),
            )
        self.records[frame] = record

        xyz = chunkdir / f"f{frame:06d}.xyz"
        if self.keep_coords and xyz.exists():
            target = coords_path(self.outdir, frame)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(xyz), str(target))

    def poll(self) -> bool:
        """Ingest every newly finished frame; return True if anything was new."""
        if self.reference is None:
            return False
        new = 0
        for _name, scratch, chunks in self.phases:
            for chunk in chunks:
                chunkdir = scratch / f"chunk{chunk.index:02d}"
                rows = runner.read_frames_tsv(chunkdir)
                for frame in chunk.frames:
                    if frame in rows and (
                        frame not in self.records or frame in self.preserved_frames
                    ):
                        self.preserved_frames.discard(frame)
                        self._ingest(chunkdir, frame, rows[frame])
                        new += 1
        if new:
            self.n_new += new
            self.write()
        return bool(new)

    def tick(self, _result=None) -> None:
        """Callback for runner.run_chunks: poll, then let listeners act."""
        self.poll()
        if self.on_update is not None:
            self.on_update(self)

    # ---------------------------------------------------------------- output

    def merged(self) -> list[parse.FrameRecord]:
        return [self.records[f] for f in sorted(self.records)]

    def write(self) -> None:
        records = self.merged()
        writer.write_couplings(self.outdir / "couplings.csv", records)
        writer.write_paths(self.outdir / "paths.csv", records)
        writer.write_summary(self.outdir / "summary.txt", records)
        self.write_progress()

    def _workers(self) -> list[dict]:
        workers = []
        for name, scratch, chunks in self.phases:
            for chunk in chunks:
                chunkdir = scratch / f"chunk{chunk.index:02d}"
                rows = runner.read_frames_tsv(chunkdir)
                done = sum(1 for f in chunk.frames if f in rows)
                running = (chunkdir / "DONE").exists() is False and self.status == "running"
                current = next((f for f in chunk.frames if f not in rows), None)
                workers.append({
                    "phase": name,
                    "chunk": chunk.index,
                    "frames_total": len(chunk.frames),
                    "frames_done": done,
                    "current_frame": current if running else None,
                })
        return workers

    def progress(self) -> dict:
        now = time.time()
        done_frames = [f for f in self.order if f in self.records]
        remaining = [f for f in self.order if f not in self.records]
        eta = None
        fresh = [f for f in self.finished_at if self.rest_started_at
                 and self.finished_at[f] >= self.rest_started_at]
        if remaining and fresh and self.rest_started_at:
            rate = (now - self.rest_started_at) / len(fresh)
            eta = rate * len(remaining)
        statuses = {r.frame: r.status for r in self.records.values()}
        counts: dict[str, int] = {}
        for status in statuses.values():
            counts[status] = counts.get(status, 0) + 1
        return {
            "schema": 1,
            "status": self.status,
            "frame_order": self.frame_order_name,
            "n_frames_trajectory": self.meta.n_frames,
            "n_selected": len(self.selected),
            "n_done": len([f for f in self.selected if f in self.records]),
            "counts": counts,
            "order": self.order,
            "done_in_order": done_frames,
            "frame_status": {str(f): s for f, s in sorted(statuses.items())},
            "frame_seconds": {str(f): s for f, s in sorted(self.seconds.items())},
            "frame_finished_at": {
                str(f): round(t, 3) for f, t in sorted(self.finished_at.items())
            },
            "workers": self._workers(),
            "started_at": round(self.started_at, 3),
            "updated_at": round(now, 3),
            "eta_seconds": None if eta is None else round(eta, 1),
            "reference": self.reference,
            "coords": self.keep_coords,
        }

    def write_progress(self) -> None:
        writer.atomic_write_text(
            self.outdir / PROGRESS_JSON, json.dumps(self.progress(), indent=1) + "\n"
        )
