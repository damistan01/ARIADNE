"""Command-line interface for ariadne."""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

from . import config as config_mod
from . import checkpoint, live, ncmeta, parse, plan, runner, writer
from . import view as view_module

WORKER_TCL = Path(__file__).resolve().parent / "worker.tcl"

EXIT_OK = 0
EXIT_USAGE = 1
EXIT_PREFLIGHT = 2
EXIT_WORKER_FAILED = 3


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ariadne",
        description="Batch electron-transfer Pathways analysis over an MD trajectory.",
    )
    parser.add_argument("-i", "--input", type=Path, required=True,
                        help="input file with the Pathways parameters")
    parser.add_argument("-p", "--prmtop", type=Path, required=True,
                        help="AMBER topology (parm7)")
    parser.add_argument("-y", "--trajectory", type=Path, required=True,
                        help="AMBER NetCDF trajectory")
    parser.add_argument("-o", "--output", type=Path, required=True,
                        help="output directory (created)")
    parser.add_argument("--frames", default=None,
                        help="frame selection start:stop:stride, stop inclusive")
    parser.add_argument("-n", "--workers", type=int,
                        default=min(8, os.cpu_count() or 1),
                        help="number of parallel VMD workers")
    parser.add_argument("--water", action="store_true",
                        help="keep water in the bridge selection")
    parser.add_argument("--resume", action="store_true",
                        help="continue an interrupted run in the output directory")
    parser.add_argument("--keep-raw", action="store_true",
                        help="keep the scratch directory after completion")
    parser.add_argument("--dry-run", action="store_true",
                        help="preflight and plan only; start no workers")
    parser.add_argument("--order", choices=plan.ORDERS, default=None,
                        help="frame order: halving (coarse-to-fine, default) or "
                             "linear; overrides the `order` key in the input file")
    parser.add_argument("--no-coords", action="store_true",
                        help="do not keep per-frame coordinates of the pruned "
                             "subsystem (used by the 3D view and geometry)")
    parser.add_argument("--checkpoint", type=float, metavar="MINUTES", default=None,
                        help="commit (and push) the output files to the git "
                             "checkout holding OUTDIR every MINUTES")
    parser.add_argument("--checkpoint-no-push", action="store_true",
                        help="with --checkpoint, commit locally but do not push")
    parser.add_argument("--monitor", nargs="?", type=int, const=8765, default=None,
                        metavar="PORT",
                        help="serve the live dashboard on 127.0.0.1:PORT "
                             "(default 8765) while the run goes")
    return parser


def _fail(message: str, code: int) -> int:
    print(f"ariadne: {message}", file=sys.stderr)
    return code


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _vmd_version() -> str:
    try:
        out = subprocess.run(
            ["vmd", "-h"], capture_output=True, text=True, timeout=60,
            stdin=subprocess.DEVNULL,
        )
        for line in (out.stdout + out.stderr).splitlines():
            if "VMD for" in line:
                return line.strip()
    except (OSError, subprocess.SubprocessError):
        pass
    return "unknown"


def main(argv: list[str] | None = None) -> int:
    # Dispatch subcommands by inspecting argv rather than converting to argparse
    # subparsers, which would change the existing `ariadne -i ... -o ...` form.
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] == "view":
        return view_module.main(argv[1:])
    if argv and argv[0] == "monitor":
        from . import monitor as monitor_module
        return monitor_module.main(argv[1:])
    if argv and argv[0] == "compare":
        from . import compare as compare_module
        return compare_module.main(argv[1:])
    if argv and argv[0] == "linkmap":
        from . import linkmap as linkmap_module
        return linkmap_module.main(argv[1:])
    if argv and argv[0] == "coords":
        from . import coords as coords_module
        return coords_module.main(argv[1:])

    args = build_arg_parser().parse_args(argv)

    # --- configuration -----------------------------------------------------
    try:
        params = config_mod.load_config(args.input)
        input_text = args.input.read_text()
        # The input file supplies the default frame selection so that one file
        # can describe a whole study; --frames on the command line overrides it.
        frames_spec = args.frames
        if frames_spec is None:
            frames_spec = config_mod.parse_frames_key(input_text)
        order_name = args.order or config_mod.parse_order_key(input_text)
    except (config_mod.ConfigError, OSError) as exc:
        return _fail(str(exc), EXIT_USAGE)

    if not args.prmtop.exists():
        return _fail(f"topology not found: {args.prmtop}", EXIT_PREFLIGHT)

    outdir = args.output
    couplings_csv = outdir / "couplings.csv"
    run_json = outdir / "run.json"

    # The clobber and resume guards run before the remaining preflight checks:
    # "this directory already holds a run" is the message most worth surfacing
    # first, since acting on it prevents data loss rather than merely failing.
    if couplings_csv.exists() and not args.resume:
        return _fail(
            f"{outdir} already holds a run; pass --resume to continue it "
            f"or choose another output directory",
            EXIT_PREFLIGHT,
        )

    if args.resume and run_json.exists():
        previous = json.loads(run_json.read_text()).get("params", {})
        current = params.as_dict()
        differences = [
            f"{key}: previous {previous[key]!r} vs now {current[key]!r}"
            for key in sorted(set(previous) & set(current))
            if previous.get(key) != current.get(key)
        ]
        if differences:
            return _fail(
                "cannot resume: parameters differ from the existing run:\n  "
                + "\n  ".join(differences),
                EXIT_PREFLIGHT,
            )

    if shutil.which("vmd") is None:
        return _fail("vmd is not on PATH", EXIT_PREFLIGHT)
    if shutil.which("pathcore") is None:
        return _fail("pathcore is not on PATH", EXIT_PREFLIGHT)
    if not args.trajectory.exists():
        return _fail(f"trajectory not found: {args.trajectory}", EXIT_PREFLIGHT)

    try:
        meta = ncmeta.read_meta(args.trajectory)
    except ncmeta.NetCDFError as exc:
        return _fail(str(exc), EXIT_PREFLIGHT)

    try:
        selected = plan.parse_frame_spec(frames_spec, meta.n_frames)
        ordered = plan.order_frames(selected, order_name)
        statuses = writer.read_completed_statuses(couplings_csv) if args.resume else {}
        todo = plan.remaining_frames(ordered, statuses)
    except plan.PlanError as exc:
        return _fail(str(exc), EXIT_USAGE)

    if not todo:
        print("Nothing to do: every selected frame is already computed.")
        return EXIT_OK

    # Frames computed by earlier invocations. A completed run deletes its
    # scratch directory, so the CSVs are the only surviving record of them;
    # rebuilding the outputs from this invocation's scratch alone would drop
    # every frame it did not recompute.
    preserved: list[parse.FrameRecord] = []
    if args.resume:
        recomputing = set(todo)
        preserved = [
            record
            for record in writer.read_records(couplings_csv, outdir / "paths.csv")
            if record.frame not in recomputing
        ]

    print(f"Trajectory: {meta.n_frames} frames, {meta.n_atoms} atoms")
    print(f"Selected:   {len(selected)} frames; {len(todo)} still to compute "
          f"({order_name} order)")

    # The probe frame is the first frame of the computing order: with the
    # halving order, the start of the selection.
    probe_frame, rest = todo[0], todo[1:]
    scratch = outdir / "scratch"

    try:
        probe_chunks = plan.deal_chunks([probe_frame], 1)
        rest_chunks = plan.deal_chunks(rest, args.workers)
    except plan.PlanError as exc:
        return _fail(str(exc), EXIT_USAGE)

    if args.dry_run:
        print(f"Probe frame: {probe_frame}")
        for chunk in rest_chunks:
            head = " ".join(str(f) for f in chunk.frames[:8])
            more = " ..." if len(chunk.frames) > 8 else ""
            print(f"  chunk{chunk.index:02d}: {len(chunk.frames)} frames ({head}{more})")
        return EXIT_OK

    outdir.mkdir(parents=True, exist_ok=True)
    keep_coords = not args.no_coords
    # Workers append to frames.tsv, so chunk directories left by an earlier,
    # interrupted invocation would feed stale rows to this one.
    for phase in ("probe", "rest"):
        shutil.rmtree(scratch / phase, ignore_errors=True)

    # Keep the input file next to the results, so a checkpointed run can be
    # resumed from the repository alone.
    input_copy = outdir / "pathways.in"
    if not input_copy.exists() or input_copy.resolve() != args.input.resolve():
        if not input_copy.exists() or input_copy.read_text() != input_text:
            writer.atomic_write_text(input_copy, input_text)

    started_at = datetime.datetime.now().astimezone().isoformat()
    prmtop_sha = _sha256(args.prmtop)
    vmd_version = _vmd_version()

    def write_run_json(status: str, interrupted: bool, frames_done: int) -> None:
        traj_stat = args.trajectory.stat()
        writer.write_run_json(run_json, {
            "tool": "ariadne",
            "status": status,
            "started_at": started_at,
            "written_at": datetime.datetime.now().astimezone().isoformat(),
            "params": params.as_dict(),
            "input_file": input_text,
            "include_water": args.water,
            "effective_bridge": params.effective_bridge(args.water),
            "frame_order": order_name,
            "prmtop": {"path": str(args.prmtop.resolve()), "sha256": prmtop_sha},
            "trajectory": {
                "path": str(args.trajectory.resolve()),
                "bytes": traj_stat.st_size,
                "mtime": datetime.datetime.fromtimestamp(traj_stat.st_mtime).isoformat(),
                "n_frames": meta.n_frames,
                "n_atoms": meta.n_atoms,
                "first_time_ps": meta.times[0] if meta.times else None,
                "last_time_ps": meta.times[-1] if meta.times else None,
            },
            "vmd": vmd_version,
            "plugin": "pathways 1.4",
            "pathcore": shutil.which("pathcore"),
            "frames_requested": len(selected),
            "frames_computed": frames_done,
            "workers": args.workers,
            "interrupted": interrupted,
        })

    # Written before any frame runs, so a checkpointed run carries its
    # parameters and the --resume guard above can protect it.
    write_run_json("running", False, 0)

    checkpointer = None
    if args.checkpoint is not None:
        try:
            checkpointer = checkpoint.Checkpointer(
                outdir, args.checkpoint, push=not args.checkpoint_no_push
            )
        except checkpoint.CheckpointError as exc:
            return _fail(str(exc), EXIT_USAGE)
        print(f"Checkpoints every {args.checkpoint:g} min to {checkpointer.root}"
              + ("" if checkpointer.push else " (commit only, no push)"))

    def describe(c: live.Collector) -> str:
        done = sum(1 for f in selected if f in c.records)
        return f"{done}/{len(selected)} frames"

    def on_update(c: live.Collector) -> None:
        if checkpointer is not None and c.n_new:
            checkpointer.maybe(describe(c))

    collector = live.Collector(
        outdir, meta, selected, ordered, preserved=preserved,
        keep_coords=keep_coords, frame_order_name=order_name, on_update=on_update,
    )
    collector.write_progress()

    server = None
    if args.monitor is not None:
        from . import monitor as monitor_module
        server = monitor_module.start_background(outdir, port=args.monitor)
        print(f"Monitor: {server.url}")

    # A container being reclaimed, or `kill`, sends SIGTERM: treat it like
    # Ctrl-C so the workers stop, the outputs are flushed and a final
    # checkpoint is taken.
    def on_sigterm(_signum, _frame):
        raise KeyboardInterrupt
    previous_handler = signal.signal(signal.SIGTERM, on_sigterm)

    results: list[runner.WorkerResult] = []
    interrupted = False
    try:
        # --- probe ---------------------------------------------------------
        print(f"Probe frame {probe_frame} ...", flush=True)
        started = time.time()
        collector.watch("probe", scratch / "probe", probe_chunks)
        probe_results = runner.run_chunks(
            probe_chunks, scratch / "probe", args.prmtop, args.trajectory,
            params, args.water, WORKER_TCL, coords=keep_coords,
        )
        probe_elapsed = time.time() - started
        probe = probe_results[0]
        if not probe.done:
            return _fail(
                f"the probe frame failed, so the full run was not started.\n"
                f"--- worker output ---\n{probe.log[-4000:]}",
                EXIT_PREFLIGHT,
            )
        print(f"Probe frame took {probe_elapsed:.1f}s")
        if rest:
            # The probe ran alone, so it does not see the memory contention that
            # slows concurrent workers -- measured at ~2x at 4 workers and ~6x at
            # 8 on this machine. Report a floor rather than a figure that reads
            # like a prediction and is wrong by 2-4x.
            n_waves = -(-len(rest) // max(1, args.workers))
            print(f"Remaining: {len(rest)} frames in {n_waves} wave(s) across "
                  f"{args.workers} workers; at least "
                  f"{probe_elapsed * n_waves / 60:.1f} min "
                  f"(concurrent frames run slower than the probe)")

        collector.set_reference(scratch / "probe" / "chunk00")
        collector.tick()
        results = list(probe_results)

        # --- full run ------------------------------------------------------
        if rest:
            collector.watch("rest", scratch / "rest", rest_chunks)
            results += runner.run_chunks(
                rest_chunks, scratch / "rest", args.prmtop, args.trajectory,
                params, args.water, WORKER_TCL,
                on_tick=collector.tick, coords=keep_coords,
            )
    except KeyboardInterrupt:
        interrupted = True
        print("\nInterrupted; writing what has completed so far.", file=sys.stderr)
    finally:
        signal.signal(signal.SIGTERM, previous_handler)

    collector.poll()
    collector.status = "interrupted" if interrupted else "finished"
    collector.write()
    latest_records = collector.merged()
    frames_done_now = len([f for f in todo if f in collector.records])

    # --- provenance --------------------------------------------------------
    write_run_json(collector.status, interrupted, frames_done_now)
    if checkpointer is not None:
        checkpointer.final(describe(collector)
                           + (" (interrupted)" if interrupted else " (finished)"))
    if server is not None:
        server.stop()

    failed = [r for r in results if not r.done]
    error_frames = [r for r in latest_records if r.status == parse.STATUS_ERROR]
    ok_frames = [r for r in latest_records if r.status == parse.STATUS_OK]

    # Scratch is the only record of *why* something failed, so keep it whenever
    # anything did -- including frames that errored while their worker exited
    # cleanly, which is the common case when a plugin call fails per frame.
    if not args.keep_raw and not failed and not error_frames and not interrupted:
        shutil.rmtree(scratch, ignore_errors=True)

    print(f"Wrote {outdir}/couplings.csv, paths.csv, run.json, summary.txt, progress.json")
    if error_frames:
        print(f"{len(error_frames)} frame(s) failed; worker logs kept under "
              f"{scratch}", file=sys.stderr)
    if failed:
        for result in failed:
            print(f"chunk{result.chunk.index:02d} failed "
                  f"(exit {result.returncode}); see scratch/", file=sys.stderr)
        return EXIT_WORKER_FAILED
    if not ok_frames:
        print("no frame produced a pathway; the run yielded nothing usable",
              file=sys.stderr)
        return EXIT_WORKER_FAILED
    return EXIT_OK
