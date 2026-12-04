"""Commit and push a run's durable outputs to git on a timer.

Long runs outlive the machines they start on: a cloud container is reclaimed
after inactivity and takes its disk with it. Writing the output directory
inside a git checkout and checkpointing it every few minutes means a reset
loses only the frames in flight; `ariadne ... --resume` picks up from the
last commit.

Only an explicit list of small text files is ever staged, never `git add -A`,
so a trajectory, the scratch directory or the coordinate store cannot end up
in a commit by accident. A failed commit or push is reported and the run goes
on: a checkpoint must never be the thing that stops a calculation.
"""

from __future__ import annotations

import subprocess
import sys
import threading
import time
from pathlib import Path

__all__ = ["CHECKPOINT_FILES", "CheckpointError", "Checkpointer"]

CHECKPOINT_FILES = (
    "couplings.csv",
    "paths.csv",
    "summary.txt",
    "run.json",
    "progress.json",
    "pathways.in",
)

_PUSH_ATTEMPTS = 4


class CheckpointError(RuntimeError):
    """Raised when checkpointing is requested for a directory outside git."""


def _git(root: Path, *args: str, timeout: float = 120) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", "-C", str(root), *args],
        capture_output=True, text=True, timeout=timeout, stdin=subprocess.DEVNULL,
    )


def _log(message: str) -> None:
    print(f"checkpoint: {message}", file=sys.stderr, flush=True)


class Checkpointer:
    """Periodically commit (and push) the whitelisted outputs of one run."""

    def __init__(
        self,
        outdir: Path,
        minutes: float,
        push: bool = True,
        run_name: str | None = None,
    ) -> None:
        self.outdir = Path(outdir).resolve()
        self.interval = max(0.0, minutes * 60.0)
        self.push = push
        self.run_name = run_name or self.outdir.name
        self.outdir.mkdir(parents=True, exist_ok=True)
        probe = _git(self.outdir, "rev-parse", "--show-toplevel")
        if probe.returncode != 0:
            raise CheckpointError(
                f"--checkpoint needs the output directory inside a git checkout; "
                f"{self.outdir} is not ({probe.stderr.strip() or 'git rev-parse failed'})"
            )
        self.root = Path(probe.stdout.strip())
        self.last = time.monotonic()
        self.count = 0
        self._thread: threading.Thread | None = None
        self._lock = threading.Lock()

    # ---------------------------------------------------------------- public

    def maybe(self, describe: str) -> None:
        """Start a background checkpoint if the interval has elapsed."""
        if time.monotonic() - self.last < self.interval:
            return
        if self._thread is not None and self._thread.is_alive():
            return
        self.last = time.monotonic()
        self._thread = threading.Thread(
            target=self._checkpoint, args=(describe,), daemon=True
        )
        self._thread.start()

    def final(self, describe: str) -> bool:
        """Checkpoint now and wait for it; used at the end and on interrupt."""
        if self._thread is not None:
            self._thread.join()
        return self._checkpoint(describe)

    # ---------------------------------------------------------------- work

    def _paths(self) -> list[str]:
        return [
            str((self.outdir / name).relative_to(self.root))
            for name in CHECKPOINT_FILES
            if (self.outdir / name).exists()
        ]

    def _checkpoint(self, describe: str) -> bool:
        with self._lock:
            try:
                return self._commit_and_push(describe)
            except (OSError, subprocess.SubprocessError) as exc:
                _log(f"failed: {exc}")
                return False

    def _commit_and_push(self, describe: str) -> bool:
        paths = self._paths()
        if not paths:
            return False
        added = _git(self.root, "add", "--", *paths)
        if added.returncode != 0:
            _log(f"git add failed: {added.stderr.strip()}")
            return False
        staged = _git(self.root, "diff", "--cached", "--quiet", "--", *paths)
        if staged.returncode == 0:
            return True  # nothing changed since the last checkpoint
        message = f"ARIADNE checkpoint: {self.run_name} {describe}"
        committed = _git(self.root, "commit", "-q", "-m", message, "--", *paths)
        if committed.returncode != 0:
            _log(f"git commit failed: {committed.stderr.strip() or committed.stdout.strip()}")
            return False
        self.count += 1
        _log(f"committed ({describe})")
        if self.push:
            return self._push()
        return True

    def _push(self) -> bool:
        branch = _git(self.root, "rev-parse", "--abbrev-ref", "HEAD").stdout.strip()
        if not branch or branch == "HEAD":
            _log("not on a branch; committed locally, not pushed")
            return False
        delay = 2.0
        for attempt in range(1, _PUSH_ATTEMPTS + 1):
            pushed = _git(self.root, "push", "-q", "-u", "origin", branch, timeout=300)
            if pushed.returncode == 0:
                _log(f"pushed to origin/{branch}")
                return True
            _log(f"push attempt {attempt} failed: {pushed.stderr.strip()}")
            if attempt < _PUSH_ATTEMPTS:
                time.sleep(delay)
                delay *= 2
        _log("push failed; the commit is kept locally and the run continues")
        return False
