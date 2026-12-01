"""Production timing measured by the local MD client."""

from pathlib import Path
from shutil import get_terminal_size
import sys
from time import perf_counter

PROGRESS_FILE = "local-progress.log"


class ProgressRecorder:
    """Record completed client steps after acknowledgment by the cavity server."""

    def __init__(self, run_dir: Path):
        self.path = run_dir / PROGRESS_FILE
        self.started_at = None
        self.completed = 0
        self.elapsed = 0.0
        self.last_written_step = None
        self.last_written_time = 0.0

    def start(self) -> None:
        self.started_at = perf_counter()
        self.flush()

    def record(self, completed: int, *, final: bool = False) -> None:
        self.completed = completed
        self.elapsed = perf_counter() - self.started_at
        if final or self.elapsed - self.last_written_time >= 0.5:
            self.flush()

    def flush(self) -> None:
        if self.started_at is not None and self.completed != self.last_written_step:
            with self.path.open("a", encoding="ascii") as handle:
                handle.write(f"{self.completed} {self.elapsed:.9f}\n")
            self.last_written_step = self.completed
            self.last_written_time = self.elapsed


def format_elapsed(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.2f} s"
    hours, remainder = divmod(int(seconds), 3600)
    minutes, seconds = divmod(remainder, 60)
    return f"{hours}h {minutes:02d}m" if hours else f"{minutes}m {seconds:02d}s"


class ProgressDisplay:
    """Read the client's progress without mixing it with diagnostic output."""

    def __init__(self, run_dir: Path, total: int, dt_fs: float):
        self.path = run_dir / PROGRESS_FILE
        self.total = total
        self.dt_fs = dt_fs
        self.stream = sys.stdout
        self.columns = get_terminal_size().columns if self.stream.isatty() else 0
        self.completed = 0
        self.elapsed = 0.0
        self.offset = 0
        self.last_printed_step = None
        self.last_printed_time = 0.0
        self.line_width = 0

    def refresh(self) -> None:
        try:
            handle = self.path.open("rb")
        except FileNotFoundError:
            return
        with handle:
            handle.seek(self.offset)
            for line in handle:
                if not line.endswith(b"\n"):
                    break
                steps, elapsed = line.split()
                self.completed, self.elapsed = int(steps), float(elapsed)
                self.offset += len(line)

        now = perf_counter()
        interval = 0.5 if self.columns else 10.0
        if self.completed == self.last_printed_step:
            return
        if (self.last_printed_step is not None and self.completed != self.total
                and now - self.last_printed_time < interval):
            return

        fraction = self.completed / self.total
        filled = int(10 * fraction)
        bar = "=" * filled + "-" * (10 - filled)
        rate = self.completed / self.elapsed if self.elapsed > 0 else 0.0
        eta = "--"
        if self.completed == self.total:
            eta = "0 s"
        elif self.completed >= 3 and self.elapsed >= 1.0:
            eta = format_elapsed((self.total - self.completed) / rate)
        line = (
            f"MD [{bar}] {fraction:5.1%} | {self.completed}/{self.total} | "
            f"{format_elapsed(self.elapsed)} | {rate:.2f} steps/s | ETA {eta} | "
            f"{self.completed * self.dt_fs:.3f} fs"
        )
        if self.columns and len(line) >= self.columns:
            elapsed = format_elapsed(self.elapsed).replace(" ", "")
            line = (
                f"MD [{bar}] {fraction:.1%} {self.completed}/{self.total} "
                f"{elapsed} {rate:.2f}step/s ETA {eta.replace(' ', '')} "
                f"{self.completed * self.dt_fs / 1000:.4g}ps"
            )
        if self.columns:
            line = line[: self.columns - 1]
            print("\r" + line.ljust(self.line_width), end="", file=self.stream, flush=True)
            self.line_width = len(line)
        else:
            print(line, file=self.stream, flush=True)
        self.last_printed_step = self.completed
        self.last_printed_time = now

    def finish(self) -> None:
        if self.line_width:
            print(file=self.stream, flush=True)
            self.line_width = 0
