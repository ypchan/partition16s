"""Atomic TSV/gzip publication and content-addressed resume validation."""

import csv
import gzip
import hashlib
import json
import os
import sys
import tempfile
import time
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from threading import Event, Lock, Thread

from rich.console import Console

from .fasta import open_text
from .projection import FIELDS
from .reporting import EVENT_PREFIX, ProgressDisplay, format_event


def timestamp() -> str:
    return datetime.now(timezone.utc).isoformat()


class RunProgress:
    """Report stage changes and wall-clock heartbeats even during a blocked read."""

    def __init__(self, log: Path, console: Console, interval: int, log_format: str = "text"):
        self.log = log
        self.log_format = log_format
        self.display = ProgressDisplay(console)
        self.interval = interval
        self._stop = Event()
        self._lock = Lock()
        self._thread = Thread(target=self._heartbeat, name="run-progress", daemon=True)
        self._stage = ""
        self._reported = 0

    def __enter__(self):
        self._thread.start()
        return self

    def __exit__(self, *exc):
        self._stop.set()
        self._thread.join()
        with self._lock:
            self._finish_locked(success=exc[0] is None)

    def event(self, event: str, *, display: bool = True, **values) -> None:
        record = {"event": event, **values}
        message = format_event(record)
        lines = []
        if self.log_format == "json" or (event == "TASK_DONE" and "identity" in record):
            if self.log_format == "text":
                record["text_summary"] = True
            lines.append(EVENT_PREFIX + json.dumps(record, sort_keys=True))
        if self.log_format == "text":
            lines.append(message)
        with self.log.open("a", encoding="utf-8") as handle:
            handle.write("\n".join(lines) + "\n")
        if display:
            self.display.show(record, message)

    def begin(self, stage: str, unit: str, *, path: Path | None = None, total: int | None = None):
        with self._lock:
            self._finish_locked()
            self._stage = stage
            self._unit = unit
            self._path = path
            self._total = total
            self._count = 0
            self._start = time.monotonic()
            self._report("start")

    def update(self, count: int):
        with self._lock:
            self._count = count

    def finish_stage(self):
        with self._lock:
            self._finish_locked()

    def _finish_locked(self, *, success: bool = True):
        try:
            if self._stage and self._count and (success or self._count != self._reported):
                self._report("end" if success else "update")
        finally:
            self._stage = ""
            self.display.clear()

    def _heartbeat(self):
        while not self._stop.wait(self.interval):
            with self._lock:
                if self._stage:
                    self._report("update")

    def _report(self, phase: str):
        elapsed = time.monotonic() - self._start
        rate = self._count / elapsed if elapsed else 0.0
        values = {
            "stage": self._stage,
            "phase": phase,
            self._unit: self._count,
            self._unit + "_per_s": round(rate, 2),
            "elapsed_s": round(elapsed, 2),
        }
        if self._total is not None:
            values["total_" + self._unit] = self._total
            if rate:
                values["eta_s"] = round(max(0, self._total - self._count) / rate, 1)
        if self._path is not None:
            values["path"] = str(self._path)
        now = datetime.now(timezone.utc).isoformat(timespec="seconds")
        self.event("TASK_PROGRESS", time=now, **values)
        self._reported = self._count


def sha256_file(path: Path, progress: RunProgress | None = None, stage: str = "hash_input") -> str:
    if progress is not None:
        progress.begin(stage, "bytes", path=path, total=path.stat().st_size)
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
            if progress is not None:
                progress.update(handle.tell())
    return digest.hexdigest()


@contextmanager
def atomic_output(path: str, force: bool = False):
    """A final file appears only after success; stdout may be partial on failure."""
    if path == "-":
        yield sys.stdout
        return
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(prefix="." + target.name + ".", suffix=".tmp", dir=target.parent)
    os.close(descriptor)
    temporary = Path(temporary)
    try:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(temporary, "wt", encoding="utf-8", newline="") as handle:
            yield handle
        # Exclusive link avoids a check-then-rename race with another writer.
        if force:
            os.replace(temporary, target)
        else:
            os.link(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def validated_resume(output: Path, log: Path, identity: dict, progress: RunProgress | None = None) -> bool:
    """Trust only the last structured completion and validated output bytes/schema."""
    if not output.is_file() or not log.is_file():
        return False
    completed = None
    if progress is not None:
        progress.begin("resume_scan_log", "lines", path=log)
    with log.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if progress is not None and number % 1024 == 0:
                progress.update(number)
            if not line.startswith(EVENT_PREFIX):
                continue
            try:
                record = json.loads(line[len(EVENT_PREFIX) :])
            except json.JSONDecodeError:
                continue
            if record.get("event") == "TASK_DONE":
                completed = record
    if not completed or completed.get("identity") != identity:
        return False
    expected = completed.get("records")
    if not isinstance(expected, int) or expected <= 0:
        return False
    if completed.get("output_sha256") != sha256_file(output, progress, "resume_hash_output"):
        return False
    count = 0
    if progress is not None:
        progress.begin("resume_check_rows", "records", path=output, total=expected)
    try:
        with open_text(output) as handle:
            reader = csv.reader(handle, delimiter="\t")
            if next(reader, None) != list(FIELDS):
                return False
            for row in reader:
                if len(row) != len(FIELDS):
                    return False
                count += 1
                if progress is not None and count % 1024 == 0:
                    progress.update(count)
    except (OSError, EOFError, UnicodeError):
        return False
    if progress is not None:
        progress.update(count)
    return count == expected


@contextmanager
def atomic_directory(target: Path):
    """Publish all output files together only after input and writers have closed."""
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{target.name}.", dir=target.parent) as temporary:
        stage = Path(temporary)
        yield stage
        if target.exists() or target.is_symlink():
            raise FileExistsError(f"Output appeared during processing: {target}")
        stage.rename(target)
