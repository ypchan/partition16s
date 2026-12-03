"""Atomic TSV/gzip publication and content-addressed resume validation."""

import csv
import gzip
import hashlib
import json
import os
import sys
import tempfile
from contextlib import contextmanager
from pathlib import Path

from .fasta import open_text
from .projection import FIELDS


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def log_event(log: Path, event: str, **values) -> None:
    with log.open("a", encoding="utf-8") as handle:
        handle.write("PARTITION16S " + json.dumps({"event": event, **values}, sort_keys=True) + "\n")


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


def validated_resume(output: Path, log: Path, identity: dict) -> bool:
    """Trust only the last structured completion and validated output bytes/schema."""
    if not output.is_file() or not log.is_file():
        return False
    completed = None
    with log.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("PARTITION16S "):
                continue
            try:
                record = json.loads(line[len("PARTITION16S ") :])
            except json.JSONDecodeError:
                continue
            if record.get("event") == "TASK_DONE":
                completed = record
    if not completed or completed.get("identity") != identity:
        return False
    if completed.get("output_sha256") != sha256_file(output):
        return False
    count = 0
    try:
        with open_text(output) as handle:
            reader = csv.reader(handle, delimiter="\t")
            if next(reader, None) != list(FIELDS):
                return False
            for row in reader:
                if len(row) != len(FIELDS):
                    return False
                count += 1
    except (OSError, EOFError, UnicodeError):
        return False
    return count > 0 and count == completed.get("records")
