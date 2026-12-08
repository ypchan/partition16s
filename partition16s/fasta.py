"""Strict streaming FASTA reader with bounded per-record memory."""

import gzip
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import TextIO

IUPAC_BASES = b"ACGTURYSWKMBDHVNacgturyswkmbdhvn"
VALIDATION_TABLE = str.maketrans("", "", IUPAC_BASES.decode("ascii") + ".~-")


@contextmanager
def open_text(path: str | Path):
    """UTF-8 text; a .gz suffix selects gzip. '-' means stdin (never closed)."""
    if str(path) == "-":
        yield sys.stdin
    else:
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8", newline=None) as handle:
            yield handle


def iter_fasta(
    handle: TextIO, max_length: int = 50_000, *, defer_alphabet_check: bool = False
) -> Iterator[tuple[str, str]]:
    """IDs are the first header token. Duplicate IDs are retained in record order.

    Global uniqueness is not required; storing every ID would violate bounded
    memory for read collections. The batch projector can validate its own
    alphabet, in which case sequences retain their original case.
    """
    seq_id = None
    parts = []
    length = 0
    for number, raw in enumerate(handle, 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if seq_id is not None:
                if not length:
                    raise ValueError(f"Empty FASTA record: {seq_id}")
                yield seq_id, "".join(parts)
            header = line[1:].split()
            if not header:
                raise ValueError(f"Empty FASTA header at line {number}")
            seq_id, parts, length = header[0], [], 0
        else:
            if seq_id is None:
                raise ValueError(f"Sequence before FASTA header at line {number}")
            if not defer_alphabet_check:
                if line.translate(VALIDATION_TABLE):
                    raise ValueError(f"Invalid nucleotide or whitespace in {seq_id} at line {number}")
                line = line.upper()
            length += len(line)
            if length > max_length:
                raise ValueError(f"Record {seq_id} exceeds {max_length} alignment columns")
            parts.append(line)
    if seq_id is not None:
        if not length:
            raise ValueError(f"Empty FASTA record: {seq_id}")
        yield seq_id, "".join(parts)
