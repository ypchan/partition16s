"""Bounded, input-ordered batches for aligned FASTA processing."""

from collections import deque
from collections.abc import Callable, Iterator
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from itertools import islice
from typing import TypeVar

from .projection import Projector

# 32 full SILVA alignments contain 1.6 MB of sequence before projection.
BATCH_SIZE = 32
BatchResult = TypeVar("BatchResult")


def ordered_batches(
    records: Iterator[tuple[str, str]],
    process: Callable[[list[tuple[str, str]]], BatchResult],
    workers: int,
) -> Iterator[BatchResult]:
    batches = iter(lambda: list(islice(records, BATCH_SIZE)), [])
    if workers == 1:
        for batch in batches:
            yield process(batch)
        return

    # NumPy runs the batch kernels outside the GIL. Threads share the reference
    # and avoid sending 50,000 characters per ASV through a process pipe.
    with ThreadPoolExecutor(max_workers=workers, thread_name_prefix="projection") as pool:
        pending = deque()
        try:
            for batch in batches:
                pending.append(pool.submit(process, batch))
                while pending and (len(pending) >= workers or pending[0].done()):
                    yield pending.popleft().result()
            while pending:
                yield pending.popleft().result()
        finally:
            for future in pending:
                future.cancel()


def projected_batches(
    records: Iterator[tuple[str, str]], projector: Projector, threshold: float, mode: str, workers: int
) -> Iterator[tuple[str, int, int]]:
    return ordered_batches(records, partial(projector.batch_rows, threshold=threshold, mode=mode), workers)
