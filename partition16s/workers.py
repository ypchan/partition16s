"""Bounded, input-ordered batches for the streaming region caller."""

from collections import deque
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from itertools import islice

from .projection import Projector

# 32 full SILVA alignments contain 1.6 MB of sequence before projection.
BATCH_SIZE = 32


def projected_batches(
    records: Iterator[tuple[str, str]], projector: Projector, threshold: float, mode: str, workers: int
) -> Iterator[tuple[str, int, int]]:
    batches = iter(lambda: list(islice(records, BATCH_SIZE)), [])
    if workers == 1:
        for batch in batches:
            yield projector.batch_rows(batch, threshold, mode)
        return

    # NumPy runs the batch kernels outside the GIL. Threads share the reference
    # and avoid sending 50,000 characters per ASV through a process pipe.
    with ThreadPoolExecutor(max_workers=workers, thread_name_prefix="projection") as pool:
        pending = deque()
        try:
            for batch in batches:
                pending.append(pool.submit(projector.batch_rows, batch, threshold, mode))
                while pending and (len(pending) >= workers or pending[0].done()):
                    yield pending.popleft().result()
            while pending:
                yield pending.popleft().result()
        finally:
            for future in pending:
                future.cancel()
