"""Primer and core extraction from the same projection used for region calls."""

import csv
import sys
from collections import Counter
from collections.abc import Iterator
from contextlib import ExitStack
from dataclasses import dataclass, field
from functools import partial
from io import StringIO
from pathlib import Path
from typing import TextIO

from .fasta import iter_fasta
from .output import RunProgress
from .primers import Target
from .projection import FIELDS as REGION_FIELDS
from .projection import Projector
from .workers import ordered_batches

DEFAULT_MIN_LENGTH = 50
GAP_BYTES = b"-.~"
DNA = bytes.maketrans(b"U", b"T")
FIELDS = (
    "asv_id",
    "status",
    "asv_ecoli_start",
    "asv_ecoli_end",
    "occupied_v4_sites",
    "observed_fraction",
    "fragment_bp",
    "internal_inserted_bp",
    "ambiguous_bp",
    "fasta_action",
)


def unique_alignments(handle: TextIO, pending: set[str] | None) -> Iterator[tuple[str, str]]:
    """Raw runs already track remaining IDs, so they never need a second set."""
    seen: set[bytes] = set()
    for name, sequence in iter_fasta(handle, defer_alphabet_check=True):
        if pending is None:
            # UTF-8 keys preserve exact equality and reduce per-ID memory on large runs.
            key = name.encode("utf-8")
            if key in seen:
                raise ValueError(f"Duplicate aligned ASV ID: {name}")
            seen.add(key)
        else:
            if name not in pending:
                raise ValueError(f"Unexpected or duplicate SINA output ID: {name}")
            pending.remove(name)
        yield name, sequence


@dataclass(frozen=True)
class ExtractionPlan:
    targets: list[Target]
    min_length: int
    call_regions: bool
    threshold: float
    coverage_mode: str


@dataclass
class Fragments:
    spanning: str
    partial: str
    qc: str
    counts: Counter[str]
    lengths: Counter[tuple[str, int]]


@dataclass
class BatchResult:
    size: int
    regions: str
    unmapped: int
    fragments: list[Fragments]


def extract_batch(
    records: list[tuple[str, str]], *, projector: Projector, plan: ExtractionPlan
) -> BatchResult:
    batch = projector.map_batch(records)
    endpoints = batch.endpoints()
    if plan.call_regions:
        regions, _, unmapped = projector.region_rows(records, batch, plan.threshold, plan.coverage_mode)
    else:
        regions = ""
        unmapped = sum(start is None for start, _ in endpoints)
    fragments = [
        format_target(records, target, endpoints, batch.target_sites(target.region), plan.min_length)
        for target in plan.targets
    ]
    return BatchResult(len(records), regions, unmapped, fragments)


def format_target(
    records: list[tuple[str, str]],
    target: Target,
    endpoints: list[tuple[int | None, int | None]],
    sites: list[int],
    min_length: int,
) -> Fragments:
    region = target.region
    interval = target.interval
    reference_bp = target.length
    missing = "no_target" if target.forward else "no_v4"
    spanning, partial_fasta = [], []
    qc = StringIO(newline="")
    table = csv.writer(qc, delimiter="\t", lineterminator="\n")
    counts = Counter()
    lengths = Counter()
    for (name, sequence), (asv_start, asv_end), occupied in zip(records, endpoints, sites, strict=True):
        # Validation has already established ASCII. Normalize only the retained bases.
        fragment = (
            sequence[interval]
            .encode("ascii")
            .translate(None, GAP_BYTES)
            .upper()
            .translate(DNA)
            .decode("ascii")
        )
        if asv_start is None:
            status = "unmapped"
        elif not occupied:
            status = missing + "_anchor" if fragment else missing
        elif asv_start <= region.start and asv_end >= region.end:
            status = "spanning"
        else:
            status = "partial"
        fasta_action = "not_written"
        if status in ("spanning", "partial"):
            if len(fragment) < min_length:
                fasta_action = "too_short"
            else:
                output = spanning if status == "spanning" else partial_fasta
                output.append(f">{name}\n{fragment}\n")
                fasta_action = "written"
                lengths[status, len(fragment)] += 1
        counts["too_short" if fasta_action == "too_short" else status] += 1
        ambiguous = len(fragment) - sum(fragment.count(base) for base in "ACGT")
        table.writerow(
            (
                name,
                status,
                asv_start or "NA",
                asv_end or "NA",
                occupied,
                f"{occupied / reference_bp:.6f}",
                len(fragment),
                len(fragment) - occupied,
                ambiguous,
                fasta_action,
            )
        )
    return Fragments("".join(spanning), "".join(partial_fasta), qc.getvalue(), counts, lengths)


class TargetWriter:
    """A single ordered writer owns all files and counters for one target."""

    def __init__(self, stack: ExitStack, directory: Path, target: Target):
        self.stem = target.stem
        self.full = stack.enter_context((directory / f"{self.stem}.fasta").open("w", encoding="utf-8"))
        self.partial = stack.enter_context(
            (directory / f"{self.stem}.partial.fasta").open("w", encoding="utf-8")
        )
        self.qc = stack.enter_context(
            (directory / f"{self.stem}.qc.tsv").open("w", encoding="utf-8", newline="")
        )
        self.table = csv.writer(self.qc, delimiter="\t", lineterminator="\n")
        fields = list(FIELDS)
        if target.forward:
            fields[fields.index("occupied_v4_sites")] = "occupied_target_sites"
        self.table.writerow(fields)
        self.lengths = Counter()
        self.counts = Counter()

    def write(self, result: Fragments) -> None:
        self.full.write(result.spanning)
        self.partial.write(result.partial)
        self.qc.write(result.qc)
        self.lengths.update(result.lengths)
        self.counts.update(result.counts)

    def missing(self, name: str) -> None:
        self.table.writerow((name, "not_returned", *("NA",) * (len(FIELDS) - 3), "not_written"))
        self.counts["not_returned"] += 1

    def summarize(self, directory: Path, total: int) -> None:
        if self.counts.total() != total:
            raise RuntimeError(f"QC count mismatch for {self.stem}")
        with (directory / f"{self.stem}.lengths.tsv").open("w", encoding="utf-8") as handle:
            handle.write("status\tfragment_bp\tcount\n")
            for (status, length), count in sorted(self.lengths.items()):
                handle.write(f"{status}\t{length}\t{count}\n")


@dataclass
class RunStats:
    records: int = 0
    unmapped: int = 0
    counts: dict[str, Counter[str]] = field(default_factory=dict)


def extract(
    handle: TextIO,
    directory: Path,
    projector: Projector,
    plan: ExtractionPlan,
    pending: set[str] | None,
    workers: int,
    progress: RunProgress,
    stats: RunStats,
) -> None:
    process = partial(extract_batch, projector=projector, plan=plan)
    with ExitStack() as stack:
        regions = None
        if plan.call_regions:
            regions = stack.enter_context((directory / "regions.tsv").open("w", encoding="utf-8", newline=""))
            regions.write("\t".join(REGION_FIELDS) + "\n")
        outputs = [TargetWriter(stack, directory, t) for t in plan.targets]
        stats.counts = {out.stem: out.counts for out in outputs}
        records = unique_alignments(handle, pending)
        for batch in ordered_batches(records, process, workers):
            if regions is not None:
                regions.write(batch.regions)
            for out, result in zip(outputs, batch.fragments, strict=True):
                out.write(result)
            stats.records += batch.size
            stats.unmapped += batch.unmapped
            progress.update(stats.records)
        if pending:
            if plan.call_regions:
                raise ValueError(f"SINA omitted {len(pending)} ASVs required for regions.tsv")
            for name in sorted(pending):
                for out in outputs:
                    out.missing(name)
                stats.records += 1
                if stats.records % 1024 == 0:
                    progress.update(stats.records)
            progress.update(stats.records)
        if not stats.records:
            raise ValueError("Empty alignment FASTA")
        for out in outputs:
            out.summarize(directory, stats.records)


def main(argv=None) -> int:
    """Legacy executable names and positional syntax use the unified CLI."""
    from .cli import main as run_cli

    name = Path(sys.argv[0]).name
    prog = name if name in ("extract16s", "extract-v4") else "extractv4"
    return run_cli(argv, prog=prog)


if __name__ == "__main__":
    raise SystemExit(main())
