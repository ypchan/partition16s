"""Extract query bases from the V4 core in the original SILVA opt alignment."""

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter
from collections.abc import Iterator
from functools import partial
from io import StringIO
from pathlib import Path
from typing import TextIO

from rich.console import Console
from rich_argparse import RawDescriptionRichHelpFormatter

from . import __version__
from .fasta import iter_fasta, open_text
from .output import RunProgress, sha256_file, timestamp
from .projection import GAPS, Projector
from .reference import REFERENCE_NAME, Region
from .sina import aligned_stream, resolve_sina
from .workers import ordered_batches

DEFAULT_MIN_LENGTH = 50
DNA = str.maketrans("U", "T", GAPS)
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


def input_ids(path: Path, progress: RunProgress | None = None) -> set[str]:
    ids = set()
    if progress is not None:
        progress.begin("validate_raw", "records", path=path)
    with open_text(path) as handle:
        for name, sequence in iter_fasta(handle):
            if name in ids:
                raise ValueError(f"Duplicate ASV ID: {name}")
            if any(gap in sequence for gap in GAPS):
                raise ValueError(f"Gaps in raw ASV: {name}")
            ids.add(name)
            if progress is not None and len(ids) % 1024 == 0:
                progress.update(len(ids))
    if not ids:
        raise ValueError("Empty input FASTA")
    if progress is not None:
        progress.update(len(ids))
    return ids


def unique_alignments(handle: TextIO, pending: set[str] | None) -> Iterator[tuple[str, str]]:
    seen = set()
    for name, sequence in iter_fasta(handle, defer_alphabet_check=True):
        if name in seen:
            raise ValueError(f"Duplicate aligned ASV ID: {name}")
        seen.add(name)
        if pending is not None:
            if name not in pending:
                raise ValueError(f"Unexpected SINA output ID: {name}")
            pending.remove(name)
        yield name, sequence


def extract_batch(
    records: list[tuple[str, str]], *, projector: Projector, region: Region, min_length: int
) -> tuple[str, str, str, Counter[str]]:
    columns = projector.reference.columns[region.start - 1 : region.end]
    start, stop = columns[0] - 1, columns[-1]
    spanning, partial_fasta = [], []
    qc = StringIO(newline="")
    table = csv.writer(qc, delimiter="\t", lineterminator="\n")
    counts = Counter()
    mappings = projector.batch_region_mapping(records, region)
    for (name, sequence), (asv_start, asv_end, occupied) in zip(records, mappings):
        fragment = sequence[start:stop].upper().translate(DNA)
        if asv_start is None:
            status = "unmapped"
        elif not occupied:
            status = "no_v4_anchor" if fragment else "no_v4"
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
        counts["too_short" if fasta_action == "too_short" else status] += 1
        ambiguous = len(fragment) - sum(fragment.count(base) for base in "ACGT")
        table.writerow(
            (
                name,
                status,
                asv_start or "NA",
                asv_end or "NA",
                occupied,
                f"{occupied / len(columns):.6f}",
                len(fragment),
                len(fragment) - occupied,
                ambiguous,
                fasta_action,
            )
        )
    return "".join(spanning), "".join(partial_fasta), qc.getvalue(), counts


def extract(
    handle: TextIO,
    directory: Path,
    projector: Projector,
    region: Region,
    pending: set[str] | None,
    min_length: int,
    *,
    workers: int = 1,
    progress: RunProgress | None = None,
) -> Counter[str]:
    counts = Counter()
    process = partial(extract_batch, projector=projector, region=region, min_length=min_length)
    with (
        (directory / "v4.fasta").open("w") as spanning,
        (directory / "v4.partial.fasta").open("w") as partial_fasta,
        (directory / "v4.qc.tsv").open("w", newline="") as qc,
    ):
        table = csv.writer(qc, delimiter="\t", lineterminator="\n")
        table.writerow(FIELDS)
        for full, fragments, rows, outcomes in ordered_batches(
            unique_alignments(handle, pending), process, workers
        ):
            spanning.write(full)
            partial_fasta.write(fragments)
            qc.write(rows)
            counts.update(outcomes)
            if progress is not None:
                progress.update(counts.total())
        if pending:
            returned = counts.total()
            for number, name in enumerate(sorted(pending), 1):
                table.writerow((name, "not_returned", *("NA",) * (len(FIELDS) - 3), "not_written"))
                if progress is not None and number % 1024 == 0:
                    progress.update(returned + number)
            counts["not_returned"] = len(pending)
            if progress is not None:
                progress.update(counts.total())
        if not counts:
            raise ValueError("Empty alignment FASTA")
    return counts


def add_extraction_options(parser):
    parser.add_argument(
        "--min-length",
        type=int,
        default=DEFAULT_MIN_LENGTH,
        metavar="BP",
        help=f"Minimum ungapped V4 fragment length for FASTA output (default {DEFAULT_MIN_LENGTH} bp)",
    )
    parser.add_argument("--log", type=Path, help="Append live progress to this file (default: <output>.log)")
    parser.add_argument(
        "--progress-seconds",
        type=int,
        default=30,
        metavar="S",
        help="Seconds between progress updates to stderr and the log (default: 30)",
    )
    parser.add_argument(
        "--total-records",
        type=int,
        metavar="N",
        help="Known ASV total for percentage and ETA with --aligned (display only)",
    )


def parse_args(argv):
    prog = "extract-v4" if Path(sys.argv[0]).name == "extract-v4" else "extractv4"
    parser = argparse.ArgumentParser(
        prog=prog,
        description=__doc__,
        formatter_class=RawDescriptionRichHelpFormatter,
        epilog="Example: extractv4 --aligned -i community.aligned.fasta.gz -o community.v4 -t 12",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    if argv and argv[0] in ("raw", "aligned"):
        modes = parser.add_subparsers(dest="mode", required=True)
        raw = modes.add_parser(
            "raw", help="Align ASVs with SINA and extract V4", formatter_class=RawDescriptionRichHelpFormatter
        )
        raw.add_argument("input", type=Path, help="Raw ASV FASTA")
        raw.add_argument("silva_db", type=Path, help="SILVA 138.2 opt ARB file")
        raw.add_argument("output", type=Path, help="New output directory")
        raw.add_argument("threads", nargs="?", default=1, type=int, help="SINA threads (default 1)")
        raw.add_argument("--sina", default="sina", help="SINA executable")
        add_extraction_options(raw)
        raw.set_defaults(aligned=False)
        aligned = modes.add_parser(
            "aligned",
            help="Extract V4 from an existing SILVA alignment",
            formatter_class=RawDescriptionRichHelpFormatter,
        )
        aligned.add_argument("input", type=Path, help="Aligned ASV FASTA")
        aligned.add_argument("output", type=Path, help="New output directory")
        aligned.add_argument(
            "-t", "--threads", type=int, default=1, help="Maximum extraction workers (default 1)"
        )
        add_extraction_options(aligned)
        aligned.set_defaults(aligned=True)
    else:
        add_flags(parser)
        add_extraction_options(parser)
    args = parser.parse_args(argv)
    if args.min_length < 1:
        parser.error("--min-length must be at least 1 bp")
    if args.threads < 1:
        parser.error("Thread count must be positive")
    if args.progress_seconds < 1:
        parser.error("--progress-seconds must be >= 1")
    if args.total_records is not None and (not args.aligned or args.total_records < 1):
        parser.error("--total-records requires --aligned and a positive ASV count")
    if args.output.exists() or args.output.is_symlink():
        parser.error(f"Output path already exists: {args.output}")
    args.log = args.log or args.output.with_name(args.output.name + ".log")
    live_log = args.log.resolve()
    target = args.output.resolve()
    inputs = [args.input] if args.aligned else [args.input, args.silva_db, args.silva_db.with_suffix(".sidx")]
    if live_log.is_relative_to(target) or any(
        live_log == path.resolve() or (live_log.exists() and path.exists() and live_log.samefile(path))
        for path in inputs
    ):
        parser.error("The live log must be separate from the input, database and output directory")
    return args


def add_flags(parser):
    parser.add_argument(
        "-i", "--input", type=Path, required=True, help="ASV FASTA or FASTA.gz, with unique IDs"
    )
    parser.add_argument("-o", "--output", type=Path, required=True, help="New output directory")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "-r", "--silva-db", type=Path, help="Original SILVA 138.2 SSURef NR99 opt ARB reference"
    )
    mode.add_argument(
        "--aligned", action="store_true", help="Input already uses the original 50,000 SILVA columns"
    )
    parser.add_argument(
        "-t",
        "--threads",
        type=int,
        default=1,
        help="Maximum extraction workers with --aligned, or SINA threads in raw mode (default 1)",
    )
    parser.add_argument("--sina", default="sina", help="SINA executable in raw mode")


def extract_to_directory(args, stage: Path, progress: RunProgress, workers: int) -> Counter:
    projector = Projector()
    ref = projector.reference
    region = next(r for r in ref.regions if r.name == "V4")
    log = stage / "run.log"
    log.write_text(
        f"extractv4 {__version__}\nreference={REFERENCE_NAME}\n"
        f"ecoli={region.start}-{region.end}\nmin_length_bp={args.min_length}\n"
        f"silva_columns={ref.columns[region.start - 1]}-{ref.columns[region.end - 1]}\n"
        f"coordinate_map_sha256={ref.map_sha256}\ninput={args.input.resolve()}\n"
        f"extraction_workers={workers}\nprogress_log={args.log.resolve()}\n"
    )
    pending = None
    if args.aligned:
        stream = open_text(args.input)
    else:
        if not args.silva_db.is_file() or not args.silva_db.stat().st_size:
            raise ValueError(f"Missing or empty ARB reference: {args.silva_db}")
        progress.begin("check_sina", "files")
        executable, version = resolve_sina(args.sina)
        pending = input_ids(args.input, progress)
        with log.open("a") as info:
            print(f"sina={version}\nthreads={args.threads}\ndatabase={args.silva_db.resolve()}", file=info)
            print(f"database_sha256={sha256_file(args.silva_db, progress, 'hash_db')}", file=info)
            index = args.silva_db.with_suffix(".sidx")
            if index.is_file():
                print(f"index_sha256={sha256_file(index, progress, 'hash_index')}", file=info)
        stream = aligned_stream(
            str(args.input), str(args.silva_db), executable, args.threads, log, failure_log=args.log
        )
    progress.begin("extract_v4", "records", total=len(pending) if pending is not None else args.total_records)
    with stream as handle:
        counts = extract(
            handle, stage, projector, region, pending, args.min_length, workers=workers, progress=progress
        )
    with log.open("a") as info:
        print(" ".join(f"{key}={value}" for key, value in sorted(counts.items())), file=info)
    return counts


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    console = Console(stderr=True, highlight=False)
    started = time.monotonic()
    workers = args.threads if args.aligned else 1
    progress = RunProgress(args.log, console, args.progress_seconds)
    try:
        args.log.parent.mkdir(parents=True, exist_ok=True)
        progress.event(
            "TASK_START",
            tool="extractv4",
            start=timestamp(),
            version=__version__,
            aligned=args.aligned,
            input=str(args.input),
            output=str(args.output),
            log=str(args.log),
            min_length=args.min_length,
            projection_workers=workers,
            sina_threads=0 if args.aligned else args.threads,
        )
    except OSError as exc:
        console.print(f"extractv4: {exc}", markup=False)
        return 1
    stage = None
    try:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        stage = Path(tempfile.mkdtemp(prefix=f".{args.output.name}.", dir=args.output.parent))
        with progress:
            counts = extract_to_directory(args, stage, progress, workers)
        os.rename(stage, args.output)
        stage = None
        elapsed = time.monotonic() - started
        progress.event(
            "TASK_DONE",
            tool="extractv4",
            end=timestamp(),
            records=counts.total(),
            counts=counts,
            elapsed_s=elapsed,
            records_per_s=counts.total() / elapsed,
        )
    except (OSError, ValueError, subprocess.SubprocessError, RuntimeError, KeyboardInterrupt) as exc:
        error = str(exc) or type(exc).__name__
        if isinstance(exc, RuntimeError) and stage and (stage / "run.log").is_file():
            with (stage / "run.log").open("rb") as diagnostics:
                diagnostics.seek(max(0, diagnostics.seek(0, os.SEEK_END) - 4096))
                error += "\n" + diagnostics.read().decode(errors="replace").rstrip()
        try:
            progress.event("TASK_FAIL", tool="extractv4", end=timestamp(), error=error)
        except OSError:
            console.print(f"extractv4: {error}", markup=False)
        return 130 if isinstance(exc, KeyboardInterrupt) else 1
    finally:
        if stage and stage.exists():
            shutil.rmtree(stage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
