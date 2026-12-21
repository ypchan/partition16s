"""Extract primer-free 16S inserts or the V4 core from SILVA opt alignments."""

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
from contextlib import ExitStack
from functools import partial
from io import StringIO
from pathlib import Path
from typing import TextIO

from rich.console import Console
from rich_argparse import RawDescriptionRichHelpFormatter

from . import __version__
from .fasta import iter_fasta, open_text
from .output import RunProgress, sha256_file, timestamp
from .primers import Target, primer_target, resolve_target, target_table
from .projection import GAPS, Projector
from .reference import REFERENCE_NAME, load_reference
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
    records: list[tuple[str, str]], *, projector: Projector, targets: list[Target], min_length: int
) -> list[tuple[str, str, str, Counter[str]]]:
    mappings = projector.batch_region_mappings(records, [t.region for t in targets])
    return [
        format_target(records, target, sites, min_length)
        for target, sites in zip(targets, mappings, strict=True)
    ]


def format_target(
    records: list[tuple[str, str]],
    target: Target,
    mappings: list[tuple[int | None, int | None, int]],
    min_length: int,
) -> tuple[str, str, str, Counter[str]]:
    region = target.region
    interval = target.interval
    reference_bp = target.length
    missing = "no_target" if target.forward else "no_v4"
    spanning, partial_fasta = [], []
    qc = StringIO(newline="")
    table = csv.writer(qc, delimiter="\t", lineterminator="\n")
    counts = Counter()
    for (name, sequence), (asv_start, asv_end, occupied) in zip(records, mappings):
        fragment = sequence[interval].upper().translate(DNA)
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
    return "".join(spanning), "".join(partial_fasta), qc.getvalue(), counts


def extract(
    handle: TextIO,
    directory: Path,
    projector: Projector,
    targets: list[Target],
    pending: set[str] | None,
    min_length: int,
    *,
    workers: int = 1,
    progress: RunProgress | None = None,
) -> tuple[int, Counter[str]]:
    counts = Counter()
    processed = 0
    process = partial(extract_batch, projector=projector, targets=targets, min_length=min_length)
    with ExitStack() as stack:
        outputs = []
        for target in targets:
            stem = target.stem
            full = stack.enter_context((directory / f"{stem}.fasta").open("w"))
            partial_out = stack.enter_context((directory / f"{stem}.partial.fasta").open("w"))
            qc = stack.enter_context((directory / f"{stem}.qc.tsv").open("w", newline=""))
            table = csv.writer(qc, delimiter="\t", lineterminator="\n")
            table.writerow(
                [
                    f.replace("occupied_v4_sites", "occupied_target_sites") if target.forward else f
                    for f in FIELDS
                ]
            )
            prefix = stem + "." if len(targets) > 1 else ""
            outputs.append((full, partial_out, qc, table, prefix))
        for batch in ordered_batches(unique_alignments(handle, pending), process, workers):
            for (full, partial_out, qc, _, prefix), (spanning, fragments, rows, outcomes) in zip(
                outputs, batch, strict=True
            ):
                full.write(spanning)
                partial_out.write(fragments)
                qc.write(rows)
                counts.update({prefix + key: count for key, count in outcomes.items()})
            processed += batch[0][3].total()
            if progress is not None:
                progress.update(processed)
        if pending:
            for name in sorted(pending):
                for _, _, _, table, prefix in outputs:
                    table.writerow((name, "not_returned", *("NA",) * (len(FIELDS) - 3), "not_written"))
                    counts[prefix + "not_returned"] += 1
                processed += 1
                if progress is not None and processed % 1024 == 0:
                    progress.update(processed)
            if progress is not None:
                progress.update(processed)
        if not processed:
            raise ValueError("Empty alignment FASTA")
    return processed, counts


def add_extraction_options(parser):
    parser.add_argument(
        "--target",
        action="append",
        metavar="PAIR",
        help="Repeat to extract multiple targets in one pass (e.g. v34, v4, v6). extractv4 defaults to core (107 bp)",
    )
    parser.add_argument(
        "--primers",
        nargs=2,
        action="append",
        metavar=("FWD", "REV"),
        help="Custom IUPAC primer pair, both 5' to 3', without adapters",
    )
    parser.add_argument(
        "--min-length",
        type=int,
        default=DEFAULT_MIN_LENGTH,
        metavar="BP",
        help=f"Minimum ungapped fragment length for FASTA output (default {DEFAULT_MIN_LENGTH} bp)",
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
    prog = Path(sys.argv[0]).name
    if prog not in ("extract-v4", "extract16s"):
        prog = "extractv4"
    parser = argparse.ArgumentParser(
        prog=prog,
        description=__doc__,
        formatter_class=RawDescriptionRichHelpFormatter,
        epilog=f"Example: {prog} --aligned -i community.aligned.fasta.gz -o inserts --target v34 --target v6",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument(
        "--list-targets", action="store_true", help="Print preset coordinates and primers as TSV and exit"
    )
    if list(argv) == ["--list-targets"]:
        print(target_table(load_reference()))
        parser.exit()
    if argv and argv[0] in ("raw", "aligned"):
        modes = parser.add_subparsers(dest="mode", required=True)
        raw = modes.add_parser(
            "raw",
            help="Align ASVs with SINA and extract inserts",
            formatter_class=RawDescriptionRichHelpFormatter,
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
            help="Extract inserts from an existing SILVA alignment",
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
    args.prog = prog
    if args.list_targets:
        parser.error("Use --list-targets on its own")
    if prog == "extract16s" and not args.target and not args.primers:
        parser.error("Specify --target or --primers. Use --list-targets for presets")
    ref = load_reference()
    try:
        args.targets = [resolve_target(ref, name) for name in (args.target or [])]
        for i, pair in enumerate(args.primers or [], 1):
            name = "custom" if len(args.primers) == 1 else f"custom{i}"
            args.targets.append(primer_target(ref, name, *pair))
        if not args.targets:
            args.targets = [resolve_target(ref, "core")]
    except ValueError as exc:
        parser.error(str(exc))
    if len({t.name for t in args.targets}) != len(args.targets):
        parser.error("Duplicate target (possibly via an alias)")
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


def extract_to_directory(args, stage: Path, progress: RunProgress, workers: int) -> tuple[int, Counter[str]]:
    projector = Projector()
    ref = projector.reference
    log = stage / "run.log"
    descriptions = "".join(t.describe() for t in args.targets)
    log.write_text(
        f"{args.prog} {__version__}\nreference={REFERENCE_NAME}\n"
        f"min_length_bp={args.min_length}\n{descriptions}"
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
    progress.begin(
        "extract_targets" if any(t.forward for t in args.targets) else "extract_v4",
        "records",
        total=len(pending) if pending is not None else args.total_records,
    )
    with stream as handle:
        processed, counts = extract(
            handle,
            stage,
            projector,
            args.targets,
            pending,
            args.min_length,
            workers=workers,
            progress=progress,
        )
    with log.open("a") as info:
        print(" ".join(f"{key}={value}" for key, value in sorted(counts.items())), file=info)
    return processed, counts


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
            tool=args.prog,
            target=",".join(t.name for t in args.targets),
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
        console.print(f"{args.prog}: {exc}", markup=False)
        return 1
    stage = None
    try:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        stage = Path(tempfile.mkdtemp(prefix=f".{args.output.name}.", dir=args.output.parent))
        with progress:
            processed, counts = extract_to_directory(args, stage, progress, workers)
        os.rename(stage, args.output)
        stage = None
        elapsed = time.monotonic() - started
        progress.event(
            "TASK_DONE",
            tool=args.prog,
            end=timestamp(),
            records=processed,
            counts=counts,
            elapsed_s=elapsed,
            records_per_s=processed / elapsed,
        )
    except (OSError, ValueError, subprocess.SubprocessError, RuntimeError, KeyboardInterrupt) as exc:
        error = str(exc) or type(exc).__name__
        if isinstance(exc, RuntimeError) and stage and (stage / "run.log").is_file():
            with (stage / "run.log").open("rb") as diagnostics:
                diagnostics.seek(max(0, diagnostics.seek(0, os.SEEK_END) - 4096))
                error += "\n" + diagnostics.read().decode(errors="replace").rstrip()
        try:
            progress.event("TASK_FAIL", tool=args.prog, end=timestamp(), error=error)
        except OSError:
            console.print(f"{args.prog}: {error}", markup=False)
        return 130 if isinstance(exc, KeyboardInterrupt) else 1
    finally:
        if stage and stage.exists():
            shutil.rmtree(stage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
