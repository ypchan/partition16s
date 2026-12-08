"""CLI orchestration with strict input checks and log-based whole-file resume."""

import argparse
import json
import math
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

from rich.console import Console
from rich_argparse import RawDescriptionRichHelpFormatter

from . import __version__
from .fasta import iter_fasta, open_text
from .output import RunProgress, atomic_output, sha256_file, validated_resume
from .projection import FIELDS, Projector
from .reference import REFERENCE_NAME, load_reference
from .reporting import format_log_stream
from .sina import aligned_stream, resolve_sina
from .workers import projected_batches

DEFAULT_SINA_THREADS = min(
    16, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
)

HELP_INPUT = """Input: UTF-8 FASTA or FASTA.GZ. --aligned means exactly 50000 columns
per record in the SILVA 138.2 alignment space. Raw mode requires -r SILVA ARB
and an external SINA executable. Raw stdin is not supported; aligned stdin is
accepted as -i -. FASTQ is not accepted. IDs use the first header token;
duplicate IDs are retained in record order, without a global in-memory set.
IUPAC DNA/RNA ambiguity symbols are accepted; ambiguity counts as an occupied
reference site. Aligned gaps: -, ., ~. Empty records, empty headers, invalid
symbols, internal whitespace and records over 50000 columns are rejected.
Output: 11-column TSV (same schema as v0.1.1), .gz selects gzip, -o - selects
stdout. Coordinates are 1-based inclusive J01859.1 reference coordinates,
not query boundaries. NA means no mapped coordinate or no passing region.
Example aligned record: >example followed by a 50000-column sequence.
"""
HELP_DEFAULT = """Defaults and consequences:
  coverage-mode=envelope: legacy span/core intersection; internal deletions
    do not reduce coverage. observed counts occupied reference columns/core.
    Changing modes may change labels; the mode is recorded in the log.
  min-region-coverage=0.50: design threshold, not calibrated confidence.
    Valid range is (0,1]; zero is rejected to avoid calling absent regions.
  threads: with --aligned, number of NumPy projection workers (default 1).
    For raw input, min(16,available CPUs) SINA threads and one projection worker.
    A single reader streams FASTA and decompresses gzip in input order.
  log=<output>.log; stdout output defaults to partition16s.log. Default text
    uses local time and readable units. --log-format json keeps structured events.
  progress-seconds=30: stage changes and timed updates go to stderr and the log.
    Hashing reports bytes. Projection reports completed records and records/s.
    For prealigned data, --total-records N supplies a known total for display.
  no overwrite: --force explicitly replaces only a successfully completed
    output. Failure retains existing output. --resume skips only when input,
    database/index, reference, tool, parameters and output hash/schema match.
    Invalid existing output requires --force to restart; no partial restart.
  strict FASTA: duplicate IDs retained, ambiguity bases counted as occupied.
  raw mode: validates input once before SINA; hashes files for reproducibility.
    These sequential I/O passes and database hashing add startup cost.
  --aligned: bypasses SINA. This validates projection, not alignment accuracy.
  stdout may be partial on failure; it cannot be atomically published/resumed.
  fixed reference: SILVA 138.2/J01859.1; other releases are not interchangeable.
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="partition16s",
        formatter_class=RawDescriptionRichHelpFormatter,
        description="Assign 16S V-regions with explicit reference-coordinate coverage.",
        epilog="Examples:\n  partition16s -i reads.fasta.gz -r SILVA.arb -o regions.tsv.gz\n"
        "  partition16s --aligned -i aligned.fasta -o regions.tsv\n"
        "  partition16s --aligned -i aligned.fasta -o observed.tsv --coverage-mode observed",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    for flag, text in [("--help_input", HELP_INPUT), ("--help_default", HELP_DEFAULT)]:
        parser.add_argument(
            flag, action="version", version=text, help="Show detailed documentation and exit."
        )
    parser.add_argument(
        "--reference-info", action="store_true", help="Print reference metadata as JSON and exit."
    )
    parser.add_argument(
        "--format-log",
        action="store_true",
        help="Read an existing or live partition16s log from stdin and print readable progress.",
    )
    required = parser.add_argument_group("Required arguments")
    required.add_argument("-i", "--input", help="FASTA/FASTA.GZ; aligned stdin: -")
    required.add_argument("-o", "--output", help="TSV/TSV.GZ; stdout: -")
    optional = parser.add_argument_group("Optional arguments")
    optional.add_argument("-r", "--silva-db", help="SILVA 138.2 ARB database; required unless --aligned.")
    optional.add_argument(
        "--aligned", action="store_true", help="Read existing SILVA alignment (default: false)."
    )
    optional.add_argument(
        "--coverage-mode",
        choices=["envelope", "observed"],
        default="envelope",
        help="Coverage definition (default: %(default)s).",
    )
    optional.add_argument(
        "--min-region-coverage",
        type=float,
        default=0.5,
        help="Core fraction in (0,1] (default: %(default)s).",
    )
    optional.add_argument(
        "-t",
        "--threads",
        type=int,
        help=f"Maximum projection workers with --aligned (default 1), SINA threads for raw input "
        f"(default {DEFAULT_SINA_THREADS} here).",
    )
    optional.add_argument("--sina", default="sina", help="SINA executable (default: %(default)s).")
    optional.add_argument("--log", help="Append log (default: <output>.log or partition16s.log).")
    optional.add_argument(
        "--log-format",
        choices=["text", "json"],
        default="text",
        help="File log format (default: %(default)s). Both formats support --resume.",
    )
    optional.add_argument(
        "--progress-seconds",
        type=int,
        default=30,
        metavar="N",
        help="Seconds between progress updates to stderr and the log (default: %(default)s).",
    )
    optional.add_argument(
        "--total-records",
        type=int,
        metavar="N",
        help="Known ASV total for percent and ETA with --aligned or --format-log (default: unknown). Display only.",
    )
    optional.add_argument(
        "--resume", action="store_true", help="Skip only a fully verified matching output (default: false)."
    )
    optional.add_argument(
        "--force", action="store_true", help="Atomically replace existing output on success (default: false)."
    )
    return parser


def timestamp() -> str:
    return datetime.now(timezone.utc).isoformat()


def validate_paths(args, parser):
    if not args.input or not args.output:
        parser.error("-i/--input and -o/--output are required")
    if args.threads is None:
        args.threads = 1 if args.aligned else DEFAULT_SINA_THREADS
    if args.threads < 1:
        parser.error("--threads must be >= 1")
    if args.progress_seconds < 1:
        parser.error("--progress-seconds must be >= 1")
    if not math.isfinite(args.min_region_coverage) or not 0 < args.min_region_coverage <= 1:
        parser.error("--min-region-coverage must be > 0 and <= 1")
    if args.input == "-" and not args.aligned:
        parser.error("Raw stdin is unsupported; use a file or --aligned")
    if args.resume and (args.input == "-" or args.output == "-"):
        parser.error("--resume requires file input and output")
    if args.aligned and args.silva_db:
        parser.error("--silva-db is unused with --aligned; omit it")
    inputs = []
    if args.input != "-":
        inputs.append(Path(args.input).resolve())
    if not args.aligned:
        if not args.silva_db:
            parser.error("--silva-db is required in raw mode")
        inputs.append(Path(args.silva_db).resolve())
        index = Path(args.silva_db).with_suffix(".sidx")
        if index.is_file():
            inputs.append(index.resolve())
    if any(not p.is_file() or p.stat().st_size == 0 for p in inputs):
        parser.error("Input/database files must exist and be nonempty")
    log = Path(args.log or (args.output + ".log" if args.output != "-" else "partition16s.log")).resolve()
    output = Path(args.output).resolve() if args.output != "-" else None
    protected = inputs + [log]
    output_alias = (
        output is not None and output.exists() and any(p.exists() and output.samefile(p) for p in protected)
    )
    log_alias = log.exists() and any(log.samefile(p) for p in inputs)
    if log in inputs or output in inputs or output == log or output_alias or log_alias:
        parser.error("Input, database, output and log paths must be distinct")
    log.parent.mkdir(parents=True, exist_ok=True)
    return inputs, log, output


def run_identity(args, reference, inputs: list[Path], progress: RunProgress) -> dict:
    identity = {
        "version": __version__,
        "map": reference.map_sha256,
        "regions": reference.regions_sha256,
        "aligned": args.aligned,
        "coverage_mode": args.coverage_mode,
        "threshold": args.min_region_coverage,
        "inputs": {str(p): sha256_file(p, progress) for p in inputs},
    }
    if not args.aligned:
        progress.begin("check_sina", "files")
        executable, sina_version = resolve_sina(args.sina)
        identity["threads"] = args.threads
        identity["sina"] = {
            "executable": executable,
            "version": sina_version,
            "sha256": sha256_file(Path(executable), progress, "hash_sina"),
        }
    return identity


def validate_raw_input(path: str, progress: RunProgress) -> int:
    progress.begin("validate_raw", "records", path=Path(path))
    count = 0
    with open_text(path) as handle:
        for seq_id, sequence in iter_fasta(handle):
            if any(g in sequence for g in "-.~"):
                raise ValueError(f"Raw input contains alignment gaps: {seq_id}")
            count += 1
            if count % 1024 == 0:
                progress.update(count)
    if not count:
        raise ValueError("Input FASTA contains no records")
    progress.update(count)
    return count


def run(args, parser, console: Console) -> int:
    started = time.perf_counter()
    started_at = timestamp()
    inputs, log, output = validate_paths(args, parser)
    workers = args.threads if args.aligned else 1
    sina_threads = 0 if args.aligned else args.threads
    progress = RunProgress(log, console, args.progress_seconds, args.log_format)
    progress.event(
        "TASK_START",
        start=started_at,
        version=__version__,
        input=args.input,
        output=args.output,
        log=str(log.relative_to(Path.cwd()) if log.is_relative_to(Path.cwd()) else log),
        aligned=args.aligned,
        coverage_mode=args.coverage_mode,
        threshold=args.min_region_coverage,
        projection_workers=workers,
        sina_threads=sina_threads,
        progress_seconds=args.progress_seconds,
    )
    records = unmapped = 0
    try:
        with progress:
            reference = load_reference()
            if output and output.exists() and not (args.resume or args.force):
                raise FileExistsError(f"Output exists: {output}; use --resume or --force")
            identity = run_identity(args, reference, inputs, progress)
            if args.resume and output and validated_resume(output, log, identity, progress):
                progress.finish_stage()
                progress.event("TASK_SKIP", end=timestamp(), output=str(output))
                return 0
            if output and output.exists() and not args.force:
                raise FileExistsError(f"Output failed resume verification: {output}; use --force to restart")

            expected = None if args.aligned else validate_raw_input(args.input, progress)
            stream = (
                open_text(args.input)
                if args.aligned
                else aligned_stream(
                    args.input, args.silva_db, identity["sina"]["executable"], sina_threads, log
                )
            )
            projector = Projector(reference)
            with atomic_output(args.output, args.force) as writer:
                writer.write("\t".join(FIELDS) + "\n")
                progress.begin("project", "records", total=args.total_records if args.aligned else expected)
                with stream as handle:
                    for text, count, missing in projected_batches(
                        iter_fasta(handle, defer_alphabet_check=True),
                        projector,
                        args.min_region_coverage,
                        args.coverage_mode,
                        workers,
                    ):
                        writer.write(text)
                        records += count
                        unmapped += missing
                        progress.update(records)
                if not records:
                    raise ValueError("Aligned FASTA contains no records")
                if expected is not None and records != expected:
                    raise ValueError(f"SINA emitted {records} records for {expected} input records")
                # Detect modified inputs/reference during processing before promotion.
                if identity["inputs"] != {str(p): sha256_file(p, progress, "recheck_input") for p in inputs}:
                    raise ValueError("An input/database changed during processing; result not published")
            output_hash = sha256_file(output, progress, "hash_output") if output else None
        elapsed = time.perf_counter() - started
        progress.event(
            "TASK_DONE",
            identity=identity,
            records=records,
            unmapped=unmapped,
            start=started_at,
            end=timestamp(),
            elapsed_s=elapsed,
            records_per_s=records / elapsed,
            output_sha256=output_hash,
            projection_workers=workers,
            sina_threads=sina_threads,
        )
        return 0
    except BaseException as exc:
        progress.event(
            "TASK_FAIL",
            display=False,
            error=str(exc),
            error_type=type(exc).__name__,
            records=records,
            end=timestamp(),
        )
        raise


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    console = Console(stderr=True, highlight=False)
    try:
        if args.total_records is not None:
            if args.total_records < 1:
                parser.error("--total-records must be >= 1")
            if not (args.aligned or args.format_log):
                parser.error("--total-records applies to --aligned or --format-log")
        if args.format_log:
            if args.input or args.output:
                parser.error("--format-log reads a log from stdin and writes to stdout")
            format_log_stream(sys.stdin, Console(highlight=False), args.total_records)
            return 0
        if args.reference_info:
            r = load_reference()
            print(
                json.dumps(
                    {
                        "reference": REFERENCE_NAME,
                        "alignment_length": r.alignment_length,
                        "positions": len(r.columns),
                        "map_sha256": r.map_sha256,
                        "regions_sha256": r.regions_sha256,
                    },
                    indent=2,
                )
            )
            return 0
        return run(args, parser, console)
    except KeyboardInterrupt:
        console.print("[red]Interrupted[/red]")
        return 130
    except BrokenPipeError:
        return 1
    except (ValueError, OSError, EOFError, RuntimeError, subprocess.SubprocessError) as exc:
        console.print("ERROR", str(exc), style="red", markup=False)
        return 1
