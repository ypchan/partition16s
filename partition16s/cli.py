"""One command for region assignment, coordinate extraction or both."""

import argparse
import json
import math
import os
import subprocess
import sys
from pathlib import Path

from rich.console import Console
from rich_argparse import RawDescriptionRichHelpFormatter

from . import __version__
from .extract_v4 import DEFAULT_MIN_LENGTH
from .pipeline import run
from .primers import primer_target, resolve_target, target_table
from .reference import REFERENCE_NAME, load_reference
from .reporting import format_log_stream

DEFAULT_SINA_THREADS = min(
    16, len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else os.cpu_count() or 1
)

HELP_INPUT = """Input: UTF-8 FASTA or FASTA.GZ. --aligned means exactly 50000 columns
per record in the SILVA 138.2 alignment space. Raw mode requires -r SILVA ARB
and an external SINA executable. Raw stdin is not supported; aligned stdin is
accepted as -i -. FASTQ is not accepted. IDs use the first header token;
TSV-only mode retains duplicate IDs. Targets require unique ASV IDs.
IUPAC DNA/RNA ambiguity symbols are accepted; ambiguity counts as an occupied
reference site. Aligned gaps: -, ., ~. Empty records, empty headers, invalid
symbols, internal whitespace and records over 50000 columns are rejected.
With targets, -o is a new directory containing FASTAs, QC, lengths and
regions.tsv unless --extract-only is used. Without targets, -o is an 11-column TSV (same schema as v0.1.1), .gz selects gzip, -o - selects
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
  target output: new directory, unique IDs, minimum fragment 50 bp.
    --target v4 selects the 515F/806R insert, --target core selects 107 bp.
    --resume and --force apply only to a single TSV output.
  raw mode: validates input once before SINA; hashes files for reproducibility.
    These sequential I/O passes and database hashing add startup cost.
  --aligned: bypasses SINA. This validates projection, not alignment accuracy.
  stdout may be partial on failure; it cannot be atomically published/resumed.
  fixed reference: SILVA 138.2/J01859.1; other releases are not interchangeable.
"""


def build_parser(prog: str = "partition16s") -> argparse.ArgumentParser:
    legacy = prog != "partition16s"
    examples = [
        f"{prog} --aligned -i aligned.fa.gz -o inserts --target v4 --target v6",
        f"{prog} -i reads.fa.gz -r SILVA.arb -o inserts --target v34",
    ]
    if not legacy:
        examples.insert(0, "partition16s --aligned -i aligned.fa.gz -o regions.tsv")
        examples.append("partition16s --aligned -i aligned.fa.gz -o inserts --target v4 --extract-only")
    parser = argparse.ArgumentParser(
        prog=prog,
        allow_abbrev=False,
        formatter_class=RawDescriptionRichHelpFormatter,
        description=(
            "Extract 16S inserts (compatibility alias for partition16s --extract-only)."
            if legacy
            else "Assign V1–V9 regions and extract primer-defined inserts in one pass."
        ),
        epilog="Examples\n  " + "\n  ".join(examples),
    )
    parser.set_defaults(prog=prog)
    raw_threads = 1 if legacy else DEFAULT_SINA_THREADS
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
    required = parser.add_argument_group("Input and output")
    required.add_argument("-i", "--input", help="FASTA or FASTA.gz. Use - for aligned stdin.")
    required.add_argument(
        "-o", "--output", help="New directory with targets. Otherwise TSV, TSV.gz or - for stdout."
    )
    required.add_argument("-r", "--silva-db", help="SILVA 138.2 opt ARB for raw FASTA.")
    required.add_argument(
        "--aligned", action="store_true", help="Use an existing 50,000-column SILVA alignment."
    )
    targets = parser.add_argument_group("Primer and core extraction")
    targets.add_argument(
        "--list-targets", action="store_true", help="Print primer sequences, lengths and coordinates as TSV."
    )
    targets.add_argument(
        "--target",
        action="extend",
        nargs="+",
        metavar="PAIR",
        help="One or more targets. v4 = 515F/806R (253 bp), core = 107 bp.",
    )
    targets.add_argument(
        "--primers",
        nargs=2,
        action="append",
        metavar=("FWD", "REV"),
        help="Custom gene-specific IUPAC primers, both 5' to 3'. Repeat for additional pairs.",
    )
    targets.add_argument(
        "--min-length",
        type=int,
        metavar="BP",
        help=f"Minimum ungapped fragment length for FASTA output (default {DEFAULT_MIN_LENGTH} bp).",
    )
    targets.add_argument(
        "--extract-only",
        action="store_true",
        default=legacy,
        help=argparse.SUPPRESS if legacy else "Omit regions.tsv from a target directory.",
    )
    optional = parser.add_argument_group("Region assignment")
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
    optional = parser.add_argument_group("Execution and logging")
    optional.add_argument(
        "-t",
        "--threads",
        type=int,
        help=f"Maximum projection workers with --aligned (default 1), SINA threads for raw input "
        f"(default {raw_threads} here).",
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
        "--expect-records",
        type=int,
        metavar="N",
        help="Require exactly N aligned ASVs before publishing. Also supplies the progress total.",
    )
    optional.add_argument(
        "--resume", action="store_true", help="Skip only a fully verified matching TSV (default: false)."
    )
    optional.add_argument(
        "--force", action="store_true", help="Atomically replace an existing TSV on success (default: false)."
    )
    return parser


def legacy_args(argv: list[str], parser: argparse.ArgumentParser) -> list[str]:
    """Translate the original aligned/raw positional syntax to shared options."""
    if not argv or argv[0] not in ("raw", "aligned"):
        return argv
    if len(argv) > 1 and argv[1] in ("--help", "-h"):
        return ["--help"]
    if argv[0] == "aligned" and len(argv) >= 3:
        return ["--aligned", "-i", argv[1], "-o", argv[2], *argv[3:]]
    if argv[0] == "raw" and len(argv) >= 4:
        extra = argv[4:]
        if extra and not extra[0].startswith("-"):
            extra = ["-t", *extra]
        return ["-i", argv[1], "-r", argv[2], "-o", argv[3], *extra]
    parser.error("Expected aligned INPUT OUTDIR or raw INPUT ARB OUTDIR [THREADS]")


def configure_targets(args, parser: argparse.ArgumentParser) -> None:
    ref = load_reference()
    try:
        selected = [resolve_target(ref, name) for name in args.target or []]
        pairs = args.primers or []
        for i, pair in enumerate(pairs, 1):
            name = "custom" if len(pairs) == 1 else f"custom{i}"
            selected.append(primer_target(ref, name, *pair))
        if not selected and args.prog in ("extractv4", "extract-v4"):
            selected.append(resolve_target(ref, "core"))
    except ValueError as exc:
        parser.error(str(exc))
    if len({t.name for t in selected}) != len(selected):
        parser.error("Duplicate target (possibly via an alias)")
    if not selected and (args.extract_only or args.min_length is not None):
        parser.error("Specify --target or --primers. Use --list-targets for presets")
    if args.min_length is None:
        args.min_length = DEFAULT_MIN_LENGTH
    if args.min_length < 1:
        parser.error("--min-length must be at least 1 bp")
    if selected:
        if args.output == "-" or args.resume or args.force:
            parser.error(
                "Target extraction requires a new directory. stdout, --resume and --force are TSV-only"
            )
        if args.output and (Path(args.output).exists() or Path(args.output).is_symlink()):
            parser.error(f"Output path already exists: {args.output}")
    args.targets = selected


def validate_paths(args, parser):
    if not args.input or not args.output:
        parser.error("-i/--input and -o/--output are required")
    if args.threads is None:
        args.threads = 1 if args.aligned or args.prog != "partition16s" else DEFAULT_SINA_THREADS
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
    for path in inputs:
        if not path.is_file() or path.stat().st_size == 0:
            parser.error(f"Missing or empty input/database file: {path}")
    default_log = str(Path(args.output)) + ".log" if args.output != "-" else "partition16s.log"
    log = Path(args.log or default_log).resolve()
    output = Path(args.output).resolve() if args.output != "-" else None
    if args.targets and output and log.is_relative_to(output):
        parser.error("The live log must be outside the target directory")
    protected = inputs + [log]
    output_alias = (
        output is not None and output.exists() and any(p.exists() and output.samefile(p) for p in protected)
    )
    log_alias = log.exists() and any(log.samefile(p) for p in inputs)
    if log in inputs or output in inputs or output == log or output_alias or log_alias:
        parser.error("Input, database, output and log paths must be distinct")
    log.parent.mkdir(parents=True, exist_ok=True)
    return inputs, log, output


def main(argv: list[str] | None = None, *, prog: str = "partition16s") -> int:
    parser = build_parser(prog)
    values = list(sys.argv[1:] if argv is None else argv)
    if prog != "partition16s":
        values = legacy_args(values, parser)
    args = parser.parse_args(values)
    console = Console(stderr=True, highlight=False)
    try:
        if args.list_targets:
            if values != ["--list-targets"]:
                parser.error("Use --list-targets on its own")
            print(target_table(load_reference()))
            parser.exit()
        if args.expect_records is not None:
            if not args.aligned or args.expect_records < 1 or args.total_records is not None:
                parser.error("--expect-records requires --aligned, a positive N and no --total-records")
            if args.output == "-":
                parser.error("--expect-records requires a file or directory output")
            args.total_records = args.expect_records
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
        configure_targets(args, parser)
        inputs, log, output = validate_paths(args, parser)
        return run(args, inputs, log, output, console)
    except KeyboardInterrupt:
        console.print("[red]Interrupted[/red]")
        return 130
    except BrokenPipeError:
        return 1
    except (ValueError, OSError, EOFError, RuntimeError, subprocess.SubprocessError) as exc:
        console.print("ERROR", str(exc), style="red", markup=False)
        return 1
