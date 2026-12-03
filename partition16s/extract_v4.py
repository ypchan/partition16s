"""Extract query bases from the V4 core in the original SILVA opt alignment."""

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from rich_argparse import RawDescriptionRichHelpFormatter

from . import __version__
from .fasta import iter_fasta, open_text
from .output import sha256_file
from .projection import GAPS, Projector
from .reference import REFERENCE_NAME
from .sina import aligned_stream, resolve_sina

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


def input_ids(path):
    ids = set()
    with open_text(path) as handle:
        for name, sequence in iter_fasta(handle):
            if name in ids:
                raise ValueError(f"Duplicate ASV ID: {name}")
            if any(gap in sequence for gap in GAPS):
                raise ValueError(f"Gaps in raw ASV: {name}")
            ids.add(name)
    if not ids:
        raise ValueError("Empty input FASTA")
    return ids


def extract(handle, directory, projector, region, pending, min_length):
    columns = projector.reference.columns[region.start - 1 : region.end]
    start, stop = columns[0] - 1, columns[-1]
    seen = set()
    counts = Counter()
    with (
        (directory / "v4.fasta").open("w") as spanning,
        (directory / "v4.partial.fasta").open("w") as partial,
        (directory / "v4.qc.tsv").open("w", newline="") as qc,
    ):
        table = csv.writer(qc, delimiter="\t", lineterminator="\n")
        table.writerow(FIELDS)
        for name, sequence in iter_fasta(handle):
            if name in seen:
                raise ValueError(f"Duplicate aligned ASV ID: {name}")
            seen.add(name)
            if pending is not None:
                if name not in pending:
                    raise ValueError(f"Unexpected SINA output ID: {name}")
                pending.remove(name)
            mapping = projector.project(sequence, validated=True)
            fragment = sequence[start:stop].translate(DNA)
            occupied = sum(sequence[col - 1] not in GAPS for col in columns)
            if not mapping.positions:
                status = "unmapped"
            elif not occupied:
                status = "no_v4_anchor" if fragment else "no_v4"
            elif mapping.start <= region.start and mapping.end >= region.end:
                status = "spanning"
            else:
                status = "partial"
            fasta_action = "not_written"
            if status in ("spanning", "partial"):
                if len(fragment) < min_length:
                    fasta_action = "too_short"
                else:
                    output = spanning if status == "spanning" else partial
                    output.write(f">{name}\n{fragment}\n")
                    fasta_action = "written"
            counts["too_short" if fasta_action == "too_short" else status] += 1
            ambiguous = sum(base not in "ACGT" for base in fragment)
            table.writerow(
                (
                    name,
                    status,
                    mapping.start or "NA",
                    mapping.end or "NA",
                    occupied,
                    f"{occupied / len(columns):.6f}",
                    len(fragment),
                    len(fragment) - occupied,
                    ambiguous,
                    fasta_action,
                )
            )
        if pending:
            for name in sorted(pending):
                table.writerow((name, "not_returned", *("NA",) * (len(FIELDS) - 3), "not_written"))
            counts["not_returned"] = len(pending)
        if not counts:
            raise ValueError("Empty alignment FASTA")
    return counts


def add_length_option(parser):
    parser.add_argument(
        "--min-length",
        type=int,
        default=DEFAULT_MIN_LENGTH,
        metavar="BP",
        help=f"Minimum ungapped V4 fragment length for FASTA output (default {DEFAULT_MIN_LENGTH} bp)",
    )


def parse_args(argv):
    prog = "extract-v4" if Path(sys.argv[0]).name == "extract-v4" else "extractv4"
    parser = argparse.ArgumentParser(
        prog=prog, description=__doc__, formatter_class=RawDescriptionRichHelpFormatter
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
        add_length_option(raw)
        raw.set_defaults(aligned=False)
        aligned = modes.add_parser(
            "aligned",
            help="Extract V4 from an existing SILVA alignment",
            formatter_class=RawDescriptionRichHelpFormatter,
        )
        aligned.add_argument("input", type=Path, help="Aligned ASV FASTA")
        aligned.add_argument("output", type=Path, help="New output directory")
        add_length_option(aligned)
        aligned.set_defaults(aligned=True, threads=1)
    else:
        add_flags(parser)
        add_length_option(parser)
    args = parser.parse_args(argv)
    if args.min_length < 1:
        parser.error("--min-length must be at least 1 bp")
    if args.threads < 1:
        parser.error("Thread count must be positive")
    if args.output.exists() or args.output.is_symlink():
        parser.error(f"Output path already exists: {args.output}")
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
    parser.add_argument("-t", "--threads", type=int, default=1, help="SINA threads (default 1)")
    parser.add_argument("--sina", default="sina", help="SINA executable in raw mode")


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    target = args.output
    stage = None
    try:
        projector = Projector()
        ref = projector.reference
        region = next(r for r in ref.regions if r.name == "V4")
        target.parent.mkdir(parents=True, exist_ok=True)
        stage = Path(tempfile.mkdtemp(prefix=f".{target.name}.", dir=target.parent))
        log = stage / "run.log"
        log.write_text(
            f"extractv4 {__version__}\nreference={REFERENCE_NAME}\n"
            f"ecoli={region.start}-{region.end}\nmin_length_bp={args.min_length}\n"
            f"silva_columns={ref.columns[region.start - 1]}-{ref.columns[region.end - 1]}\n"
            f"coordinate_map_sha256={ref.map_sha256}\ninput={args.input.resolve()}\n"
        )
        pending = None
        if args.aligned:
            stream = open_text(args.input)
        else:
            if not args.silva_db.is_file() or not args.silva_db.stat().st_size:
                raise ValueError(f"Missing or empty ARB reference: {args.silva_db}")
            executable, version = resolve_sina(args.sina)
            pending = input_ids(args.input)
            with log.open("a") as info:
                print(
                    f"sina={version}\nthreads={args.threads}\ndatabase={args.silva_db.resolve()}\n"
                    f"database_sha256={sha256_file(args.silva_db)}",
                    file=info,
                )
                index = args.silva_db.with_suffix(".sidx")
                if index.is_file():
                    print(f"index_sha256={sha256_file(index)}", file=info)
            stream = aligned_stream(str(args.input), str(args.silva_db), executable, args.threads, log)
        with stream as handle:
            counts = extract(handle, stage, projector, region, pending, args.min_length)
        summary = " ".join(f"{key}={value}" for key, value in sorted(counts.items()))
        with log.open("a") as info:
            print(summary, file=info)
        os.rename(stage, target)
        print(summary, file=sys.stderr)
    except (OSError, ValueError, subprocess.SubprocessError, RuntimeError) as exc:
        print(f"extractv4: {exc}", file=sys.stderr)
        if stage and (stage / "run.log").exists() and isinstance(exc, RuntimeError):
            with (stage / "run.log").open("rb") as diagnostics:
                diagnostics.seek(max(0, diagnostics.seek(0, os.SEEK_END) - 4096))
                print(diagnostics.read().decode(errors="replace"), file=sys.stderr)
        return 1
    finally:
        if stage and stage.exists():
            shutil.rmtree(stage)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
