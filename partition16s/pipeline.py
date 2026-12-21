"""Run a single input stream with transactional file or directory output."""

import time
from argparse import Namespace
from pathlib import Path
from typing import TextIO

from rich.console import Console

from . import __version__
from .extract_v4 import ExtractionPlan, RunStats, extract
from .fasta import iter_fasta, open_text
from .output import RunProgress, atomic_directory, atomic_output, sha256_file, timestamp, validated_resume
from .projection import FIELDS, Projector
from .reference import REFERENCE_NAME, Reference, load_reference
from .sina import aligned_stream, resolve_sina
from .workers import projected_batches


def run_identity(args: Namespace, reference: Reference, inputs: list[Path], progress: RunProgress) -> dict:
    identity = {
        "version": __version__,
        "map": reference.map_sha256,
        "regions": reference.regions_sha256,
        "aligned": args.aligned,
        "coverage_mode": args.coverage_mode,
        "threshold": args.min_region_coverage,
        "inputs": {str(p): sha256_file(p, progress) for p in inputs},
    }
    if args.expect_records is not None:
        identity["expected_records"] = args.expect_records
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


def validate_raw_input(path: str, progress: RunProgress, unique: bool) -> tuple[int, set[str] | None]:
    """Count the raw stream and keep IDs only when FASTA extraction requires them."""
    progress.begin("validate_raw", "records", path=Path(path))
    pending = set() if unique else None
    count = 0
    with open_text(path) as handle:
        for name, sequence in iter_fasta(handle):
            if any(gap in sequence for gap in "-.~"):
                raise ValueError(f"Raw input contains alignment gaps: {name}")
            if pending is not None:
                if name in pending:
                    raise ValueError(f"Duplicate ASV ID: {name}")
                pending.add(name)
            count += 1
            if count % 1024 == 0:
                progress.update(count)
    if not count:
        raise ValueError("Input FASTA contains no records")
    progress.update(count)
    return count, pending


def input_snapshot(inputs: list[Path]) -> list[tuple[int, int, int, int, int]]:
    """Check for replacement or modification without rereading large alignments."""
    return [
        (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns, s.st_ctime_ns)
        for s in (path.stat() for path in inputs)
    ]


def write_run_log(
    stage: Path, args: Namespace, identity: dict, workers: int, stats: RunStats, progress_log: Path
) -> None:
    with (stage / "run.log").open("a", encoding="utf-8") as info:
        print(f"{args.prog} {__version__}\nreference={REFERENCE_NAME}", file=info)
        print(f"coordinate_map_sha256={identity['map']}\nregions_sha256={identity['regions']}", file=info)
        print(f"input={Path(args.input).resolve() if args.input != '-' else 'stdin'}", file=info)
        print(f"progress_log={progress_log}", file=info)
        print(f"min_length_bp={args.min_length}\nextraction_workers={workers}", file=info)
        if not args.extract_only:
            print(f"coverage_mode={args.coverage_mode}\nthreshold={args.min_region_coverage}", file=info)
        if not args.aligned:
            print(f"sina={identity['sina']['version']}\nthreads={args.threads}", file=info)
            db = Path(args.silva_db).resolve()
            print(f"database={db}\ndatabase_sha256={identity['inputs'][str(db)]}", file=info)
            index = Path(args.silva_db).with_suffix(".sidx").resolve()
            if str(index) in identity["inputs"]:
                print(f"index_sha256={identity['inputs'][str(index)]}", file=info)
        print(f"records={stats.records}\nunmapped={stats.unmapped}", file=info)
        for target in args.targets:
            print(target.describe(), end="", file=info)
            print(" ".join(f"{k}={v}" for k, v in sorted(stats.counts[target.stem].items())), file=info)


def process_input(
    args: Namespace,
    identity: dict,
    progress: RunProgress,
    stage: Path | TextIO,
    workers: int,
    stats: RunStats,
) -> None:
    """Open one FASTA or one SINA process. Wait for SINA before checking completeness."""
    projector = Projector()
    total, pending = args.total_records, None
    if args.aligned:
        stream = open_text(args.input)
    else:
        total, pending = validate_raw_input(args.input, progress, bool(args.targets))
        diagnostics = stage / "run.log" if isinstance(stage, Path) else progress.log
        stream = aligned_stream(
            args.input,
            args.silva_db,
            identity["sina"]["executable"],
            args.threads,
            diagnostics,
            failure_log=progress.log,
        )
    if isinstance(stage, Path):
        plan = ExtractionPlan(
            args.targets, args.min_length, not args.extract_only, args.min_region_coverage, args.coverage_mode
        )
        progress.begin("extract_targets" if args.extract_only else "combined", "records", total=total)
        with stream as handle:
            extract(handle, stage, projector, plan, pending, workers, progress, stats)
        write_run_log(stage, args, identity, workers, stats, progress.log)
    else:
        stage.write("\t".join(FIELDS) + "\n")
        progress.begin("project", "records", total=total)
        with stream as handle:
            records = iter_fasta(handle, defer_alphabet_check=True)
            for text, count, missing in projected_batches(
                records, projector, args.min_region_coverage, args.coverage_mode, workers
            ):
                stage.write(text)
                stats.records += count
                stats.unmapped += missing
                progress.update(stats.records)
        if not stats.records:
            raise ValueError("Aligned FASTA contains no records")
    if args.expect_records is not None and stats.records != args.expect_records:
        raise ValueError(f"Expected {args.expect_records} records, read {stats.records}. Output withheld")
    if not args.aligned and stats.records != total:
        raise ValueError(f"SINA emitted {stats.records} records for {total} input records")


def verify_inputs(
    inputs: list[Path],
    before: list[tuple[int, int, int, int, int]],
    identity: dict,
    progress: RunProgress,
    *,
    check_hashes: bool,
) -> None:
    """Refuse to publish output when an input changed during the run."""
    if before != input_snapshot(inputs):
        raise ValueError("An input/database changed during processing")
    if check_hashes:
        for path in inputs:
            if sha256_file(path, progress, "recheck_input") != identity["inputs"][str(path)]:
                raise ValueError(f"Input changed during processing: {path}")


def run(args: Namespace, inputs: list[Path], log: Path, output: Path | None, console: Console) -> int:
    started, started_at = time.monotonic(), timestamp()
    workers = args.threads if args.aligned else 1
    sina_threads = 0 if args.aligned else args.threads
    progress = RunProgress(log, console, args.progress_seconds, args.log_format)
    progress.event(
        "TASK_START",
        tool=args.prog,
        start=started_at,
        version=__version__,
        input=args.input,
        output=args.output,
        log=str(log),
        aligned=args.aligned,
        coverage_mode=args.coverage_mode,
        threshold=args.min_region_coverage,
        projection_workers=workers,
        sina_threads=sina_threads,
        progress_seconds=args.progress_seconds,
        target=",".join(t.name for t in args.targets),
        target_info=[
            {
                "name": t.name,
                "bp": t.length,
                "ecoli": f"{t.region.start}-{t.region.end}",
                "silva": f"{t.interval.start + 1}-{t.interval.stop}",
            }
            for t in args.targets
        ],
        min_length=args.min_length,
        extract_only=args.extract_only,
    )
    stats = RunStats()
    try:
        with progress:
            if output and output.exists() and args.targets:
                raise FileExistsError(f"Target directory already exists: {output}")
            if output and output.exists() and not (args.resume or args.force):
                raise FileExistsError(f"Output exists: {output}; use --resume or --force")
            before = input_snapshot(inputs)
            # Prealigned directory mode streams the alignment once. TSV resume preserves
            # its historical content verification, including before/after input hashes.
            hashed = inputs[1:] if args.targets else inputs
            identity = run_identity(args, load_reference(), hashed, progress)
            if args.resume and output and validated_resume(output, log, identity, progress):
                progress.finish_stage()
                progress.event("TASK_SKIP", end=timestamp(), output=str(output))
                return 0
            if output and output.exists() and not args.force:
                raise FileExistsError(f"Output failed resume verification: {output}; use --force to restart")
            destination = atomic_directory(output) if args.targets else atomic_output(args.output, args.force)
            with destination as stage:
                process_input(args, identity, progress, stage, workers, stats)
                verify_inputs(inputs, before, identity, progress, check_hashes=not args.targets)
            result = (
                {"counts": stats.counts}
                if args.targets
                else {
                    "identity": identity,
                    "output_sha256": sha256_file(output, progress, "hash_output") if output else None,
                }
            )
        elapsed = time.monotonic() - started
        progress.event(
            "TASK_DONE",
            tool=args.prog,
            records=stats.records,
            unmapped=stats.unmapped,
            start=started_at,
            end=timestamp(),
            elapsed_s=elapsed,
            records_per_s=stats.records / elapsed,
            projection_workers=workers,
            sina_threads=sina_threads,
            expected_records=args.total_records,
            **result,
        )
        return 0
    except BaseException as exc:
        progress.event(
            "TASK_FAIL",
            display=False,
            error=str(exc),
            error_type=type(exc).__name__,
            records=stats.records,
            end=timestamp(),
        )
        raise
