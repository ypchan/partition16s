"""Readable progress for region assignment, V4 extraction and existing logs."""

import json
from datetime import datetime
from pathlib import Path
from typing import TextIO

from rich.console import Console
from rich.live import Live
from rich.progress_bar import ProgressBar
from rich.table import Table
from rich.text import Text

EVENT_PREFIX = "PARTITION16S "
STAGES = {
    "hash_input": "Hash input",
    "recheck_input": "Recheck input",
    "hash_output": "Hash output",
    "project": "Assign regions",
    "extract_v4": "Extract V4",
    "extract_targets": "Extract inserts",
    "combined": "Assign & extract",
    "validate_raw": "Check raw FASTA",
    "check_sina": "Check SINA",
    "hash_sina": "Hash SINA",
    "hash_db": "Hash database",
    "hash_index": "Hash SINA index",
    "resume_scan_log": "Read run log",
    "resume_hash_output": "Check saved TSV",
    "resume_check_rows": "Count saved rows",
}


def duration(seconds: float) -> str:
    if seconds < 1:
        return "<1s"
    if seconds < 60:
        return f"{seconds:.1f}s"
    hours, rest = divmod(int(seconds), 3600)
    minutes, seconds = divmod(rest, 60)
    return f"{hours}h {minutes:02d}m {seconds:02d}s" if hours else f"{minutes}m {seconds:02d}s"


def byte_size(size: float, precision: int = 2) -> str:
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if size < 1024 or unit == "TiB":
            return f"{size:.0f} B" if unit == "B" else f"{size:,.{precision}f} {unit}"
        size /= 1024


def _progress_detail(record: dict, phase: str) -> str:
    unit = next(u for u in ("bytes", "records", "lines", "files") if u in record)
    count = record[unit]
    total = record.get("total_" + unit)
    elapsed = record["elapsed_s"]
    stage = record["stage"]
    action = {
        "project": " written",
        "extract_v4": " processed",
        "extract_targets": " processed",
        "combined": " processed",
    }.get(stage, "")
    if phase == "start":
        if unit == "bytes":
            return f"{Path(record['path']).name} ({byte_size(total)})"
        if action:
            return f"Reading aligned FASTA ({total:,} ASVs expected)" if total else "Reading aligned FASTA"
        return Path(record["path"]).name if record.get("path") else "Starting"
    if not count:
        waiting = "Waiting for first output batch" if action else "In progress"
        return f"{waiting}  |  elapsed {duration(elapsed)}"

    rate = record.get(unit + "_per_s", 0)
    if unit == "bytes":
        quantity = byte_size(count)
        speed = byte_size(rate, 1) + "/s"
    else:
        noun = {"records": "ASVs", "lines": "lines", "files": "files"}[unit]
        quantity = f"{count:,} {noun}{action}"
        speed = f"{rate:,.0f} {noun}/s" if rate >= 1 else f"{rate:.2f} {noun}/s"

    if phase == "end":
        return f"{quantity} in {duration(elapsed)}  |  {speed}"
    if total:
        if count > total:
            quantity += " (exceeds expected total)"
        elif unit == "bytes":
            quantity += f" of {byte_size(total)} ({count / total:.1%})"
        else:
            quantity = f"{count:,}/{total:,} {noun}{action}"
            quantity += f" ({count / total:.1%})"
    details = [quantity, speed, f"elapsed {duration(elapsed)}"]
    if count < (total or 0) and "eta_s" in record:
        details.append(f"ETA {duration(record['eta_s'])}")
    return "  |  ".join(details)


def progress_phase(record: dict) -> str:
    """Infer the display phase for 0.3.6 logs, which had no phase field."""
    if "phase" in record:
        return record["phase"]
    if record.get("elapsed_s") == 0 and not any(
        record.get(u) for u in ("bytes", "records", "lines", "files")
    ):
        return "start"
    if record.get("total_bytes") is not None and record.get("bytes") == record["total_bytes"]:
        return "end"
    return "update"


def format_event(record: dict) -> str:
    event = record["event"]
    stamp = record.get("time") or record.get("end") or record["start"]
    local = datetime.fromisoformat(stamp.replace("Z", "+00:00")).astimezone()
    tool = record.get("tool", "partition16s")
    if event == "TASK_START":
        workers = record["projection_workers"]
        if record.get("target") or tool in ("extractv4", "extract-v4", "extract16s"):
            settings = [f"minimum {record['min_length']} bp", f"{workers} extraction worker"]
            if record.get("target") and not record.get("target_info"):
                settings.insert(0, record["target"])
            if record.get("extract_only") is False:
                settings.insert(0, f"regions ({record['coverage_mode']}, >={record['threshold']:.1%})")
        else:
            settings = [record["coverage_mode"], f"{workers} projection worker"]
        if workers != 1:
            settings[-1] += "s"
        settings.insert(
            0, "aligned FASTA" if record["aligned"] else f"SINA ({record['sina_threads']} threads)"
        )
        lines = [
            f"{tool} {record['version']}  |  {local:%Y-%m-%d %H:%M:%S %z}",
            "  Mode    " + "  |  ".join(settings),
            f"  Input   {record['input']}",
            f"  Output  {record['output']}",
        ]
        if "target_info" in record:
            for t in record["target_info"]:
                lines.append(
                    f"  Target  {t['name']}  |  {t['bp']} bp  |  J01859.1 {t['ecoli']}  |  SILVA {t['silva']}"
                )
        if "log" in record:
            lines.append(f"  Log     {record['log']}")
        return "\n".join(lines)
    if event == "TASK_PROGRESS":
        name = STAGES.get(record["stage"], record["stage"])
        detail = _progress_detail(record, progress_phase(record))
    elif event == "TASK_DONE":
        name = "Completed"
        counts = record.get("counts", {})
        by_target = counts and all(isinstance(value, dict) for value in counts.values())
        outcomes = f"{record.get('unmapped', 0):,} unmapped"
        if counts and not by_target:  # Legacy extraction logs contained flat counts.
            outcomes = " ".join(f"{key}={count}" for key, count in sorted(counts.items()))
        detail = f"{record['records']:,} ASVs  |  {outcomes}  |  elapsed {duration(record['elapsed_s'])}"
        if "records_per_s" in record:
            detail += f"  |  {record['records_per_s']:,.0f} ASVs/s overall"
        expected = record.get("expected_records")
        if expected and record["records"] != expected:
            detail += f"\n  Warning: expected {expected:,} ASVs from the display hint, processed {record['records']:,}"
        if by_target:
            for target, results in sorted(counts.items()):
                summary = "  ".join(f"{key}={value:,}" for key, value in sorted(results.items()))
                detail += f"\n  {target:<23} {summary}"
    elif event == "TASK_SKIP":
        name, detail = "Verified", "Existing result matches (skipped)"
    elif event == "TASK_FAIL":
        name = "Failed"
        detail = record.get("error") or record["error_type"]
        if "records" in record:
            detail += f"  |  {record['records']:,} ASVs processed"
    else:
        raise ValueError(f"Unknown log event {event}")
    return f"{local:%H:%M:%S}  {name:<16}  {detail}"


class ProgressDisplay:
    """Keep one updating line on a terminal and ordinary lines in pipes."""

    def __init__(self, console: Console):
        self.console = console
        self.live: Live | None = None

    def show(self, record: dict, message: str) -> None:
        if (
            record["event"] == "TASK_PROGRESS"
            and progress_phase(record) == "update"
            and self.console.is_terminal
            and self.console.file.isatty()
            and not self.console.is_dumb_terminal
            and not self.console.no_color
        ):
            view = Table.grid(padding=(0, 1))
            view.add_column()
            total = record.get("total_bytes") or record.get("total_records")
            if total and self.console.width >= len(message) + 14:
                view.add_column(width=12)
                completed = record.get("bytes", record.get("records", 0))
                view.add_row(Text(message), ProgressBar(total=total, completed=completed, width=12))
            else:
                view.add_row(Text(message))
            if self.live is None:
                self.live = Live(
                    view,
                    console=self.console,
                    auto_refresh=False,
                    transient=True,
                    redirect_stdout=False,
                    redirect_stderr=False,
                )
                self.live.start(refresh=True)
            else:
                self.live.update(view, refresh=True)
        else:
            self.clear()
            self.console.print(Text(message), soft_wrap=True)

    def clear(self) -> None:
        if self.live is not None:
            self.live.stop()
            self.live = None


def format_log_stream(source: TextIO, console: Console, total_records: int | None = None) -> None:
    """Format structured events in a tail/pipe. Preserve ordinary log and SINA lines."""
    display = ProgressDisplay(console)
    try:
        for line in source:
            if line.startswith(EVENT_PREFIX):
                try:
                    record = json.loads(line[len(EVENT_PREFIX) :])
                    # Text logs already contain the summary alongside this resume record.
                    if record.get("text_summary"):
                        continue
                    if (
                        total_records
                        and record.get("stage") in ("project", "extract_targets", "extract_v4", "combined")
                        and record.get("total_records") is None
                    ):
                        record["total_records"] = total_records
                        rate = record.get("records_per_s", 0)
                        if rate and record["records"] < total_records:
                            record["eta_s"] = (total_records - record["records"]) / rate
                    message = format_event(record)
                except (AttributeError, KeyError, StopIteration, TypeError, ValueError):
                    pass
                else:
                    display.show(record, message)
                    continue
            display.clear()
            console.print(Text(line.rstrip("\r\n")), soft_wrap=True)
    finally:
        display.clear()
