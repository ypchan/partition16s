"""Black-box CLI checks, including mocked external process failure paths."""

import gzip
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from threading import Barrier, Event

import pytest

from partition16s import __version__
from partition16s.fasta import iter_fasta
from partition16s.projection import FIELDS, Projector
from partition16s.workers import BATCH_SIZE, projected_batches

FIXTURES = Path(__file__).parent / "fixtures"


def cli(*args, stdin=None):
    return subprocess.run(
        [sys.executable, "-m", "partition16s", *map(str, args)],
        input=stdin,
        capture_output=True,
        text=True,
        timeout=30,
    )


def events(log):
    return [
        json.loads(line.removeprefix("PARTITION16S "))
        for line in log.read_text().splitlines()
        if line.startswith("PARTITION16S ")
    ]


@pytest.mark.parametrize("mode", ["envelope", "observed"])
def test_aligned_parallel_gzip_and_resume(tmp_path, mode):
    with (FIXTURES / "vregion_boundary_test.silva_align.fasta").open() as handle:
        records = list(iter_fasta(handle))
    records += [("duplicate", "n" + "." * 49999), ("duplicate", "~" * 50000)]
    records *= BATCH_SIZE // len(records) + 2
    source, output = tmp_path / "community.aligned.fasta.gz", tmp_path / "result.tsv"
    projector = Projector()
    expected = ["\t".join(FIELDS)]
    with gzip.open(source, "wt") as handle:
        for name, seq in records:
            handle.write(f">{name} description\r\n{seq[:80].lower()}\r\n{seq[80:]}\r\n")
            expected.append("\t".join(projector.row(name, seq, 0.7, mode)))
    args = ("--aligned", "-i", source, "-o", output, "--coverage-mode", mode, "--min-region-coverage", "0.7")
    result = cli(*args, "--threads", "30")
    assert result.returncode == 0, result.stderr
    assert output.read_bytes() == ("\n".join(expected) + "\n").encode()
    log = events(output.with_suffix(".tsv.log"))
    assert log[0]["event"] == "TASK_START" and log[0]["projection_workers"] == 30
    assert log[0]["sina_threads"] == 0
    stages = dict.fromkeys(r["stage"] for r in log if r["event"] == "TASK_PROGRESS")
    assert list(stages) == ["hash_input", "project", "recheck_input", "hash_output"]
    assert log[1]["total_bytes"] == source.stat().st_size
    assert log[-1]["records"] == len(records)
    assert log[-1]["unmapped"] == sum(line.split("\t")[2] == "NA" for line in expected[1:])
    assert "skipped" in cli(*args, "--threads", "1", "--resume").stderr


def test_projection_workers_overlap_and_preserve_order():
    both_running, second_finished = Barrier(2), Event()

    class ProjectorProbe:
        def batch_rows(self, batch, threshold, mode):
            both_running.wait(timeout=5)
            if batch[0][0] == "first":
                assert second_finished.wait(timeout=5)
            else:
                second_finished.set()
            return batch[0][0], len(batch), 0

    records = iter([("first", "")] * BATCH_SIZE + [("second", "")])
    assert list(projected_batches(records, ProjectorProbe(), 0.5, "envelope", 2)) == [
        ("first", BATCH_SIZE, 0),
        ("second", 1, 0),
    ]


def test_live_progress_with_input_pipe_still_open(tmp_path):
    output, log = tmp_path / "out.tsv", tmp_path / "live.log"
    proc = subprocess.Popen(
        [
            sys.executable,
            "-m",
            "partition16s",
            "--aligned",
            "-i",
            "-",
            "-o",
            str(output),
            "--log",
            str(log),
            "--progress-seconds",
            "1",
        ],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        proc.stdin.write((">duplicate\n" + "-" * 50000 + "\n") * BATCH_SIZE + ">waiting\n")
        proc.stdin.flush()
        deadline = time.monotonic() + 10
        while time.monotonic() < deadline:
            if log.exists() and any(r.get("records") == BATCH_SIZE for r in events(log)):
                break
            time.sleep(0.05)
        else:
            pytest.fail("Missing live record count before input EOF")
        assert proc.poll() is None and not output.exists()
        stdout, stderr = proc.communicate("A" * 50000 + "\n", timeout=10)
        assert proc.returncode == 0 and not stdout, stderr
        assert f"stage=project records={BATCH_SIZE} " in stderr
        assert events(log)[-1]["event"] == "TASK_DONE"
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.communicate()


@pytest.mark.parametrize("symbol", ["!", " ", "\x00", "é"])
def test_parallel_invalid_symbol_preserves_output(tmp_path, symbol):
    output, source = tmp_path / "out.tsv", tmp_path / "bad.fa"
    output.write_text("existing result\n")
    source.write_text((">ok\n" + "A" * 50000 + "\n") * BATCH_SIZE + ">bad\nA" + symbol + "." * 49998 + "\n")
    result = cli("--aligned", "-t", 3, "-i", source, "-o", output, "--force")
    assert result.returncode == 1 and "bad" in result.stderr
    assert events(output.with_suffix(".tsv.log"))[-1]["event"] == "TASK_FAIL"
    assert output.read_text() == "existing result\n" and not list(tmp_path.glob(".*.tmp"))


@pytest.mark.parametrize(
    "flag", ["--help", "--help_input", "--help_default", "--reference-info", "--version"]
)
def test_information_modes(flag):
    assert cli(flag).returncode == 0


def test_atomic_gzip_and_verified_resume(tmp_path):
    output = tmp_path / "regions.tsv.gz"
    args = ("--aligned", "-i", FIXTURES / "vregion_test.silva_align.fasta", "-o", output)
    result = cli(*args)
    assert result.returncode == 0, result.stderr
    with gzip.open(output, "rt") as handle:
        assert len(handle.readlines()) == 9
    before = output.read_bytes()
    result = cli(*args, "--resume")
    assert result.returncode == 0 and "skipped" in result.stderr
    assert output.read_bytes() == before
    result = cli(*args, "--resume", "--coverage-mode", "observed")
    assert result.returncode != 0
    output.write_bytes(b"truncated")
    assert cli(*args, "--resume").returncode != 0
    assert cli(*args, "--force").returncode == 0


def test_failure_retains_previous_output(tmp_path):
    source = tmp_path / "invalid.fasta"
    source.write_text(">bad\nACGT\n")
    output = tmp_path / "result.tsv"
    output.write_text("previous valid result")
    result = cli("--aligned", "-i", source, "-o", output, "--force")
    assert result.returncode != 0
    assert output.read_text() == "previous valid result"
    assert not list(tmp_path.glob(".*.tmp"))
    assert "TASK_DONE" not in Path(str(output) + ".log").read_text()


def test_stdout_has_only_tsv(tmp_path):
    result = cli(
        "--aligned",
        "-i",
        FIXTURES / "vregion_test.silva_align.fasta",
        "-o",
        "-",
        "--log",
        tmp_path / "run.log",
    )
    assert result.returncode == 0
    assert result.stdout.startswith("asv_id\t")
    assert len(result.stdout.splitlines()) == 9
    assert "Completed" not in result.stdout


def test_stdin_and_same_file_protection(tmp_path):
    data = (FIXTURES / "ecoli_341_806.silva_align.fasta").read_text()
    result = cli("--aligned", "-i", "-", "-o", "-", "--log", tmp_path / "run.log", stdin=data)
    assert result.returncode == 0
    assert "V3-V4" in result.stdout
    source = tmp_path / "input.fasta"
    source.write_text(data)
    assert cli("--aligned", "-i", source, "-o", source, "--force").returncode != 0
    assert source.read_text() == data


def mock_sina(tmp_path, exit_code=0, emits=True):
    exe = tmp_path / "sina"
    body = "#!" + sys.executable + "\nimport sys\n"
    body += "if '--version' in sys.argv:\n print('mock-SINA for process tests only'); sys.exit(0)\n"
    body += "assert sys.argv[sys.argv.index('-p') + 1] == '3'\n"
    if emits:
        body += "sys.stdout.write(" + repr((FIXTURES / "ecoli_341_806.silva_align.fasta").read_text()) + ")\n"
    body += f'sys.stderr.write("mock process diagnostic\\n");sys.exit({exit_code})\n'
    exe.write_text(body)
    exe.chmod(0o755)
    return exe


@pytest.mark.skipif(os.name == "nt", reason="POSIX executable stub")
@pytest.mark.parametrize("exit_code,emits,expected", [(0, True, 0), (9, True, 1), (0, False, 1)])
def test_external_lifecycle(tmp_path, exit_code, emits, expected):
    exe = mock_sina(tmp_path, exit_code, emits)
    database = tmp_path / "mock.arb"
    database.write_text("test placeholder, not a biological reference")
    output = tmp_path / "result.tsv"
    result = cli("-i", FIXTURES / "ecoli_341_806.fasta", "-r", database, "-o", output, "--sina", exe, "-t", 3)
    assert result.returncode == expected, result.stderr
    assert output.exists() == (expected == 0)
    start = events(output.with_suffix(".tsv.log"))[0]
    assert start["sina_threads"] == 3 and start["projection_workers"] == 1


def test_installed_command_aliases():
    """The .py command must not shadow the importable package in bin/."""
    bin_dir = Path(sys.executable).parent
    commands = [bin_dir / "partition16s", bin_dir / "partition16s.py"]
    if not all(p.is_file() for p in commands):
        pytest.skip("Run this check after wheel installation")
    for command in commands:
        result = subprocess.run(
            [str(command), "--version"], capture_output=True, text=True, timeout=30, check=False
        )
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == f"partition16s {__version__}"
