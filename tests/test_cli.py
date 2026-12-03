"""Black-box CLI checks, including mocked external process failure paths."""

import gzip
import os
import subprocess
import sys
from pathlib import Path

import pytest

FIXTURES = Path(__file__).parent / "fixtures"


def cli(*args, stdin=None):
    return subprocess.run(
        [sys.executable, "-m", "partition16s", *map(str, args)],
        input=stdin,
        capture_output=True,
        text=True,
        timeout=30,
    )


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
    result = cli("-i", FIXTURES / "ecoli_341_806.fasta", "-r", database, "-o", output, "--sina", exe)
    assert result.returncode == expected, result.stderr
    assert output.exists() == (expected == 0)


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
        assert result.stdout.strip() == "partition16s 0.3.4"
