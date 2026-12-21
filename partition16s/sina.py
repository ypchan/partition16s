"""External SINA process lifecycle; stderr goes directly to the run log."""

import shutil
import subprocess
from contextlib import contextmanager
from pathlib import Path


def resolve_sina(executable: str) -> tuple[str, str]:
    resolved = shutil.which(executable)
    if not resolved:
        raise ValueError(f"SINA not found: {executable}; install SINA separately or use --aligned")
    probe = subprocess.run([resolved, "--version"], capture_output=True, text=True, timeout=30, check=True)
    return resolved, (probe.stdout + probe.stderr).strip()


@contextmanager
def aligned_stream(
    input_path: str,
    database: str,
    executable: str,
    threads: int,
    log: Path,
    *,
    failure_log: Path | None = None,
):
    """No shell and no piped stderr; errors never publish a completed output.

    SINA supports gzipped FASTA directly. Threads belong to SINA, not Python
    workers. --turn all preserves the legacy orientation search convention.
    """
    command = [
        executable,
        "-i",
        input_path,
        "-r",
        database,
        "--intype",
        "fasta",
        "--turn",
        "all",
        "--outtype",
        "fasta",
        "-o",
        "-",
        "-p",
        str(threads),
    ]
    with log.open("a", encoding="utf-8") as stderr:
        process = subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=stderr, text=True, encoding="utf-8", bufsize=1024 * 1024
        )
        try:
            if process.stdout is None:
                raise RuntimeError("Unable to read SINA stdout")
            yield process.stdout
            code = process.wait()
            if code:
                raise RuntimeError(f"SINA failed with exit code {code}. See {failure_log or log}")
        except Exception as exc:
            # A staged run.log is removed on failure. Preserve the diagnostic tail.
            if failure_log and failure_log != log:
                with log.open("rb") as handle:
                    handle.seek(max(0, handle.seek(0, 2) - 4096))
                    detail = handle.read().decode(errors="replace").strip()
                if detail:
                    raise RuntimeError(f"{exc}\n{detail}") from exc
            raise
        finally:
            if process.stdout:
                process.stdout.close()
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
