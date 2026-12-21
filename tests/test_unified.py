"""End-to-end checks for the single partition16s entry point."""

import csv
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

import pytest

from partition16s import pipeline
from partition16s.cli import main
from partition16s.fasta import iter_fasta
from partition16s.projection import Projector
from partition16s.reporting import EVENT_PREFIX
from partition16s.workers import BATCH_SIZE

FIXTURES = Path(__file__).parent / "fixtures"
REFERENCE = FIXTURES / "J01859.1.silva_align.fasta"


def read_tsv(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@pytest.mark.parametrize("mode", ["observed", "envelope"])
def test_combined_one_pass_and_matching_results(tmp_path, monkeypatch, mode):
    source = tmp_path / "input.fa.gz"
    with (FIXTURES / "vregion_test.silva_align.fasta").open() as handle:
        sequences = [s for _, s in iter_fasta(handle)]
    total = 2 * BATCH_SIZE + 1
    with gzip.open(source, "wt") as handle:
        for i in range(total):
            handle.write(f">read{i}\n{sequences[i % len(sequences)]}\n")
    out = tmp_path / "both"
    regions = tmp_path / "standalone.tsv"
    fragments = tmp_path / "extracted"
    common = ["--aligned", "-i", str(source)]
    coverage = ["--coverage-mode", mode, "--min-region-coverage", "0.71"]
    assert main([*common, "-o", str(regions), *coverage]) == 0
    assert main([*common, "-o", str(fragments), "--target", "v4", "--target", "v6", "--extract-only"]) == 0
    assert not (fragments / "regions.tsv").exists()

    reads, projections = [], []
    old_open = pipeline.open_text
    old_map = Projector.map_batch

    def count_open(path):
        reads.append(path)
        return old_open(path)

    def count_map(self, batch):
        projections.append(len(batch))
        return old_map(self, batch)

    monkeypatch.setattr(pipeline, "open_text", count_open)
    monkeypatch.setattr(Projector, "map_batch", count_map)
    assert (
        main(
            [
                *common,
                "-o",
                str(out),
                "--target",
                "v4",
                "v6",
                *coverage,
                "--expect-records",
                str(total),
                "-t",
                "3",
                "--log-format",
                "json",
            ]
        )
        == 0
    )
    assert reads == [str(source)]
    assert sorted(projections) == [1, BATCH_SIZE, BATCH_SIZE]
    assert (out / "regions.tsv").read_bytes() == regions.read_bytes()
    for file in fragments.iterdir():
        if file.name != "run.log":
            assert (out / file.name).read_bytes() == file.read_bytes()
    for pair in ("515f-806r", "967f-1046r"):
        qc = read_tsv(out / f"{pair}.qc.tsv")
        assert [row["asv_id"] for row in qc] == [f"read{i}" for i in range(total)]
        expected = Counter(
            (row["status"], row["fragment_bp"]) for row in qc if row["fasta_action"] == "written"
        )
        histogram = read_tsv(out / f"{pair}.lengths.tsv")
        assert {(r["status"], r["fragment_bp"]): int(r["count"]) for r in histogram} == expected
    events = [
        json.loads(line.removeprefix(EVENT_PREFIX))
        for line in (tmp_path / "both.log").read_text().splitlines()
    ]
    assert events[0]["target_info"][0]["silva"] == "13862-23445"
    assert events[-1]["records"] == total
    assert all(sum(c.values()) == total for c in events[-1]["counts"].values())


@pytest.mark.parametrize("problem", ["wrong_count", "duplicate", "bad_gzip", "bad_width"])
def test_failed_combined_run_leaves_only_log(tmp_path, problem):
    source = tmp_path / "input.fa.gz"
    out = tmp_path / "result"
    data = REFERENCE.read_bytes()
    if problem == "duplicate":
        data *= 2
    if problem == "bad_width":
        data += b">bad\nACGT\n"
    raw = gzip.compress(data)
    source.write_bytes(raw[:-4] if problem == "bad_gzip" else raw)
    assert (
        main(["--aligned", "-i", str(source), "-o", str(out), "--target", "v4", "--expect-records", "2"]) == 1
    )
    assert not out.exists() and not list(tmp_path.glob(".result.*"))
    log = (tmp_path / "result.log").read_text()
    assert "Failed" in log and "Completed" not in log


def test_combined_protects_existing_output_and_rejects_conflicts(tmp_path):
    out = tmp_path / "existing"
    out.mkdir()
    sentinel = out / "regions.tsv"
    sentinel.write_text("old")
    for options in (
        ["--target", "v4", "--force"],
        ["--target", "v4"],
        ["--extract-only"],
        ["--target", "v4", "--expect-records", "2", "--total-records", "1"],
    ):
        with pytest.raises(SystemExit):
            main(["--aligned", "-i", str(REFERENCE), "-o", str(out), *options])
    assert sentinel.read_text() == "old"


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX executable stub")
def test_combined_one_sina_and_missing_records(tmp_path):
    exe, db, reads = (tmp_path / name for name in ("sina", "test.arb", "reads.fa"))
    db.write_text("mock")
    reads.write_text(">J01859.1\nAAAA\n")
    calls = tmp_path / "calls"
    exe.write_text(f"""#!{sys.executable}
import sys
from pathlib import Path
if '--version' in sys.argv:
    print('mock')
    sys.exit()
with open({str(calls)!r},'a') as fh:
    fh.write('run\\n')
print(Path({str(REFERENCE)!r}).read_text())
""")
    exe.chmod(0o755)
    out = tmp_path / "both"
    args = [
        "-r",
        str(db),
        "-i",
        str(reads),
        "--sina",
        str(exe),
        "--target",
        "v34",
        "v6",
        "--primers",
        "GTGYCAGCMGCCGCGGTAA",
        "GGACTACNVGGGTWTCTAAT",
    ]
    assert main([*args, "-o", str(out)]) == 0
    assert calls.read_text().splitlines() == ["run"]
    assert read_tsv(out / "custom.qc.tsv")[0]["fragment_bp"] == "253"
    assert read_tsv(out / "regions.tsv")[0]["v_region"] == "V1-V9"
    reads.write_text(">J01859.1\nAAAA\n>missing\nCCCC\n")
    missing = tmp_path / "missing"
    assert main([*args, "-o", str(missing)]) == 1
    assert not missing.exists()
