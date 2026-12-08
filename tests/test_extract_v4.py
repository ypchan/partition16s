import csv
import subprocess
import sys
from pathlib import Path

import pytest

from partition16s import __version__
from partition16s.extract_v4 import main
from partition16s.fasta import iter_fasta
from partition16s.reference import load_reference

FIXTURES = Path(__file__).parent / "fixtures"


def rows(directory):
    with (directory / "v4.qc.tsv").open() as handle:
        return {row["asv_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def records(path):
    with path.open() as handle:
        return dict(iter_fasta(handle))


def test_default_help_lists_flags(capsys):
    with pytest.raises(SystemExit) as stopped:
        main(["--help"])
    assert stopped.value.code == 0
    help_text = capsys.readouterr().out
    for flag in ("-i", "-r", "-o", "-t", "--aligned"):
        assert flag in help_text


def test_known_reference_and_boundary(tmp_path):
    out = tmp_path / "core"
    assert main(["aligned", str(FIXTURES / "vregion_boundary_test.silva_align.fasta"), str(out)]) == 0
    reference = next(iter(records(FIXTURES / "J01859.1.fasta").values())).replace("U", "T")
    assert records(out / "v4.fasta")["V4_full_576_682"] == reference[575:682]
    assert records(out / "v4.partial.fasta")["V4_half_576_629"] == reference[575:629]
    qc = rows(out)
    assert len(qc) == 11
    assert qc["V4_half_576_629"]["occupied_v4_sites"] == "54"
    assert qc["between_V3_V4_498_575"]["status"] == "no_v4"


def test_column_slice_keeps_only_internal_insertions(tmp_path):
    reference = load_reference()
    first, last = (reference.columns[i - 1] - 1 for i in (576, 682))
    seq = ["-"] * reference.alignment_length
    anchors = {col - 1 for col in reference.columns}
    inserted = next(col for col in range(first + 1, last) if col not in anchors)
    for index, base in ((first - 1, "C"), (first, "U"), (inserted, "N"), (last, "A"), (last + 1, "G")):
        seq[index] = base
    source = tmp_path / "aligned.fa"
    source.write_text(">asv1\n" + "".join(seq) + "\n")
    out = tmp_path / "out"
    assert main(["--aligned", "-i", str(source), "-o", str(out), "--min-length", "3"]) == 0
    assert records(out / "v4.fasta") == {"asv1": "TNA"}
    row = rows(out)["asv1"]
    assert (row["occupied_v4_sites"], row["ambiguous_bp"], row["internal_inserted_bp"]) == ("2", "1", "1")
    assert row["status"] == "spanning"


@pytest.mark.parametrize(
    "length_args,cutoff", [([], 50), (["--min-length", "30"], 30), (["--min-length", "80"], 80)]
)
def test_ungapped_length_filter_for_both_outputs(tmp_path, length_args, cutoff):
    reference = load_reference()
    core = reference.columns[575:682]
    source = tmp_path / "fragments.fa"
    with source.open("w") as handle:
        for status in ("partial", "spanning"):
            for length in (cutoff - 1, cutoff):
                sequence = ["-"] * reference.alignment_length
                positions = list(core[:length])
                if status == "spanning":
                    positions[-1] = core[-1]
                for col in positions:
                    sequence[col - 1] = "A"
                handle.write(f">{status}{length}\n{''.join(sequence)}\n")
    out = tmp_path / "out"
    assert main(["--aligned", "-i", str(source), "-o", str(out), *length_args]) == 0
    qc = rows(out)
    for status, filename in [("partial", "v4.partial.fasta"), ("spanning", "v4.fasta")]:
        assert records(out / filename) == {f"{status}{cutoff}": "A" * cutoff}
        short = qc[f"{status}{cutoff - 1}"]
        assert (short["status"], short["fragment_bp"], short["fasta_action"]) == (
            status,
            str(cutoff - 1),
            "too_short",
        )
        assert qc[f"{status}{cutoff}"]["fasta_action"] == "written"
    assert f"min_length_bp={cutoff}\n" in (out / "run.log").read_text()


def test_duplicate_ids_and_wrong_width_do_not_publish(tmp_path):
    out = tmp_path / "core"
    source = tmp_path / "input.fa"
    for data in [">a\nACGT\n", (">a\n" + "-" * 50_000 + "\n") * 2]:
        source.write_text(data)
        assert main(["--aligned", "-i", str(source), "-o", str(out)]) == 1
        assert not out.exists()


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX executable stub")
def test_raw_ids_reconciled_and_process_failure(tmp_path):
    source = tmp_path / "queries.fa"
    source.write_text(">missing\nAAAA\n>returned\nAAAA\n")
    db = tmp_path / "mock.arb"
    db.write_text("mock only")
    exe = tmp_path / "mock-sina"
    alignment = records(FIXTURES / "J01859.1.silva_align.fasta")
    seq = next(iter(alignment.values()))
    args = ["-i", str(source), "-r", str(db), "--sina", str(exe)]
    for code in (0, 9):
        exe.write_text(
            f"#!{sys.executable}\nimport sys\n"
            "if '--version' in sys.argv:\n print('mock'); sys.exit(0)\n"
            f"print('>returned'); print({seq!r}); sys.exit({code})\n"
        )
        exe.chmod(0o755)
        out = tmp_path / f"out{code}"
        if code != 0:
            rc = main(["raw", str(source), str(db), str(out), "8", "--sina", str(exe)])
        else:
            rc = main([*args, "-o", str(out)])
        if code == 0:
            assert rc == 0
            assert rows(out)["missing"]["status"] == "not_returned"
            assert rows(out)["returned"]["status"] == "spanning"
        else:
            assert rc == 1
            assert not out.exists()


@pytest.mark.parametrize("name", ["extractv4", "extract-v4"])
def test_installed_extractor(name):
    command = Path(sys.executable).with_name(name)
    if not command.is_file():
        pytest.skip("Run this check after installation")
    result = subprocess.run([str(command), "--version"], check=True, capture_output=True, text=True)
    assert result.stdout.strip() == f"{name} {__version__}"
