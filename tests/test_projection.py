"""Regression against original aligned sequences and independently saved TSVs."""

import csv
from io import StringIO
from pathlib import Path

import pytest

from partition16s.fasta import iter_fasta, open_text
from partition16s.projection import FIELDS, Projector
from partition16s.reference import load_reference

FIXTURES = Path(__file__).parent / "fixtures"
PAIRS = [
    ("vregion_test.silva_align.fasta", "vregion_test.pipe.tsv"),
    ("test.stdout.fasta", "test.vregion.tsv"),
    ("test.stdout.fasta", "test.ecoli_coord.tsv"),
    ("vregion_test.silva_align.fasta", "vregion_test.tsv"),
    ("vregion_boundary_test.silva_align.fasta", "vregion_boundary_test.tsv"),
    ("ins40.shift.fasta", "ins40.shift.tsv"),
    ("ins40.forbid.fasta", "ins40.forbid.tsv"),
    ("ins40.remove.fasta", "ins40.remove.tsv"),
    ("overhang.attach.align.fasta", "overhang.attach.tsv"),
    ("overhang.remove.align.fasta", "overhang.remove.tsv"),
    ("ecoli_341_806.silva_align.fasta", "ecoli_341_806.fasta.text"),
]


@pytest.mark.parametrize("alignment,expected_file", PAIRS)
def test_original_outputs(alignment, expected_file):
    projector = Projector()
    with open_text(FIXTURES / expected_file) as handle:
        expected = list(csv.DictReader(handle, delimiter="\t"))
    with open_text(FIXTURES / alignment) as handle:
        records = list(iter_fasta(handle))
    rows = [projector.row(i, s) for i, s in records]
    text, count, unmapped = projector.batch_rows(records, 0.5, "envelope")
    assert text == "".join("\t".join(row) + "\n" for row in rows)
    assert (count, unmapped) == (len(rows), sum(row[2] == "NA" for row in rows))
    actual = [dict(zip(FIELDS, row)) for row in rows]
    assert len(actual) == len(expected)
    # Original files need not have the same record ordering as the alignments.
    expected_by_id = {r["asv_id"]: r for r in expected}
    for row in actual:
        assert all(row[k] == v for k, v in expected_by_id[row["asv_id"]].items())


def make_alignment(positions, extra_column=None):
    r = load_reference()
    seq = ["-"] * r.alignment_length
    for p in positions:
        seq[r.columns[p - 1] - 1] = "A"
    if extra_column is not None:
        seq[extra_column] = "C"
    return "".join(seq)


def test_internal_deletion_changes_observed_not_envelope():
    p = Projector()
    result = p.project(make_alignment([433, 497]))
    assert p.assign(result, mode="envelope") == ("V3", "V3:1.000")
    assert p.assign(result, mode="observed") == ("NA", "V3:0.031")
    row = p.row("deletion", make_alignment([433, 497]))
    assert row[8] == "63"


def test_discontinuous_regions_are_not_filled_in():
    p = Projector()
    result = p.project(make_alignment(list(range(433, 498)) + list(range(822, 880))))
    assert p.assign(result, mode="observed")[0] == "V3+V5"
    assert p.assign(result, mode="envelope")[0] == "V3-V5"


def test_empty_mapping_and_insertion_only():
    p = Projector()
    assert p.row("empty", "-" * 50000)[2:6] == ["NA", "NA", "NA", "0"]
    assert p.row("insertion", make_alignment([], extra_column=0))[7] == "1"


@pytest.mark.parametrize("threshold", [0, -1, 1.1, float("nan")])
def test_invalid_threshold(threshold):
    p = Projector()
    with pytest.raises(ValueError):
        p.assign(p.project(make_alignment([433])), threshold)


@pytest.mark.parametrize("text", ["ACGT", ">\nACGT", ">empty\n", ">a\nAC GT", ">a\nAC!T"])
def test_invalid_fasta(text):
    with pytest.raises(ValueError):
        list(iter_fasta(StringIO(text)))


def test_duplicates_and_ambiguous_sites_are_explicit():
    assert [i for i, _ in iter_fasta(StringIO(">x\nACN\n>x two\nUTR\n"))] == ["x", "x"]
    p = Projector()
    seq = make_alignment([433]).replace("A", "N")
    assert p.project(seq).positions == (433,)


def test_reference_roundtrip():
    p = Projector()
    with open_text(FIXTURES / "J01859.1.silva_align.fasta") as handle:
        _, seq = next(iter_fasta(handle))
    row = p.row("reference", seq)
    assert row[1:6] == ["1541", "1", "1541", "1541", "1541"]
    assert row[9] == "V1-V9"


def test_mixed_symbols_and_sparse_core_match_scalar_counts():
    projector = Projector()
    ref = projector.reference
    v4 = next(region for region in ref.regions if region.name == "V4")
    # Interleave all three gaps with upper/lower-case bases and IUPAC ambiguity.
    alphabet = "-.~aCgTuRySwKmBdHvN"
    seq = (alphabet * (1 + ref.alignment_length // len(alphabet)))[: ref.alignment_length]
    expected = tuple(i for i, col in enumerate(ref.columns, 1) if seq[col - 1] not in "-.~")
    aligned = sum(base not in "-.~" for base in seq)
    result = projector.project(seq)
    assert result.positions == expected
    assert result.aligned_bases == aligned
    assert result.insertions == aligned - len(expected)
    assert projector.region_mapping(seq, v4) == (
        expected[0],
        expected[-1],
        sum(v4.start <= pos <= v4.end for pos in expected),
    )
    assert projector.region_mapping("." * ref.alignment_length, v4) == (None, None, 0)
    batch = [("mixed", seq), ("unmapped", "." * ref.alignment_length)]
    assert list(projector.batch_region_mapping(batch, v4)) == [
        projector.region_mapping(sequence, v4) for _, sequence in batch
    ]
