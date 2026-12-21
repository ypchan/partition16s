"""Sparse reference projection; envelope and observed coverage stay distinct."""

from bisect import bisect_left, bisect_right
from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np

from .fasta import IUPAC_BASES, VALIDATION_TABLE
from .reference import Reference, Region, load_reference

GAPS = "-.~"
FIELDS = (
    "asv_id",
    "aligned_bases",
    "ecoli_start",
    "ecoli_end",
    "ecoli_span",
    "mapped_bases",
    "mapped_fraction",
    "insertions",
    "deletions",
    "v_region",
    "region_coverage",
)


@dataclass(frozen=True)
class Projection:
    aligned_bases: int
    positions: tuple[int, ...]
    insertions: int

    @property
    def start(self) -> int | None:
        return self.positions[0] if self.positions else None

    @property
    def end(self) -> int | None:
        return self.positions[-1] if self.positions else None


@dataclass(frozen=True)
class BatchProjection:
    """One projection per batch, shared by region calls and every insert."""

    aligned: list[int]
    mapped: np.ndarray
    counts: np.ndarray
    starts: np.ndarray
    ends: np.ndarray

    def target_sites(self, region: Region) -> list[int]:
        return np.count_nonzero(self.mapped[:, region.start - 1 : region.end], axis=1).tolist()

    def endpoints(self) -> list[tuple[int | None, int | None]]:
        return [
            (start, end) if count else (None, None)
            for count, start, end in zip(self.counts.tolist(), self.starts.tolist(), self.ends.tolist())
        ]


class Projector:
    """Gather homologous columns with a reusable NumPy index."""

    def __init__(self, reference: Reference | None = None):
        self.reference = reference or load_reference()
        self._columns = np.asarray(self.reference.columns, dtype=np.intp) - 1
        self._starts = np.asarray([r.start for r in self.reference.regions])
        self._ends = np.asarray([r.end for r in self.reference.regions])

    def _alignment_bytes(self, sequence: str, validated: bool) -> np.ndarray:
        if len(sequence) != self.reference.alignment_length:
            raise ValueError(f"Alignment length {len(sequence)} != {self.reference.alignment_length}")
        if not validated and sequence.translate(VALIDATION_TABLE):
            raise ValueError("Invalid aligned nucleotide symbols")
        return np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)

    @staticmethod
    def _occupied(bases: np.ndarray) -> np.ndarray:
        return (bases != ord("-")) & (bases != ord(".")) & (bases != ord("~"))

    def project(self, sequence: str, *, validated: bool = False) -> Projection:
        occupied = self._occupied(self._alignment_bytes(sequence, validated))
        aligned = int(np.count_nonzero(occupied))
        positions = tuple((np.flatnonzero(occupied[self._columns]) + 1).tolist())
        return Projection(aligned, positions, aligned - len(positions))

    def region_mapping(
        self, sequence: str, region: Region, *, validated: bool = False
    ) -> tuple[int | None, int | None, int]:
        """Whole-ASV endpoints and occupied core sites, using only reference columns."""
        bases = self._alignment_bytes(sequence, validated)
        mapped = self._occupied(bases[self._columns])
        positions = np.flatnonzero(mapped)
        if not positions.size:
            return None, None, 0
        occupied = int(np.count_nonzero(mapped[region.start - 1 : region.end]))
        return int(positions[0]) + 1, int(positions[-1]) + 1, occupied

    @staticmethod
    def _validate_assignment(threshold: float, mode: str):
        if not 0 < threshold <= 1:
            raise ValueError("Coverage threshold must be > 0 and <= 1")
        if mode not in ("envelope", "observed"):
            raise ValueError("Coverage mode must be envelope or observed")

    def assign(self, result: Projection, threshold: float = 0.5, mode: str = "envelope") -> tuple[str, str]:
        self._validate_assignment(threshold, mode)
        if not result.positions:
            return "NA", "NA"
        if mode == "observed":
            overlaps = [
                bisect_right(result.positions, r.end) - bisect_left(result.positions, r.start)
                for r in self.reference.regions
            ]
        else:
            overlaps = [
                max(0, min(result.end, r.end) - max(result.start, r.start) + 1)
                for r in self.reference.regions
            ]
        return self._labels(overlaps, threshold)

    def _labels(self, overlaps: list[int], threshold: float) -> tuple[str, str]:
        passed, details = [], []
        for i, (r, overlap) in enumerate(zip(self.reference.regions, overlaps)):
            coverage = overlap / (r.end - r.start + 1)
            if overlap:
                details.append(f"{r.name}:{coverage:.3f}")
            if overlap and coverage >= threshold:
                passed.append(i)
        # Compress consecutive runs only; V3+V5 must never be reported as V3-V5.
        groups = []
        for i in passed:
            if groups and i == groups[-1][-1] + 1:
                groups[-1].append(i)
            else:
                groups.append([i])
        labels = []
        for group in groups:
            first = self.reference.regions[group[0]].name
            last = self.reference.regions[group[-1]].name
            labels.append(first if len(group) == 1 else f"{first}-{last}")
        return "+".join(labels) or "NA", ",".join(details) or "NA"

    def row(
        self,
        seq_id: str,
        sequence: str,
        threshold: float = 0.5,
        mode: str = "envelope",
        *,
        validated: bool = False,
    ) -> list[str]:
        result = self.project(sequence, validated=validated)
        label, coverage = self.assign(result, threshold, mode)
        return self._fields(
            seq_id, result.aligned_bases, result.start, result.end, len(result.positions), label, coverage
        )

    @staticmethod
    def _fields(
        seq_id: str, aligned: int, start: int | None, end: int | None, mapped: int, label: str, coverage: str
    ) -> list[str]:
        span = end - start + 1 if mapped else None
        values = (
            seq_id,
            aligned,
            start,
            end,
            span,
            mapped,
            f"{mapped / aligned if aligned else 0:.6f}",
            aligned - mapped,
            span - mapped if mapped else None,
            label,
            coverage,
        )
        return ["NA" if v is None else str(v) for v in values]

    def map_batch(self, records: list[tuple[str, str]]) -> BatchProjection:
        """Validate complete alignments and gather their occupied reference columns."""
        width = self.reference.alignment_length
        aligned_counts = []
        # Gather directly into a compact array instead of copying all 50,000 columns twice.
        bases = np.empty((len(records), len(self._columns)), dtype=np.uint8)
        for row, (seq_id, sequence) in enumerate(records):
            if len(sequence) != width:
                raise ValueError(
                    f"Alignment length {len(sequence)} != {width} for {seq_id}. "
                    "Use the original unfiltered SILVA 138.2 opt alignment or -r for raw FASTA."
                )
            try:
                raw = sequence.encode("ascii")
            except UnicodeEncodeError:
                raise ValueError(f"Invalid nucleotide or whitespace in {seq_id}") from None
            # Include inserted bases outside the reference in the count and alphabet check.
            ungapped = raw.translate(None, b"-.~")
            if ungapped.translate(None, IUPAC_BASES):
                raise ValueError(f"Invalid nucleotide or whitespace in {seq_id}")
            bases[row] = np.frombuffer(raw, dtype=np.uint8)[self._columns]
            aligned_counts.append(len(ungapped))
        mapped = self._occupied(bases)
        counts = np.count_nonzero(mapped, axis=1)
        starts = mapped.argmax(axis=1) + 1
        ends = len(self._columns) - mapped[:, ::-1].argmax(axis=1)
        return BatchProjection(aligned_counts, mapped, counts, starts, ends)

    def batch_region_mapping(
        self, records: list[tuple[str, str]], region: Region
    ) -> Iterator[tuple[int | None, int | None, int]]:
        """Yield whole-ASV endpoints and the number of occupied sites in one core."""
        if records:
            batch = self.map_batch(records)
            for (start, end), n in zip(batch.endpoints(), batch.target_sites(region)):
                yield start, end, n

    def batch_rows(self, records: list[tuple[str, str]], threshold: float, mode: str) -> tuple[str, int, int]:
        """Validate and project a batch. Input may contain lowercase bases."""
        self._validate_assignment(threshold, mode)
        if not records:
            return "", 0, 0
        return self.region_rows(records, self.map_batch(records), threshold, mode)

    def region_rows(
        self,
        records: list[tuple[str, str]],
        batch: BatchProjection,
        threshold: float,
        mode: str,
    ) -> tuple[str, int, int]:
        """Format calls using an existing projection, without rereading sequences."""
        aligned_counts, mapped, counts = batch.aligned, batch.mapped, batch.counts
        starts, ends = batch.starts, batch.ends
        if mode == "observed":
            overlaps = np.column_stack(
                [np.count_nonzero(mapped[:, r.start - 1 : r.end], axis=1) for r in self.reference.regions]
            )
        else:
            left = np.maximum(starts[:, None], self._starts)
            right = np.minimum(ends[:, None], self._ends)
            overlaps = np.maximum(0, right - left + 1)
        lines = []
        for (seq_id, _), aligned, count, start, end, core in zip(
            records, aligned_counts, counts.tolist(), starts.tolist(), ends.tolist(), overlaps.tolist()
        ):
            if count:
                label, coverage = self._labels(core, threshold)
            else:
                start = end = None
                label = coverage = "NA"
            lines.append("\t".join(self._fields(seq_id, aligned, start, end, count, label, coverage)) + "\n")
        return "".join(lines), len(records), int(np.count_nonzero(counts == 0))
