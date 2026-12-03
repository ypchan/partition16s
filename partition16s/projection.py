"""Sparse reference projection; envelope and observed coverage stay distinct."""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from operator import itemgetter

from .fasta import VALIDATION_TABLE
from .reference import Reference, load_reference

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


class Projector:
    """Precompile sparse column extraction once per run (1541 of 50000 sites).

    itemgetter performs column selection in C. Counting all alignment gaps uses
    compiled string operations; query-length work is not replaced by a Python
    loop over all alignment columns.
    """

    def __init__(self, reference: Reference | None = None):
        self.reference = reference or load_reference()
        self._select = itemgetter(*(c - 1 for c in self.reference.columns))

    def project(self, sequence: str, *, validated: bool = False) -> Projection:
        if len(sequence) != self.reference.alignment_length:
            raise ValueError(f"Alignment length {len(sequence)} != {self.reference.alignment_length}")
        # The CLI parser already validates and uppercases each record.
        # Public callers retain validation unless they explicitly opt out.
        if not validated:
            if sequence.translate(VALIDATION_TABLE):
                raise ValueError("Invalid aligned nucleotide symbols")
            sequence = sequence.upper()
        aligned = len(sequence) - sum(sequence.count(g) for g in GAPS)
        positions = tuple(p for p, b in enumerate(self._select(sequence), 1) if b not in GAPS)
        return Projection(aligned, positions, aligned - len(positions))

    def assign(self, result: Projection, threshold: float = 0.5, mode: str = "envelope") -> tuple[str, str]:
        if not 0 < threshold <= 1:
            raise ValueError("Coverage threshold must be > 0 and <= 1")
        if mode not in ("envelope", "observed"):
            raise ValueError("Coverage mode must be envelope or observed")
        if not result.positions:
            return "NA", "NA"
        passed, details = [], []
        for i, r in enumerate(self.reference.regions):
            if mode == "observed":
                overlap = bisect_right(result.positions, r.end) - bisect_left(result.positions, r.start)
            else:
                overlap = max(0, min(result.end, r.end) - max(result.start, r.start) + 1)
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
        mapped = len(result.positions)
        span = result.end - result.start + 1 if mapped else None
        values = (
            seq_id,
            result.aligned_bases,
            result.start,
            result.end,
            span,
            mapped,
            f"{mapped / result.aligned_bases if result.aligned_bases else 0:.6f}",
            result.insertions,
            span - mapped if mapped else None,
            label,
            coverage,
        )
        return ["NA" if v is None else str(v) for v in values]
