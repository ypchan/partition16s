"""Versioned reference resources; map bytes and biological anchors are checked."""

import csv
import hashlib
import io
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files

# Original source declared a different, undocumented digest; columns were verified individually.
LEGACY_DECLARED_MAP_SHA256 = "dc2bba27eb15fd359e7665d671c46eddcbe7bde10488aea00489b0d40d1ba9ec"
MAP_SHA256 = "1e937691b397541eac2d359a16a0b629cbac1afbc5423aa8043d464f45d6077c"
ALIGNMENT_LENGTH = 50_000
REFERENCE_LENGTH = 1541
REFERENCE_NAME = "SILVA_138.2_J01859.1"
ANCHORS = {27: 1042, 338: 6386, 341: 6389, 515: 11897, 806: 25319, 1541: 43283}


@dataclass(frozen=True)
class Region:
    name: str
    start: int
    end: int


@dataclass(frozen=True)
class Reference:
    columns: tuple[int, ...]
    regions: tuple[Region, ...]
    map_sha256: str
    regions_sha256: str
    alignment_length: int = ALIGNMENT_LENGTH
    sequence: str = ""


@lru_cache(maxsize=1)
def load_reference() -> Reference:
    """Load package data once; never infer coordinates from sparse anchors."""
    resource = files("partition16s").joinpath("resources")
    raw = resource.joinpath("J01859.1.ecoli_silva_coord.tsv").read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != MAP_SHA256:
        raise ValueError("Packaged coordinate map checksum mismatch")
    rows = list(csv.DictReader(io.StringIO(raw.decode()), delimiter="\t"))
    if [int(r["ecoli_pos"]) for r in rows] != list(range(1, REFERENCE_LENGTH + 1)):
        raise ValueError("Reference positions must be consecutive 1..1541")
    columns = tuple(int(r["silva_col"]) for r in rows)
    if columns[0] < 1 or columns[-1] > ALIGNMENT_LENGTH or any(a >= b for a, b in zip(columns, columns[1:])):
        raise ValueError("Reference alignment columns must be strictly increasing and in range")
    if any(columns[p - 1] != c for p, c in ANCHORS.items()):
        raise ValueError("Reference anchor mismatch")
    region_bytes = resource.joinpath("vregions.ecoli.tsv").read_bytes()
    region_rows = list(csv.reader(io.StringIO(region_bytes.decode()), delimiter="\t"))
    # The original file has a header. Preserve its biological definitions exactly.
    regions = tuple(Region(r[0], int(r[1]), int(r[2])) for r in region_rows[1:])
    if len(regions) != 9 or [r.name for r in regions] != [f"V{i}" for i in range(1, 10)]:
        raise ValueError("Expected ordered V1-V9 definitions")
    if any(not 1 <= r.start <= r.end <= REFERENCE_LENGTH for r in regions):
        raise ValueError("Invalid region coordinates")
    if any(a.end >= b.start for a, b in zip(regions, regions[1:])):
        raise ValueError("Region cores must not overlap")
    sequence = "".join(r["base"] for r in rows).replace("U", "T")
    return Reference(columns, regions, digest, hashlib.sha256(region_bytes).hexdigest(), sequence=sequence)
