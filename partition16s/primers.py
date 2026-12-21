"""Locate primer-free inserts on the packaged J01859.1 reference."""

import re
from dataclasses import dataclass

from .reference import Reference, Region

# Gene-specific sequences, both written 5' to 3'. Sources are listed in README.md.
OLIGOS = {
    "27f": "AGAGTTTGATCMTGGCTCAG",
    "341f": "CCTACGGGNGGCWGCAG",
    "515f": "GTGYCAGCMGCCGCGGTAA",
    "799f": "AACMGGATTAGATACCCKG",
    "967f": "CAACGCGAAGAACCTTACC",
    "338r": "TGCTGCCTCCCGTAGGAGT",
    "534r": "ATTACCGCGGCTGCTGG",
    "805r": "GACTACHVGGGTATCTAATCC",
    "806r": "GGACTACNVGGGTWTCTAAT",
    "926r": "CCGYCAATTYMTTTRAGTTT",
    "1046r": "CGACAGCCATGCANCACCT",
    "1193r": "ACGTCATCCCCACCTTCC",
    "1492r": "RGYTACCTTGTTACGACTT",
}
PRESETS = {
    "v12": "27f-338r",
    "v13": "27f-534r",
    "v19": "27f-1492r",
    "v3": "341f-534r",
    "v34": "341f-805r",
    "v34-806r": "341f-806r",
    "v4": "515f-806r",
    "v45": "515f-926r",
    "v57": "799f-1193r",
    "v6": "967f-1046r",
}
IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "R": "AG",
    "Y": "CT",
    "M": "AC",
    "K": "GT",
    "S": "CG",
    "W": "AT",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class Target:
    region: Region
    interval: slice
    forward: str = ""
    reverse: str = ""

    @property
    def name(self) -> str:
        return self.region.name if self.forward else "core"

    @property
    def stem(self) -> str:
        return self.region.name.lower()

    @property
    def length(self) -> int:
        return self.region.end - self.region.start + 1

    def describe(self) -> str:
        text = (
            f"target={self.name}\nreference_bp={self.length}\n"
            f"ecoli={self.region.start}-{self.region.end}\n"
            f"silva_columns={self.interval.start + 1}-{self.interval.stop}\n"
        )
        if self.forward:
            text += f"forward={self.forward}\nreverse={self.reverse}\n"
        return text


def unique_start(sequence: str, primer: str) -> int:
    """Return the zero-based start of a unique exact IUPAC hit, including overlaps."""
    if not primer or set(primer).difference(IUPAC):
        raise ValueError(f"Expected a nonempty IUPAC primer, got {primer!r}")
    pattern = "".join(f"[{IUPAC[base]}]" for base in primer)
    hits = list(re.finditer(f"(?={pattern})", sequence))
    if len(hits) != 1:
        raise ValueError(f"Primer {primer} has {len(hits)} matches on J01859.1, expected exactly one")
    return hits[0].start()


def primer_target(ref: Reference, name: str, forward: str, reverse: str) -> Target:
    """Map primer 3' ends and retain all alignment columns strictly between them."""
    forward, reverse = (p.upper().replace("U", "T") for p in (forward, reverse))
    left = unique_start(ref.sequence, forward) + len(forward)
    right = len(ref.sequence) - unique_start(ref.sequence.translate(COMPLEMENT)[::-1], reverse) - len(reverse)
    if left >= right:
        raise ValueError("Primers are reversed, overlap or leave no insert on J01859.1")
    return Target(
        Region(name, left + 1, right), slice(ref.columns[left - 1], ref.columns[right] - 1), forward, reverse
    )


def resolve_target(ref: Reference, name: str) -> Target:
    key = name.lower().replace("/", "-")
    if key == "core":
        region = next(r for r in ref.regions if r.name == "V4")
        return Target(region, slice(ref.columns[region.start - 1] - 1, ref.columns[region.end - 1]))
    key = {
        "v1-v2": "v12",
        "v1-v9": "v19",
        "v5-v7": "v57",
        "v3-v4": "v34",
        "v4-v5": "v45",
        "v1-v3": "v13",
        "341f-785r": "341f-805r",
        "967f-1064r": "967f-1046r",
    }.get(key, key)
    pair = PRESETS.get(key, key)
    if pair not in PRESETS.values():
        raise ValueError(f"Unknown target {name!r}. See --list-targets or use --primers FWD REV")
    fwd, rev = pair.split("-")
    return primer_target(ref, pair, OLIGOS[fwd], OLIGOS[rev])


def target_table(ref: Reference) -> str:
    rows = ["alias\ttarget\tecoli_start\tecoli_end\treference_bp\tsilva_start\tsilva_end\tforward\treverse"]
    for alias in ("core", *PRESETS):
        t = resolve_target(ref, alias)
        rows.append(
            f"{alias}\t{t.name}\t{t.region.start}\t{t.region.end}\t{t.length}\t{t.interval.start + 1}\t{t.interval.stop}\t{t.forward or '-'}\t{t.reverse or '-'}"
        )
    return "\n".join(rows)
