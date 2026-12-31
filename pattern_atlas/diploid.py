"""Read-only summaries of higher-resolution observations for the mini-Y survey."""
from __future__ import annotations

from hashlib import sha256
import gzip
import json
from pathlib import Path

SURVEY = "cd1452c8d8ee4a642397ec66f9266dadbddac9768e7181c57f5142b6c1e65e3f"
EVIDENCE = "ce98b23347eddff61595aebd1727c27612c1b2ea314ebb7d739cb04657f52dd2"
DIRECT = (1 << 68)-1
ARCHIVE = ((1 << 33)-1) << 68


def checked(path, pin):
    data = path.read_bytes()
    if sha256(data).hexdigest() != pin:
        raise ValueError(f"Damaged diploid evidence {path.name}")
    return data


def mask(people, select):
    return sum(1 << i for i, person in enumerate(people) if select(person))


def individuals(copies):
    """Collapse both imputed copies to their one observed person."""
    return sum(1 << (68+i) for i in range(33) if (copies >> (2*i)) & 3)


def distinct(a, b):
    """Allow two people to witness the two states, even when phase is ambiguous."""
    return bool(a and b and (a | b).bit_count() >= 2)


class DiploidEvidence:
    """Bit i denotes person i. Per-copy fields put the first copy at bit 2*i."""

    def __init__(self, folder: Path, survey: str):
        self.folder = folder
        self.meta = json.loads(checked(folder/"manifest.json", EVIDENCE))
        if self.meta["survey"] != survey or survey != SURVEY:
            raise ValueError("Wrong survey for the diploid comparison")
        people = self.meta["people"]
        self.reps = mask(people, lambda p: p["representative"])
        self.ext = self.reps & mask(people, lambda p: not p["connected"])
        self.prior = self.reps & mask(people, lambda p: p["atlas"])
        self.early = self.reps & mask(people, lambda p: p["period"] == "early")
        self.late = self.reps & mask(people, lambda p: p["period"] == "late")
        self.dates = [p["date"] for p in people]

    def chromosome(self, chrom):
        name = f"observations-{chrom}.json.gz"
        data = checked(self.folder/name, self.meta["files"][name])
        return json.loads(gzip.decompress(data))

    def core(self, row):
        complete, compatible, forced = row["real"]["bounds"]
        old = row["real"]["old"][1] & self.prior
        inferred = row["real"]["inferred"]
        dates = [year for i, year in enumerate(self.dates) if forced & self.reps & (1 << i)]
        return dict(id=row["id"], measured=(complete & self.reps).bit_count(),
                    direct_unambiguous=(forced & DIRECT & self.reps).bit_count(),
                    reads_unambiguous=(forced & ARCHIVE & self.reps).bit_count(),
                    ambiguous=((compatible ^ forced) & self.reps).bit_count(),
                    external_unambiguous=(forced & self.ext).bit_count(),
                    external_compatible=(compatible & self.ext).bit_count(),
                    early_unambiguous=(forced & self.early).bit_count(),
                    late_unambiguous=(forced & self.late).bit_count(),
                    first_mean_ce=min(dates, default=None), last_mean_ce=max(dates, default=None),
                    old_exact=old.bit_count(), old_exact_excluded=(old & complete & ~compatible).bit_count(),
                    inferred_measured=individuals(inferred[0]).bit_count(),
                    inferred_matches=individuals(inferred[1]).bit_count(),
                    family_copies=row["transmitted"][1].bit_count())

    def split(self, row):
        s = row["real"]

        def counts(states):
            return [(v & self.reps).bit_count() for v in states]

        return dict(id=row["id"], route=row["route"], primary=row["primary"],
                    left_bp=row["bp"][0], right_bp=row["bp"][1], same=row["same"],
                    old_polarity_reversed=row["flipped"], old_paired=row["corrected"]["n"],
                    old_corrected=row["corrected"], old_recorded=row["original"],
                    measured=(s["complete"] & self.reps).bit_count(),
                    compatible=(s["paired"] & self.reps).bit_count(),
                    single_state=(s["resolved"] & self.reps).bit_count(),
                    independent=s["independent"], all_representatives=s["descriptive"],
                    certain=counts(s["certain"]), possible=counts(s["possible"]),
                    early=[(v & self.early).bit_count() for v in s["certain"]],
                    late=[(v & self.late).bit_count() for v in s["certain"]],
                    inferred_people=[individuals(v).bit_count() for v in s["inferred"]],
                    family_copies=[v.bit_count() for v in s["transmitted"]])

    def inspect(self, chrom, key):
        doc = self.chromosome(chrom)
        core = next((x for x in doc["cores"] if x["id"] == key), None)
        if core is None:
            raise ValueError("Unknown definition on this chromosome")
        return dict(core=self.core(core), total_representatives=self.reps.bit_count(),
                    tag_order=["00", "01", "10", "11"], splits=[
                        self.split(x) for x in doc["splits"] if x["id"] == key])
