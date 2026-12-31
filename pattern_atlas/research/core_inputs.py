"""Read verified, component-separated chromosome inputs for local pattern studies."""
from __future__ import annotations

from hashlib import sha256
import json

import numpy as np

from ..adapters.phase3 import digest
from ..models.linked_cores import shuffle_rows
from ..models.sampling import deterministic_seed
from .inputs import catalog_pins


def representatives(cohort, release):
    """Select the frozen discovery and evaluation representatives by family."""
    from ..adapters.discovery import read_intervals, related_components
    from ..builders.inputs import COLLECTION

    first = {}
    edges = [(m.genetic_id, first.setdefault(m.family, m.genetic_id)) for m in cohort.members]
    roots = related_components(read_intervals(release, COLLECTION), edges)
    groups = [roots[m.genetic_id] for m in cohort.members]
    forbidden = {groups[i] for i in np.r_[cohort.catalog, cohort.reference]}

    def unique(indices, blocked):
        chosen = {}
        for i in sorted(indices, key=lambda j: cohort.members[j].master_id):
            if groups[i] not in blocked:
                chosen.setdefault(groups[i], i)
        return np.array(list(chosen.values()))

    cat, fit = unique(cohort.catalog, set()), unique(cohort.fit_only, forbidden)
    if (len(cat), len(fit), len(set(groups[i] for i in np.r_[cat, fit]))) != (7999, 587, 8586):
        raise ValueError("Component count or separation changed")
    return cat, fit


def validate(folder):
    info = json.loads((folder/"inputs.json").read_text())
    if info["inputs"] != catalog_pins() or (info["n_train"], info["n_test"]) != (7999, 587):
        raise ValueError("Incompatible panel or partition")
    return info


def read_chrom(folder, chrom):
    meta = validate(folder)
    for ext in ("json", "npz", "npy"):
        name = f"{chrom}.{ext}"
        if digest(folder/name) != meta["files"][name]:
            raise ValueError("Chromosome cache changed")
    table = json.loads((folder/f"{chrom}.json").read_text())
    with np.load(folder/f"{chrom}.npz") as z:
        table.update({key: z[key] for key in z.files})
    table["n"] = int(table["n"])
    raw = np.load(folder/f"{chrom}.npy", mmap_mode="r")
    if raw.shape[1] != meta["n_train"]+meta["n_test"] or table["n"] != meta["n_train"]:
        raise ValueError("Partition mismatch")
    return table, raw


def observations(table, raw, chrom, control=False):
    x = raw[table["calls"]]
    x = np.where(x >= 0, x == table["minor"][:, None], -1).astype(np.int8)
    if control:
        n = table["n"]
        rng = np.random.default_rng(deterministic_seed(f"survey-null|{chrom}"))
        for s in (slice(None, n), slice(n, None)):
            x[:, s] = shuffle_rows(rng, x[:, s], table["labels"][s])
    return x


def definition_id(chrom, cols, minor):
    """Bind an exact sequence to the pinned assay, including column polarity."""
    name = str(chrom) + "|" + ",".join(f"{j}={k}" for j, k in zip(cols, minor, strict=True))
    return "core_" + sha256(name.encode()).hexdigest()[:20]
