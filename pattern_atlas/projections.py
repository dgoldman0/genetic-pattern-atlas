"""Compact, read-only window observations. No genotype arrays or numerical imports."""
from __future__ import annotations

from array import array
from collections import Counter
import json
from pathlib import Path
import sys
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from .format import canonical_json

MISSING = 65535
SCALE = 65534


def _words(raw):
    values = array("H")
    values.frombytes(raw)
    if sys.byteorder != "little":
        values.byteswap()
    return values


def write_projections(path, people, groups):
    """Write a deterministic group stream. The first column holds the observation count."""
    index = {"people": people, "groups": []}
    with ZipFile(path, "x") as z:
        for i, (ids, raw) in enumerate(groups):
            if len(raw) != 2 * (1 + len(ids)) * len(people):
                raise ValueError("Truncated projection group")
            index["groups"].append(ids)
            z.writestr(ZipInfo(str(i)), raw, compress_type=ZIP_DEFLATED, compresslevel=1)
        z.writestr(ZipInfo("index.json"), canonical_json(index), compress_type=ZIP_DEFLATED)


class Projections:
    """Each stored column corresponds to one atomic vertex. Compounds use the same rows."""

    def __init__(self, path: Path, store):
        self.path = path
        self.vertices = store.vertices
        self.roles = store.person_roles
        self.location = {}
        with ZipFile(path) as z:
            index = json.loads(z.read("index.json"))
            self.people = index["people"]
            self.groups = index["groups"]
            ids = [pid for pid, gid in self.people]
            if (sorted(ids) != sorted(self.roles) or len({gid for pid, gid in self.people}) != len(ids)
                    or not set(self.roles.values()) <= {"catalog", "reference", "fit"}):
                raise ValueError("Projection participants do not match the descriptive roster")
            if z.namelist() != [str(i) for i in range(len(self.groups))] + ["index.json"]:
                raise ValueError("Invalid projection archive index")
            seen_sets = set()
            for i, keys in enumerate(self.groups):
                if not keys or z.getinfo(str(i)).file_size != 2 * len(ids) * (1 + len(keys)):
                    raise ValueError("Projection width mismatch")
                for j, key in enumerate(keys, 1):
                    if key in self.location or key not in self.vertices:
                        raise ValueError("Duplicate or unknown projected vertex")
                    self.location[key] = (i, j)
                cset = self.vertices[keys[0]].competing_set_id
                if cset in seen_sets or any(self.vertices[k].competing_set_id != cset for k in keys):
                    raise ValueError("Split or incompatible competing set")
                seen_sets.add(cset)
                if any(self.vertices[k].evidence_block_ids != self.vertices[keys[0]].evidence_block_ids for k in keys):
                    raise ValueError("Incompatible competitors in projection group")
        required = {k for k, v in self.vertices.items() if v.builder in ("short_ld", "rare_pair")}
        if self.location.keys() != required:
            raise ValueError("Projection archive does not cover all local atoms")
        self.rows = len(ids) * len(required)

    def observations(self, vertex_id):
        vertex = self.vertices[vertex_id]
        keys = vertex.metadata["parts"] if vertex.builder == "local_combination" else [vertex_id]
        n = len(self.people)
        columns = []
        with ZipFile(self.path) as z:
            for key in keys:
                if key not in self.location:
                    raise ValueError("No compact projection for this vertex")
                i, j = self.location[key]
                raw = _words(z.read(str(i)))
                columns.append((raw[:n], raw[j*n:(j+1)*n]))
        for row, (person, assay) in enumerate(self.people):
            scores = [values[row] for _, values in columns]
            supported = MISSING not in scores
            yield {"person_id": person, "genetic_id": assay, "split_role": self.roles[person],
                   "vertex_id": vertex_id, "n_obs": [count[row] for count, _ in columns],
                   "scores": [None if s == MISSING else s/SCALE for s in scores],
                   "supported": supported,
                   "in_comparison": supported and all(s > SCALE//2 for s in scores[1:-1]),
                   "match": all(s > SCALE//2 for s in scores) if supported else None}

    def audit(self):
        """Check all abstentions, competition groups and observation counts without NumPy."""
        counts = Counter()
        n = len(self.people)
        with ZipFile(self.path) as z:
            for i, keys in enumerate(self.groups):
                raw = _words(z.read(str(i)))
                first = self.vertices[keys[0]]
                rare = first.builder == "rare_pair"
                minimum = 2 if rare else 6
                if rare and len(keys) != 1:
                    raise ValueError("Expected one low-frequency state")
                cols = [raw[j*n:(j+1)*n] for j in range(len(keys)+1)]
                for count, *scores in zip(*cols):
                    if (count < minimum) != (scores[0] == MISSING):
                        raise ValueError("Abstention mismatch")
                    if count < minimum:
                        if any(s != MISSING for s in scores):
                            raise ValueError("Partial group abstention")
                        counts["unassessed"] += len(scores)
                    else:
                        if (MISSING in scores or sum(scores) > SCALE + len(keys) or
                                (rare and (count != 2 or scores[0] not in (0, SCALE)))):
                            raise ValueError("Invalid projection weights")
                        counts["supported"] += len(scores)
        return dict(counts)
