"""Portable SHA-256 bindings and IO helpers for the cross_scale pilot."""
from __future__ import annotations

import json
from pathlib import Path
import sys
from typing import Any

ROOT = Path(__file__).resolve().parent
REPO = ROOT.parent
EVIDENCE = ROOT / "evidence"

for sub in ("atlas", "atlas/builders", "multilocus", "carriers", "copies", "flanks"):
    p = str(REPO / sub)
    if p not in sys.path:
        sys.path.append(p)

from records_io import (
    COLLECTION,
    N_PERMUTATIONS,
    PCA_CHROMS,
    PCA_COMPONENTS,
    PILOT_CHROMS,
    PINS,
    checked,
    dependencies,
    digest,
    dump_json,
    load_ledger,
    load_tv_map,
    read,
    require,
    save_ledger,
    sha,
    table,
    unpack_dosage,
)

SEED_CS_REP = "95001"
SEED_CS_NONIBD = "95002"
SEED_CS_UNIFIED = "95003"
SEED_CS_PERM = 95004
SEED_CS_EM = 95005
SEED_CS_MASK = 95006


def bind() -> None:
    """Verify every read-only dependency in cross_scale/dependencies.tsv and multilocus/inputs.tsv."""
    for row in read(ROOT / "dependencies.tsv"):
        checked((REPO / row["file"]).read_bytes(), row)
    dependencies()


def load_plan(path: Path) -> dict[str, Any]:
    sel_path = ROOT / "selection.tsv"
    if sel_path.exists():
        pin, = read(sel_path)
        raw = checked(path.read_bytes(), pin)
    else:
        raw = path.read_bytes()
    plan = json.loads(raw)
    require(plan["collection"] == COLLECTION, "Wrong identity register")
    return plan
