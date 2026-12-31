"""Pinned public inputs and study identities for diploid core comparisons."""
from __future__ import annotations

import csv
import json
from pathlib import Path

from ..adapters.phase3 import digest

HERE = Path(__file__).resolve().parents[2] / "audits"
DESIGN = "3536aab0da665c9358565f04519fc1ce001b8c386c48b29f4cd2003220abfd1e"
REPORT = "25901b931ad1f8e08bee9a1a965154ea369dacec595abb8d477eecb5b2a3b121"
INVENTORY = "18998c2d763d05d95d1b91e1dd8328917eb821653270832c82988d107d1f808d"
META = {
    "inputs": "99df8adb501312cfd8afbcdc687b78a27931eefdcf8be7251bf271ac503443c0",
    "karasuk3_diploid_qc": "d61c3be36b137afa09e3ee7bbcde3262f57cb9ac58f03645033c362ef29dd393",
    "archive": "773e29d4ab4d5993cbe1a001b3d81ad77f8bccdbfb602d0b4c48ef350958fee1",
    "archive_sample": "bb8feda05d1377f06e836a77c0daf2dcef618b310a095b2294d47de110c2b5a7",
    "archive_panel": "18b5e2dde6ae214f437d2d39ff2240f7814663c4a48d56b3af0c689b2f164689",
    "all_rare_haplotypes": "66fc51eb0dd8132f3e15233e789d3fc1d1ca7335d76172a4f6d9986ac30d2c58",
    "states": "7ed4ab0fc08a57bbc86bcb6c80d0ae3780d43abfae74491e1be2ac7dd346a1ce",
}
FAMILY = ["I3950", "I3388", "I3949", "I6714"]


def check(ok, message):
    if not ok:
        raise ValueError(message)


def verify(path, pin):
    check(digest(path) == pin, f"Changed input {path.name}")
    return path


def table(meta, key):
    with verify(meta/(key+".tsv"), META[key]).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def survey(evidence):
    verify(HERE/"MINI_Y_DIPLOID_DESIGN.md", DESIGN)
    report = json.loads(verify(HERE/"mini_y_survey.json", REPORT).read_text())
    ledger = json.loads(verify(evidence/"manifest.json", report["evidence"]).read_text())
    return report, ledger
