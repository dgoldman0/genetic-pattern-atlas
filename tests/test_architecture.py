"""Enforce source dependencies without importing any numerical packages."""
from __future__ import annotations

import ast
from collections import Counter
from importlib.util import resolve_name
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
UPSTREAM = {"genetic_network", "genetic_kinship", "adaptive_kinship"}
RAW_INPUTS = {"panel.tsv", "panel.npz", "markers.snp", "merge_manifest.tsv", "merged.jsonl", "checksums.tsv"}
ADAPTER = "pattern_atlas.adapters.discovery"


# Only the dependencies present in the unfinished branch checkpoint are permitted.
# Remove each entry when its consumer switches to the shared interfaces.
CHECKPOINT = {
    "audits.autosomal_branches": (
        "audits.biographies.MACRO_REGIONS", "audits.biographies.STORE_MANIFEST_PIN",
        "audits.biographies.TOOLKIT_PIN", "audits.biographies._classify_assay",
        "audits.biographies._classify_region", "panel.tsv", "merged.jsonl",
    ),
    "audits.autosomal_branches_scan": (
        "audits.biographies.MACRO_REGIONS", "audits.biographies.TOOLKIT_PIN",
        "audits.autosomal_branches.BIOGRAPHIES_JSON_PIN",
        "audits.autosomal_branches.HIERARCHICAL_JSON_PIN",
        "audits.autosomal_branches._in_masked_bp",
        "audits.autosomal_branches._load_metadata_and_partition",
        "audits.autosomal_branches.verify_pinned_inputs", "panel.tsv",
        "pattern_atlas.models.branch_models._site_equalized_branch_gain",
    ),
    "pattern_atlas.models.branch_models": ("pattern_atlas.models.recognition._run_two_copy_em",),
}


def forbidden_dependencies(module: str, source: str):
    tree = ast.parse(source)
    package = module.rpartition(".")[0]
    local_names = set()
    lower_layer = module.startswith(("pattern_atlas.models.", "pattern_atlas.builders.",
                                     "pattern_atlas.adapters."))
    for node in ast.walk(tree):
        if not isinstance(node, (ast.Import, ast.ImportFrom)):
            continue
        prefix = ""
        if isinstance(node, ast.ImportFrom):
            prefix = resolve_name("." * node.level + (node.module or ""), package) + "."
        for item in node.names:
            full = prefix + item.name
            root = full.split(".")[0]
            if root == "audits" or (root in UPSTREAM and module != ADAPTER):
                yield full
            if root == "pattern_atlas":
                if lower_layer and (full == "pattern_atlas.research" or full.startswith("pattern_atlas.research.")):
                    yield full
                local_names.add(item.asname or item.name.split(".")[0])
                if any(x.startswith("_") and not x.endswith("__") for x in full.split(".")):
                    yield full

    for node in ast.walk(tree):
        if isinstance(node, ast.Attribute) and node.attr.startswith("_") and not node.attr.endswith("__"):
            owner = node.value
            while isinstance(owner, ast.Attribute):
                owner = owner.value
            if isinstance(owner, ast.Name) and owner.id in local_names:
                yield ast.unparse(node)
        if module != ADAPTER and isinstance(node, ast.Call):
            name = getattr(node.func, "attr", None) or getattr(node.func, "id", None)
            if name in {"open", "read_text", "read_bytes", "load", "loadtxt", "read_csv", "read_table"}:
                for child in ast.walk(node):
                    if isinstance(child, ast.Constant) and child.value in RAW_INPUTS:
                        yield child.value


class ArchitectureTests(unittest.TestCase):
    def test_audits_and_production_modules(self):
        for folder in (ROOT / "pattern_atlas", ROOT / "audits"):
            for path in sorted(folder.rglob("*.py")):
                module = ".".join(path.relative_to(ROOT).with_suffix("").parts)
                with self.subTest(module=module):
                    found = Counter(forbidden_dependencies(module, path.read_text(encoding="utf-8")))
                    self.assertFalse(found - Counter(CHECKPOINT.get(module, ())))

    def test_forbidden_dependencies_include_aliases_and_relative_imports(self):
        src = """
import audits.evolution as ev
from . import biographies
from adaptive_kinship.packed import load_packed_panel
from pattern_atlas.models import hierarchy as h
from pattern_atlas.models.evolution import _step as go
h._helper()
(panel_dir / 'panel.tsv').open()
np.load(panel_dir / 'panel.npz')
open(release / 'merged.jsonl')
(store / 'manifest.json').read_bytes()
"""
        self.assertCountEqual(forbidden_dependencies("audits.check", src), [
            "audits.evolution", "audits.biographies", "adaptive_kinship.packed.load_packed_panel",
            "pattern_atlas.models.evolution._step", "h._helper", "panel.tsv", "panel.npz", "merged.jsonl",
        ])

    def test_models_cannot_import_the_study_layer(self):
        src = "from ..research.inputs import load_catalog\nfrom .correlations import CorrStats"
        self.assertEqual(list(forbidden_dependencies("pattern_atlas.models.example", src)),
                         ["pattern_atlas.research.inputs.load_catalog"])
