"""Research-layer builders for manifest-pinned external supplements (`supplement_schema: 1`)."""
from __future__ import annotations

from hashlib import sha256
import json
from pathlib import Path
from typing import Any

from ..format import content_id
from ..supplements import SUPPLEMENT_SCHEMA_VERSION, write_supplement


def build_archaic_supplement(
    archaic_json_path: Path,
    out_path: Path,
    *,
    tier: str = "tier12_epo_e71",
    gene_annotations: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Export verified `audits/archaic.json` results into a generic manifest-pinned supplement.

    Keeps archaic-specific translation strictly inside `pattern_atlas.research` so core
    `pattern_atlas.supplements` and `pattern_atlas.cli` remain completely study-agnostic.
    """
    raw = archaic_json_path.read_bytes()
    report_sha = sha256(raw).hexdigest()
    data = json.loads(raw.decode("utf-8"))
    store_manifest = data["pins"]["store_manifest"]
    a1 = data["module_a1"][tier]
    a2 = data["module_a2"][tier]["all_22_autosomes"]

    annotations: list[dict[str, Any]] = []

    # 1. Archaic-derived and mixed-composite rare clusters (m >= 3)
    for rec in a1["rare_clusters_3131"]["archaic_and_mixed_clusters_m3"]:
        cid = rec["cluster_id"]
        annotations.append({
            "annotation_id": content_id("ann", ["archaic", tier, "rare_cluster", cid]),
            "target_kind": "rare_cluster",
            "target_id": cid,
            "chrom": int(rec["chrom"]),
            "start_bp": int(rec["start_bp"]),
            "end_bp": int(rec["end_bp"]),
            "category": rec["pattern_class"],
            "summary": {
                "tier": tier,
                "n_markers": int(rec["n_markers"]),
                "n_polarized": int(rec["n_polarized"]),
                "n_arch_derived_low_ssa": int(rec["n_arch_derived_low_ssa"]),
                "n_ancestral": int(rec["n_ancestral"]),
                "n_modern_derived": int(rec["n_modern_derived"]),
                "forced_any_primary": bool(rec["forced_any_primary"]),
                "best_primary_name": rec["best_primary_name"],
                "in_s73_tier1": bool(rec["in_s73_tier1"]),
                "tier_a_archaic_overlap": list(rec.get("tier_a_archaic_overlap", [])),
                "tier_a_balancing_overlap": list(rec.get("tier_a_balancing_overlap", [])),
            },
        })

    # 2. Admitted mini-Y cores & regional extensions with archaic/forced annotations
    for rec in a1["mini_y_and_extensions"]["archaic_or_forced_hits"]:
        if rec["definition_set"] != "admitted_core":
            continue
        cid = rec["id"]
        annotations.append({
            "annotation_id": content_id("ann", ["archaic", tier, "mini_y_core", cid]),
            "target_kind": "mini_y_core",
            "target_id": cid,
            "chrom": int(rec["chrom"]),
            "start_bp": int(rec["bp_start"]),
            "end_bp": int(rec["bp_end"]),
            "category": rec["pattern_class"],
            "summary": {
                "tier": tier,
                "study91_class": rec["study91_class"],
                "peak_region": rec["peak_region"],
                "n_arch_derived_low_ssa": int(rec["n_arch_derived_low_ssa"]),
                "n_polarized": int(rec["n_polarized"]),
                "n_ancestral": int(rec["n_ancestral"]),
                "forced_any_primary": bool(rec["forced_any_primary"]),
                "best_primary_name": rec["best_primary_name"],
            },
        })

    # 3. Top archaic/composite unmasked local_combinations
    for rec in a1["local_combinations"]["top25_archaic_or_composite"]:
        lcid = rec["id"]
        annotations.append({
            "annotation_id": content_id("ann", ["archaic", tier, "vertex", lcid]),
            "target_kind": "vertex",
            "target_id": lcid,
            "chrom": int(rec["chrom"]),
            "start_bp": int(rec["start_bp"]),
            "end_bp": int(rec["end_bp"]),
            "category": rec["pattern_class"],
            "summary": {
                "tier": tier,
                "n_markers": int(rec["n_markers"]),
                "n_arch_derived_low_ssa": int(rec["n_arch_derived_low_ssa"]),
                "n_polarized": int(rec["n_polarized"]),
                "forced_any_primary": bool(rec["forced_any_primary"]),
                "best_primary_name": rec["best_primary_name"],
                "tier_a_archaic_overlap": list(rec.get("tier_a_archaic_overlap", [])),
            },
        })

    # 4. Companion replicating archaic-guided haplotypes (MAF 0.5%-50%)
    companion_patterns: list[dict[str, Any]] = []
    for rec in a2["replicated_clusters"]:
        lc = rec["lineage_counts"]
        if lc["den"] > lc["nean"] and lc["den"] >= 1:
            cat_label = "archaic_companion_denisovan"
        elif lc["nean"] > lc["den"] and lc["nean"] >= 1:
            cat_label = "archaic_companion_neanderthal"
        else:
            cat_label = "archaic_companion_shared"
        pid = content_id("arch", [tier, int(rec["chrom"]), int(rec["start_bp"]), int(rec["end_bp"])])
        metrics: dict[str, Any] = {
            "n_markers": int(rec["n_markers"]),
            "span_bp": int(rec["span_bp"]),
            "span_cm": rec["span_cm"],
            "med_ref_maf": rec["med_ref_maf"],
            "max_ref_maf": rec["max_ref_maf"],
            "maf_band": rec["maf_band"],
            "pc10_nonssa_r": rec["pc10_nonssa_r"],
            "fit_pc10_r": rec["fit_pc10_r"],
            "lineage_counts": dict(lc),
            "forced_nean": bool(rec["forced_nean"]),
            "forced_den": bool(rec["forced_den"]),
            "bin_arch_tv_500kb": int(rec["bin_arch_tv_500kb"]),
            "elevated_bait_gt_p90": bool(rec["elevated_bait_gt_p90"]),
            "n_conf_held_carriers": int(rec["n_conf_held_carriers"]),
            "peak_region_held": rec["peak_region_held"],
            "earliest_held_carrier": rec["earliest_held_carrier"],
            "tier_a_archaic_overlap": list(rec.get("tier_a_archaic_overlap", [])),
            "tier_a_balancing_overlap": list(rec.get("tier_a_balancing_overlap", [])),
        }
        locus_key = f"chr{rec['chrom']}:{rec['start_bp']}-{rec['end_bp']}"
        if gene_annotations and locus_key in gene_annotations:
            metrics["gene_annotation"] = gene_annotations[locus_key]
        companion_patterns.append({
            "pattern_id": pid,
            "chrom": int(rec["chrom"]),
            "start_bp": int(rec["start_bp"]),
            "end_bp": int(rec["end_bp"]),
            "category": cat_label,
            "novel_vs_catalog": bool(rec["novel_vs_atlas"]),
            "metrics": metrics,
        })

    payload = {
        "supplement_schema": SUPPLEMENT_SCHEMA_VERSION,
        "name": f"archaic-outgroup-{tier}",
        "description": "Read-only archaic hominin and ancestral outgroup annotations plus companion replicating haplotypes.",
        "store_manifest": store_manifest,
        "source_report": archaic_json_path.name,
        "source_report_sha256": report_sha,
        "metadata": {
            "polarization_tier": tier,
            "design_sha256": data["design_sha256"],
            "epo_tar_sha256": data.get("tier2_epo_e71", {}).get("epo_tar_sha256"),
        },
        "annotations": annotations,
        "companion_patterns": companion_patterns,
    }
    digest = write_supplement(out_path, payload)
    return {
        "out_path": str(out_path),
        "supplement_sha256": digest,
        "n_annotations": len(annotations),
        "n_companion_patterns": len(companion_patterns),
        "n_companion_novel": sum(1 for r in companion_patterns if r["novel_vs_catalog"]),
    }
