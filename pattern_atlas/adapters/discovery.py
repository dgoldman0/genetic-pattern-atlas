"""Read-only boundary between the pattern builders and the three Discovery packages."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from typing import Any, Iterable, NamedTuple

import numpy as np
from adaptive_kinship import baselines
from adaptive_kinship.packed import load_packed_panel, load_tv_map, unpack_dosage
from adaptive_kinship.panels import digest as file_sha256, read as read_tsv
from genetic_kinship.reconstruction import FrequencyModel, haplotype, prepare
from genetic_kinship.reference import reference_counts
from genetic_network.chronology import date_intervals
from genetic_network.intervals import IntervalRelease, MarkerAxis, Measurement, review_class
from genetic_network.model import Link, Span
from genetic_network.reconsider import pair as canonical_pair

from ..format import REVIEW_ORDER, REVIEW_RANK
from ..models.markers import MASKED_BP, in_masked_region


class ReferenceStatistics(NamedTuple):
    """Keep smoothed observed frequencies separate from the integrated model estimates."""

    eligible: np.ndarray
    mean: np.ndarray
    variance: np.ndarray
    rare: np.ndarray
    smoothed: np.ndarray


def reference_statistics(
    ref_dos: np.ndarray,
    error: float = 0.005,
    drift: float = 0.015,
) -> ReferenceStatistics:
    """Apply the atlas marker eligibility rule to the integrated reference model."""
    counts = reference_counts(ref_dos)
    model = FrequencyModel(error=error, reference_error=error, drift=drift)
    ref = prepare(counts, mode="integrated", model=model)
    eligible = ref.eligible & (ref.common | (counts.minor_profiles >= 2))
    return ReferenceStatistics(eligible, ref.mean, ref.variance, ~ref.common, counts.smoothed)


def estimate_reference_frequencies(
    ref_dos: np.ndarray,
    error: float = 0.005,
    drift: float = 0.015,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return eligibility and the integrated model estimates."""
    stats = reference_statistics(ref_dos, error, drift)
    return stats.eligible, stats.mean, stats.variance, stats.rare


MARKER_MAP = "grch37_1240k_std"

CATALOG_REVIEW_PRESETS: dict[str, tuple[str, ...]] = {
    "strict": ("none",),
    "clean_pass": ("none", "pass"),
    "clean": ("none", "pass", "lineage_unknown", "damage_unknown"),
    "catalog": ("none", "pass", "lineage_unknown", "damage_unknown", "provisional_pass"),
    "catalog_with_udg_damage": REVIEW_ORDER,
}


def catalog_review_policy(name: str) -> str:
    """Accept the historical spelling while giving new builds a descriptive policy name."""
    return "catalog_with_udg_damage" if name == "catalog_v2" else name


BENIGN_UDG_WARNING_REVIEWS: frozenset[str] = frozenset({
    "warning",
    "archive warning",
    "Pass, archive warning",
    "mt_unknown,warning",
})

_UDG_DAMAGE_FLAG_RE = re.compile(r"^damage\.(ds\.half|ss\.USER)=(0?\.\d+)$")


def is_benign_udg_damage_flags(flags: Iterable[str], *, min_rate: float = 0.01) -> bool:
    """Return True iff flags are non-empty and every flag is a passing UDG terminal-damage note."""
    seen = False
    for raw in flags:
        m = _UDG_DAMAGE_FLAG_RE.match(str(raw).strip())
        if m is None or float(m.group(2)) < min_rate:
            return False
        seen = True
    return seen


def _udg_recorded_damage_ids(source: IntervalRelease) -> frozenset[str]:
    """Identify people whose checksummed lineage flags record only benign UDG terminal damage."""
    raw = source.registry.read_file("context/merged/lineages.jsonl")
    flags_by_person: dict[str, set[str]] = defaultdict(set)
    for line in raw.splitlines():
        if not line:
            continue
        row = json.loads(line)
        if row.get("kind") != "observation":
            continue
        pid = str(row["person"])
        for fl in row.get("flags", ()):
            flags_by_person[pid].add(str(fl))
    return frozenset(
        pid
        for pid, fls in flags_by_person.items()
        if is_benign_udg_damage_flags(fls)
    )


def classify_review(review: str, *, udg_damage_only: bool = False) -> str:
    """Classify a source review string, exposing PROVISIONAL_PASS and verified UDG damage notes."""
    cls = review_class(review)
    if cls == "other":
        if review == "PROVISIONAL_PASS":
            return "provisional_pass"
        if udg_damage_only and review in BENIGN_UDG_WARNING_REVIEWS:
            return "damage_recorded"
    return cls


def reviewed_burials(source: IntervalRelease) -> dict[str, tuple[int, int]]:
    """Verify the collection-bound calendar and return its explicit burial corrections."""
    raw = source.registry.read_file("context/merged/date_overrides.tsv")
    rows = list(csv.DictReader(raw.decode("utf-8").splitlines(), delimiter="\t"))
    if not rows or any(row["kind"] != "burial" for row in rows):
        raise ValueError("Expected reviewed burial ranges")
    bounds = date_intervals(source.panel.people, {}, rows, source.registry.release, "burial")
    return {row["person"]: bounds[row["person"]] for row in rows}


def read_intervals(release_dir: Path, expected_collection: str | None) -> IntervalRelease:
    """Bind the build to the historical graph and its separate review inventory."""
    collection = expected_collection
    if collection is None:
        collection = file_sha256(release_dir / "checksums.tsv")
    source = IntervalRelease(release_dir, collection=collection)
    if source.panel.build != "GRCh37":
        raise ValueError(f"Expected GRCh37 build, got {source.panel.build}")
    return source


def load_screened_release(
    release_dir: Path,
    roster_path: Path,
    expected_collection: str | None = None,
) -> dict[str, Any]:
    """Keep the original primary, unflagged roster and regional-only nominations."""
    source = read_intervals(release_dir, expected_collection)
    roster = read_tsv(roster_path)
    index, _ = source.screen(roster, reviews=("none",))
    if any(row["map_id"] != MARKER_MAP for row in source.regional_records):
        raise ValueError("Regional candidates must use the atlas marker map")
    # The complete graph constrains splits. Only screened endpoints can
    # contribute observations or nominate cores in the partitioner.
    return {
        "collection": source.registry.collection,
        "release": source.registry.release,
        "panel": source.panel,
        "roster": roster,
        "index": index,
        "relationships": source.relationships,
        "regional_records": list(source.regional(index, map_id=MARKER_MAP)),
        "links": [(link.a, link.b) for link in source.panel.links],
    }


def load_panel_marker_axes(
    panel_dir: Path,
    map_id: str = MARKER_MAP,
    build: str = "GRCh37",
) -> dict[int, tuple[MarkerAxis, np.ndarray, np.ndarray]]:
    """Load per-chromosome transversion bp/cM axes from a verified panel directory."""
    return load_marker_axes(Path(panel_dir) / "markers.snp", map_id=map_id, build=build)


def load_marker_axes(
    markers_path: Path,
    map_id: str = MARKER_MAP,
    build: str = "GRCh37",
) -> dict[int, tuple[MarkerAxis, np.ndarray, np.ndarray]]:
    """Build per-chromosome physical-bp MarkerAxis aligned with transversion panel exclusions."""
    by_chrom: dict[int, list[tuple[int, float, int]]] = defaultdict(list)
    with Path(markers_path).open(encoding="utf-8") as f:
        for col, line in enumerate(f):
            _, c, g, bp, a, b = line.split()
            if not c.isdigit() or not 1 <= int(c) <= 22:
                continue
            chrom, pos = int(c), int(bp)
            if in_masked_region(chrom, pos, pos):
                continue
            if "".join(sorted((a, b))) not in ("AC", "AT", "CG", "GT"):
                continue
            cm = float(g) * 100.0
            if not math.isfinite(cm) or pos < 1:
                raise ValueError("Invalid marker coordinate")
            by_chrom[chrom].append((pos, cm, col))
    axes: dict[int, tuple[MarkerAxis, np.ndarray, np.ndarray]] = {}
    for chrom, items in by_chrom.items():
        items.sort()
        axis = MarkerAxis(build, map_id, chrom, tuple(pos for pos, _, _ in items))
        cm_arr = np.array([cm for _, cm, _ in items], dtype=np.float64)
        col_arr = np.array([col for _, _, col in items], dtype=np.int64)
        axes[chrom] = (axis, cm_arr, col_arr)
    return axes


def project_measurement_bp(
    measurement: Measurement,
    axes: dict[int, tuple[MarkerAxis, np.ndarray, np.ndarray]],
) -> tuple[float, float, int, str] | None:
    """Project an alternate-map Measurement onto target-map cM via inclusive GRCh37 bp bounds."""
    chrom = int(measurement.link.span.chrom)
    if chrom not in axes:
        return None
    axis, cm_arr, col_arr = axes[chrom]
    sl = axis.within(measurement)
    n_markers = sl.stop - sl.start
    if n_markers < 2:
        return None
    sub_cm = cm_arr[sl]
    s_cm = round(float(sub_cm.min()), 6)
    e_cm = round(float(sub_cm.max()), 6)
    if e_cm <= s_cm:
        return None
    digest = sha256(col_arr[sl].astype("<i8").tobytes()).hexdigest()
    return s_cm, e_cm, int(n_markers), digest


def _iter_jewish_exploratory(
    source: IntervalRelease,
    eligible_index: dict[str, int],
    existing_keys: set[tuple[tuple[str, str], int, int, int]],
) -> tuple[list[Measurement], int]:
    """Read checksum-verified alternatives/jewish-exploratory.jsonl without duplicating measured links."""
    raw = source.registry.read_file("alternatives/jewish-exploratory.jsonl")
    lines = raw.splitlines()
    if not lines:
        return [], 0
    header = json.loads(lines[0])
    if header.get("kind") != "panel" or header.get("build") != source.panel.build:
        raise ValueError("Unexpected jewish-exploratory panel header")

    holds = source.registry.layer.holds
    valid_people = source.registry.layer.people.intersection(eligible_index)
    out: list[Measurement] = []
    skipped_dup = 0
    seen_local: set[tuple[tuple[str, str], int, int, int]] = set()
    for line in lines[1:]:
        if not line:
            continue
        row = json.loads(line)
        if row.get("kind") != "link":
            continue
        a, b = str(row["a"]), str(row["b"])
        if a not in valid_people or b not in valid_people:
            continue
        key_pair = canonical_pair(a, b)
        if key_pair in holds:
            continue
        span = Span.parse(row["span"])
        seg_key = (key_pair, int(span.chrom), int(span.start_bp), int(span.end_bp))
        if seg_key in existing_keys or seg_key in seen_local:
            skipped_dup += 1
            continue
        seen_local.add(seg_key)
        link = Link(a=a, b=b, ref=f"jewish_exploratory:{row['ref']}", span=span)
        out.append(Measurement(
            link=link,
            network="jewish_exploratory",
            map_id="grch37_jewish_imputed",
            build=source.panel.build,
            status="exploratory",
            tier=None,
            has_regional_screen=False,
        ))
    return out, skipped_dup


def load_catalog_release(
    release_dir: Path,
    roster_path: Path,
    markers_path: Path | None = None,
    expected_collection: str | None = None,
    reviews: Iterable[str] = CATALOG_REVIEW_PRESETS["catalog"],
    include_unassessed: bool = True,
    include_alternate_maps: bool = True,
    include_jewish_exploratory: bool = True,
) -> dict[str, Any]:
    """Load screened descriptive-catalog people and provenance-tagged multi-map intervals."""
    return screen_catalog_release(
        read_intervals(release_dir, expected_collection), read_tsv(roster_path), markers_path,
        reviews=reviews, include_unassessed=include_unassessed,
        include_alternate_maps=include_alternate_maps,
        include_jewish_exploratory=include_jewish_exploratory,
    )


def screen_catalog_release(
    source: IntervalRelease,
    roster: list[dict[str, str]],
    markers_path: Path | None,
    *,
    reviews: Iterable[str],
    include_unassessed: bool = True,
    include_alternate_maps: bool = True,
    include_jewish_exploratory: bool = True,
) -> dict[str, Any]:
    """Apply catalog identity and review rules to the roster bound to the packed rows."""
    review_set = frozenset(reviews)
    unknown = review_set - set(REVIEW_ORDER)
    if unknown:
        raise ValueError(f"Unknown review classes: {sorted(unknown)}")
    if not review_set:
        raise ValueError("At least one review class must be enabled")

    native_reviews = tuple(
        r for r in REVIEW_ORDER if r not in ("provisional_pass", "damage_recorded") and r in review_set
    )
    screen_reviews = native_reviews if native_reviews else ("none",)
    index, selection = source.screen(roster, reviews=screen_reviews)
    if not native_reviews:
        index = {}
    if "provisional_pass" in review_set:
        for i in selection.indices:
            row = roster[i]
            gid = row["genetic_id"]
            if row["role"] == "PRIMARY" and source.panel.people[gid]["review"] == "PROVISIONAL_PASS":
                index[gid] = i
    udg_damage_ids: frozenset[str] = frozenset()
    if "damage_recorded" in review_set:
        udg_damage_ids = _udg_recorded_damage_ids(source)
        for i in selection.indices:
            row = roster[i]
            gid = row["genetic_id"]
            if (
                row["role"] == "PRIMARY"
                and gid not in index
                and source.panel.people[gid]["review"] in BENIGN_UDG_WARNING_REVIEWS
                and gid in udg_damage_ids
            ):
                index[gid] = i

    # When a release includes the Akbari capture context tables, merge verified close-kin
    # screening pairs into the family-component graph and exclude source-flagged relatives
    # (`unrelated_set == 0`) before role assignment so close kin never split across roles.
    akbari_kin_links: list[tuple[str, str]] = []
    akbari_kin_rels: list[dict[str, str]] = []
    akbari_excluded_related = 0
    has_akbari = any("akbari" in source.panel.people[g]["source_networks"] for g in index)
    if has_akbari:
        ppl_raw = source.registry.read_file("context/akbari/people.tsv").decode("utf-8")
        ak_rel_ids = {
            r["genetic_id"]
            for r in csv.DictReader(ppl_raw.splitlines(), delimiter="\t")
            if r.get("unrelated_set") == "0"
        }
        for gid in sorted(ak_rel_ids & set(index)):
            del index[gid]
            akbari_excluded_related += 1
        sh_raw = source.registry.read_file("context/akbari/shared.tsv").decode("utf-8")
        for r in csv.DictReader(sh_raw.splitlines(), delimiter="\t"):
            a, b = r["a"], r["b"]
            akbari_kin_links.append((a, b))
            akbari_kin_rels.append({"a": a, "b": b, "relationship": "akbari_screen_kin"})

    review_by_gid = {
        gid: classify_review(
            source.panel.people[gid]["review"],
            udg_damage_only=(gid in udg_damage_ids),
        )
        for gid in index
    }
    review_counts = Counter(review_by_gid.values())

    axes = None
    if include_alternate_maps or include_jewish_exploratory:
        if markers_path is None:
            raise ValueError("markers_path is required when alternate maps or jewish_exploratory are enabled")
        axes = load_marker_axes(markers_path, map_id=MARKER_MAP, build=source.panel.build)

    catalog_intervals: list[dict[str, Any]] = []
    counts_by_layer_map: Counter[str] = Counter()
    dropped_empty_bp = 0
    skipped_dup_exploratory = 0
    extra_links: list[tuple[str, str]] = []

    # 1. Standard-map regional candidates
    for rec in source.regional(index, map_id=MARKER_MAP):
        a, b = rec["a"], rec["b"]
        p_status = str(rec.get("pair_status", "unassessed"))
        for iv in rec["intervals"]:
            catalog_intervals.append({
                "a": a,
                "b": b,
                "chrom": int(iv["chrom"]),
                "start_cm": round(float(iv["start_cm"]), 6),
                "end_cm": round(float(iv["end_cm"]), 6),
                "source_layer": "regional_candidate",
                "source_map": MARKER_MAP,
                "pair_status": p_status,
                "support": str(iv["support"]),
                "orig_start_bp": None,
                "orig_end_bp": None,
                "target_marker_digest": None,
            })
            counts_by_layer_map[f"regional_candidate:{MARKER_MAP}"] += 1

    # 2. Additional measured links (same-map + physical-bp projected alternate maps)
    existing_jewish_keys: set[tuple[tuple[str, str], int, int, int]] = set()
    for m in source.measured(index, additional_only=True):
        if m.map_id == "grch37_jewish_imputed":
            sp = m.link.span
            existing_jewish_keys.add((canonical_pair(m.link.a, m.link.b), int(sp.chrom), int(sp.start_bp), int(sp.end_bp)))
        if not include_unassessed and m.status != "retained":
            continue
        if m.map_id == MARKER_MAP:
            sp = m.span_on(MARKER_MAP)
            catalog_intervals.append({
                "a": m.link.a,
                "b": m.link.b,
                "chrom": int(sp.chrom),
                "start_cm": round(float(sp.start_cm), 6),
                "end_cm": round(float(sp.end_cm), 6),
                "source_layer": "measured_same_map",
                "source_map": MARKER_MAP,
                "pair_status": m.status,
                "support": "measured_link",
                "orig_start_bp": int(sp.start_bp),
                "orig_end_bp": int(sp.end_bp),
                "target_marker_digest": None,
            })
            counts_by_layer_map[f"measured_same_map:{MARKER_MAP}"] += 1
        elif include_alternate_maps:
            assert axes is not None
            proj = project_measurement_bp(m, axes)
            if proj is None:
                dropped_empty_bp += 1
                continue
            s_cm, e_cm, _, t_dig = proj
            sp = m.link.span
            catalog_intervals.append({
                "a": m.link.a,
                "b": m.link.b,
                "chrom": int(sp.chrom),
                "start_cm": s_cm,
                "end_cm": e_cm,
                "source_layer": "measured_alt_map_bp",
                "source_map": m.map_id,
                "pair_status": m.status,
                "support": "measured_link",
                "orig_start_bp": int(sp.start_bp),
                "orig_end_bp": int(sp.end_bp),
                "target_marker_digest": t_dig,
            })
            counts_by_layer_map[f"measured_alt_map_bp:{m.map_id}"] += 1

    # 3. Optional checksum-verified 8 cM exploratory Jewish network
    if include_jewish_exploratory:
        assert axes is not None
        exp_meas, skipped_dup_exploratory = _iter_jewish_exploratory(source, index, existing_jewish_keys)
        for m in exp_meas:
            proj = project_measurement_bp(m, axes)
            if proj is None:
                dropped_empty_bp += 1
                continue
            s_cm, e_cm, _, t_dig = proj
            sp = m.link.span
            extra_links.append((m.link.a, m.link.b))
            catalog_intervals.append({
                "a": m.link.a,
                "b": m.link.b,
                "chrom": int(sp.chrom),
                "start_cm": s_cm,
                "end_cm": e_cm,
                "source_layer": "jewish_exploratory_bp",
                "source_map": m.map_id,
                "pair_status": "exploratory",
                "support": "exploratory_8cm",
                "orig_start_bp": int(sp.start_bp),
                "orig_end_bp": int(sp.end_bp),
                "target_marker_digest": t_dig,
            })
            counts_by_layer_map[f"jewish_exploratory_bp:{m.map_id}"] += 1

    links = [(link.a, link.b) for link in source.panel.links]
    links.extend(extra_links)
    links.extend(akbari_kin_links)
    relationships = list(source.relationships) + akbari_kin_rels
    out = {
        "collection": source.registry.collection,
        "release": source.registry.release,
        "panel": source.panel,
        "roster": roster,
        "index": index,
        "review_by_gid": review_by_gid,
        "review_counts": dict(sorted(review_counts.items())),
        "relationships": relationships,
        "catalog_intervals": catalog_intervals,
        "counts_by_layer_map": dict(sorted(counts_by_layer_map.items())),
        "dropped_empty_bp_projections": dropped_empty_bp,
        "skipped_duplicate_exploratory": skipped_dup_exploratory,
        "links": links,
        "reviews": tuple(r for r in REVIEW_ORDER if r in review_set),
        "include_unassessed": include_unassessed,
        "include_alternate_maps": include_alternate_maps,
        "include_jewish_exploratory": include_jewish_exploratory,
    }
    if akbari_kin_links or akbari_excluded_related:
        out["akbari_excluded_related"] = akbari_excluded_related
        out["akbari_kin_edges"] = len(akbari_kin_links)
    return out


def toolkit_versions() -> dict[str, str]:
    """The pinned source version of Genetic Kinship predates its module version attribute."""
    import adaptive_kinship
    import genetic_kinship
    import genetic_network
    from importlib.metadata import version

    source = Path(genetic_kinship.__file__).with_name("pyproject.toml")
    if source.is_file():
        match = re.search(r'^version\s*=\s*"([^"]+)"', source.read_text(), flags=re.MULTILINE)
        if not match:
            raise ValueError("Missing Genetic Kinship source version")
        kinship = match[1]
    else:
        kinship = version("genetic-kinship")
    return {"adaptive_kinship": adaptive_kinship.__version__,
            "genetic_network": genetic_network.__version__, "genetic_kinship": kinship}


def physical_regions(markers_path: Path) -> tuple[dict[int, int], dict[int, int]]:
    """Identify distinct physical positions and sides of the two masked regions on the atlas grid."""
    positions, regions = {}, {}
    with markers_path.open(encoding="utf-8") as handle:
        for col, line in enumerate(handle):
            _, c, _, bp, a, b = line.split()
            if not c.isdigit() or not 1 <= int(c) <= 22 or "".join(sorted((a, b))) not in ("AC", "AT", "CG", "GT"):
                continue
            pos = int(bp)
            if int(c) in MASKED_BP:
                lo, hi = MASKED_BP[int(c)]
                if lo <= pos <= hi:
                    continue
                regions[col] = int(pos > hi)
            positions[col] = pos
    return positions, regions


def related_components(source: IntervalRelease, family_edges):
    """Conservative sampling groups including every recorded arm and review.

    Connect through other registry people even if they cannot contribute an
    assay. A shared component is a reason to avoid reuse, not a kinship call.
    """
    from genetic_network.pedigrees.groups import connected_components

    graph = source.panel
    edges = [(link.a, link.b) for link in graph.links]
    read = source.registry.read_file
    arms = map(json.loads, read("context/merged/pedigrees.jsonl").splitlines())
    reviews = csv.DictReader(read("context/merged/relationships.tsv").decode().splitlines(),
                             delimiter="\t")
    for records in (arms, reviews):
        for row in records:
            if row["release"] != graph.digest:
                raise ValueError("Incompatible relationship source")
            if row.get("kind", "arm") == "arm":
                edges.append((row["a"], row["b"]))
    return connected_components([*edges, *family_edges], graph.people)


def read_pedigree_network(source: IntervalRelease) -> dict[str, Any]:
    """Read checksum-verified pedigree relationships, birth bounds, and IBD segments.

    Returns canonical `master_id` edges and intervals from `context/merged/pedigrees.jsonl`,
    `context/merged/relationships.tsv`, and `source.panel.links` without altering any source.
    """

    graph = source.panel
    gid_to_mid: dict[str, str] = {}
    for gid, meta in graph.people.items():
        gid_to_mid[gid] = str(meta.get("master_id") or gid)

    def _to_mid(raw: str | None) -> str | None:
        if not raw or raw == "unknown":
            return None
        return gid_to_mid.get(raw, raw)

    directed_pc: dict[tuple[str, str], str] = {}
    undirected_pc: set[tuple[str, str]] = set()
    full_sibs: dict[tuple[str, str], str] = {}
    revise_pairs: list[tuple[str, str, str]] = []
    birth_intervals: dict[str, dict[str, Any]] = {}

    read = source.registry.read_file
    for line in read("context/merged/pedigrees.jsonl").splitlines():
        if not line:
            continue
        row = json.loads(line)
        if row["release"] != graph.digest:
            raise ValueError("Incompatible pedigree record release digest")
        kind = row.get("kind")
        if kind == "birth":
            mid = _to_mid(row.get("person"))
            if mid:
                sex = str(row.get("sex") or "?")
                prev = birth_intervals.get(mid)
                rec = {
                    "early": int(row["early"]),
                    "late": int(row["late"]),
                    "sex": sex if sex in ("M", "F") else (prev["sex"] if prev else "?"),
                }
                if prev is not None:
                    rec["early"] = min(prev["early"], rec["early"])
                    rec["late"] = max(prev["late"], rec["late"])
                birth_intervals[mid] = rec
        elif kind == "arm":
            a_raw, b_raw = row.get("a"), row.get("b")
            ma, mb = _to_mid(a_raw), _to_mid(b_raw)
            if not ma or not mb or ma == mb:
                continue
            pair_sorted = (min(ma, mb), max(ma, mb))
            ev = row.get("evidence")
            par_raw = row.get("parent")
            src = str(row.get("source") or "")
            if ev == "parent_child":
                if par_raw in (a_raw, b_raw):
                    pm = _to_mid(par_raw)
                    cm = mb if par_raw == a_raw else ma
                    assert pm is not None
                    if (cm, pm) in directed_pc:
                        raise ValueError(f"Opposite-direction parent_child conflict: {pm} <-> {cm}")
                    directed_pc.setdefault((pm, cm), f"pedigrees:{src}")
                else:
                    undirected_pc.add(pair_sorted)
            elif "full_sibling" in src or "VERIFIED_FULL_SIB" in src:
                full_sibs.setdefault(pair_sorted, f"pedigrees:{src}")

    reviews = csv.DictReader(
        read("context/merged/relationships.tsv").decode("utf-8").splitlines(),
        delimiter="\t",
    )
    for row in reviews:
        if row["release"] != graph.digest:
            raise ValueError("Incompatible relationship review release digest")
        a_raw, b_raw = row["a"], row["b"]
        ma, mb = _to_mid(a_raw), _to_mid(b_raw)
        if not ma or not mb or ma == mb:
            continue
        pair_sorted = (min(ma, mb), max(ma, mb))
        dec = row["decision"]
        rel_kind = row["relationship"]
        if dec == "revise":
            revise_pairs.append((pair_sorted[0], pair_sorted[1], rel_kind))
            continue
        if dec not in ("existing", "accept"):
            continue
        if rel_kind == "parent_child":
            par_raw = row["parent"]
            if par_raw in (a_raw, b_raw):
                pm = _to_mid(par_raw)
                cm = mb if par_raw == a_raw else ma
                assert pm is not None
                if (cm, pm) in directed_pc:
                    raise ValueError(f"Opposite-direction parent_child conflict: {pm} <-> {cm}")
                directed_pc[(pm, cm)] = f"relationships:{dec}:{row['source']}"
            else:
                undirected_pc.add(pair_sorted)
        elif rel_kind == "full_sibling":
            full_sibs[pair_sorted] = f"relationships:{dec}:{row['source']}"

    directed_undir = {(min(p, c), max(p, c)) for p, c in directed_pc}
    undirected_pc -= directed_undir

    # Verify DAG integrity (<= 2 parents per child, zero directed cycles)
    parents_of: dict[str, set[str]] = defaultdict(set)
    children_of: dict[str, set[str]] = defaultdict(set)
    for p, c in directed_pc:
        parents_of[c].add(p)
        children_of[p].add(c)
    for c, ps in parents_of.items():
        if len(ps) > 2:
            raise ValueError(f"Child {c} has >2 directed parents: {sorted(ps)}")
    vis: dict[str, int] = {}

    def _dfs(u: str) -> None:
        vis[u] = 1
        for v in sorted(children_of[u]):
            if vis.get(v) == 1:
                raise ValueError(f"Directed cycle in pedigree graph at {u} -> {v}")
            if vis.get(v, 0) == 0:
                _dfs(v)
        vis[u] = 2

    for u in sorted(children_of):
        if vis.get(u, 0) == 0:
            _dfs(u)

    ibd_segments: list[dict[str, Any]] = []
    for link in graph.links:
        ma, mb = _to_mid(link.a), _to_mid(link.b)
        if not ma or not mb or ma == mb:
            continue
        sp = link.span
        ibd_segments.append({
            "a": min(ma, mb),
            "b": max(ma, mb),
            "chrom": int(sp.chrom),
            "start_bp": int(sp.start_bp),
            "end_bp": int(sp.end_bp),
            "start_cm": float(sp.start_cm),
            "end_cm": float(sp.end_cm),
            "ref": str(link.ref),
        })

    sex_by_mid = {
        mid: rec["sex"]
        for mid, rec in birth_intervals.items()
        if rec["sex"] in ("M", "F")
    }
    return {
        "directed_pc": sorted((p, c, src) for (p, c), src in directed_pc.items()),
        "undirected_pc": sorted(undirected_pc),
        "full_sibs": sorted((a, b, src) for (a, b), src in full_sibs.items()),
        "revise_pairs": sorted(set(revise_pairs)),
        "ibd_segments": ibd_segments,
        "birth_intervals": birth_intervals,
        "sex_by_mid": sex_by_mid,
    }
