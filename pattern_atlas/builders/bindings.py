"""Verify fresh allele profiles and recover marker grids in the two original stores."""
from __future__ import annotations

from collections import Counter
from dataclasses import replace
from hashlib import sha256

import numpy as np

from ..adapters.discovery import unpack_dosage
from ..models.short_ld import MAX_REF_FREQ, MIN_REF_COVER, MIN_REF_FREQ, single_draws


def sequence_key(seq):
    return sha256(np.round(seq, 10).astype("<f8").tobytes()).hexdigest()


def profile_key(arrays):
    """Hash the complete payload, including the grid and the matched frequency vector."""
    digest = sha256(b"atlas-profile-v1")
    for key, value in sorted(arrays.items()):
        data = np.asarray(value, dtype="<i8" if key == "cols" else "<f8")
        digest.update(f"{key}:{data.shape}:".encode())
        digest.update(data.tobytes())
    return digest.hexdigest()


def reference_grid(raw, cols):
    """Same single-draw reference convention in first fits and historical replays."""
    calls = single_draws(raw)
    n = (calls >= 0).sum(axis=0)
    p = ((calls == 1).sum(axis=0) + 0.5) / (n + 1.)
    keep = (n / max(1, len(calls)) >= MIN_REF_COVER) & (p >= MIN_REF_FREQ) & (p <= MAX_REF_FREQ)
    return cols[keep], p[keep]


def verify_profiles(store, groups, packed, tv, ref_rows):
    """Check complete profile keys and reconstruct every fitted short-template grid."""
    for vertex in store.vertices.values():
        payload = store.profiles[vertex.profile_digest]
        store.check_profile_columns(vertex, payload["cols"])
        if profile_key(payload) != vertex.profile_digest:
            raise ValueError(f"Wrong profile key at {vertex.vertex_id}")
    checked = 0
    for chrom, windows in groups.items():
        cm, cols = tv[chrom]
        for (start, end), templates in windows.items():
            window = cols[np.searchsorted(cm, start):np.searchsorted(cm, end)]
            grid, freq = reference_grid(unpack_dosage(packed, ref_rows, window), window)
            for vertex in templates:
                payload = store.profiles[vertex.profile_digest]
                if (not np.array_equal(grid, payload["cols"]) or
                        not np.array_equal(freq, payload["p_ref"]) or payload["seq"].shape != grid.shape):
                    raise ValueError(f"Wrong marker grid or frequencies at {vertex.vertex_id}")
                checked += 1
    return {"checked": checked, "wrong_grid": 0, "profiles": len(store.profiles)}


def rebind(store, groups, packed, tv, ref_rows):
    """Keep the biological pattern IDs. Resolve shared sequence keys at their recorded precision."""
    counts = Counter()
    owners = Counter(v.profile_digest for v in store.vertices.values() if v.builder == "short_ld")
    counts["shared_keys"] = sum(n > 1 for n in owners.values())
    payloads = {}
    for v in store.vertices.values():
        if v.builder == "short_ld":
            continue
        old = store.profiles[v.profile_digest]
        store.check_profile_columns(v, old["cols"])
        if sequence_key(old["p2_h1"]) != v.profile_digest:
            raise ValueError("Long profile sequence mismatch")
        payloads[v.profile_digest] = old
    for c, by_window in groups.items():
        cm, cols = tv[c]
        for (start, end), group in by_window.items():
            window = cols[np.searchsorted(cm, start):np.searchsorted(cm, end)]
            grid, freq = reference_grid(unpack_dosage(packed, ref_rows, window), window)
            changed = False
            for i, v in enumerate(group):
                store.check_profile_columns(v, grid)
                old_key = v.profile_digest
                old = store.profiles[old_key]
                seq = old["seq"]
                if seq.shape != grid.shape or sequence_key(seq) != old_key:
                    raise ValueError(f"Sequence mismatch at {v.vertex_id}")
                same_grid = np.array_equal(old["cols"], grid)
                if same_grid and not np.array_equal(old["p_ref"], freq):
                    raise ValueError(f"Reference frequency mismatch at {v.vertex_id}")
                if not same_grid:
                    if owners[old_key] < 2:
                        raise ValueError(f"Unexplained grid mismatch at {v.vertex_id}")
                    counts["wrong_grid"] += 1
                    changed = True
                if owners[old_key] > 1:
                    seq = np.round(seq, 10)
                    counts["shared_sequences"] += 1
                data = {"cols": grid, "p_ref": freq, "seq": seq}
                key = profile_key(data)
                payloads[key] = data
                replacement = replace(v, profile_digest=key)
                store.vertices[v.vertex_id] = group[i] = replacement
                counts["checked"] += 1
            counts["wrong_grid_windows"] += int(changed)
    store.profiles = payloads
    return dict(counts)
