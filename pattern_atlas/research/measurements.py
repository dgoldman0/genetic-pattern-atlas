"""Read named member observations from an already fitted evolution model."""
import numpy as np

from ..models.recognition import masked_carrier_posterior


def member_flags(st, names, rows):
    """Return measured, original positive and direct rare-call flags in named column order."""
    index = {p.pattern_id: p for p in st.patterns}
    ix = np.ix_(rows, [index[name].idx for name in names])
    measured, flags = st.o_mat[ix], st.direct_mat[ix]
    minor = np.zeros_like(flags, dtype=bool)
    for j, name in enumerate(names):
        if index[name].tier == "rare_pair":
            minor[:, j] = (st.two_copy_specs[name]["draws"][rows] == 1).sum(axis=1) >= 2
    if not np.array_equal(measured & ((st.p_mat[ix] >= .80) | minor), flags):
        raise ValueError("Mismatch in original evidence flags")
    return measured, flags, minor


def measure_members(st, names, rows):
    """Compare complementary marker blocks with the frozen full-marker model.

    Use catalog families for the first block. Retain fitted chains for each
    requested local combination when constructing the evolution state.
    """
    index = {p.pattern_id:p for p in st.patterns}
    columns = [index[k].idx for k in names]
    split = np.empty((len(rows), len(names)), np.float32)
    fraction = np.empty_like(split)
    measured, flags, observed_minor = member_flags(st, names, rows)
    description = {}
    ix = np.ix_(rows, columns)
    full = np.where(measured, st.p_mat[ix], np.nan)
    for j, name in enumerate(names):
        p = index[name]
        spec = st.two_copy_specs[name]
        original, _, n = masked_carrier_posterior(spec, rows)
        np.testing.assert_allclose(original, full[:, j], rtol=1e-6, atol=1e-7, equal_nan=True)
        split[:, j], fraction[:, j], _ = masked_carrier_posterior(spec, rows, st.is_cat[rows])
        if p.n_markers != n:
            raise ValueError("Mismatch in recorded marker count")
        description[name] = dict(chrom=int(p.chrom), tier=p.tier, start=int(p.start_bp),
                                 end=int(p.end_bp), markers=n)
    return description, (split, fraction), (full, st.cf_mat[ix]), flags, observed_minor


def discovery_and_replication(data):
    """One catalog representative per family followed by the separate fit families."""
    from ..builders.partition import representative_rows

    cohort = data.cohort
    cat = [cohort.index_by_person[r[5]] for r in representative_rows(data.plan["roles"]["catalog"])]
    rows = np.array(cat + cohort.fit_only.tolist())
    if len({cohort.members[i].family for i in rows}) != len(rows):
        raise ValueError("Repeated family in association comparison")
    return rows


def measure_states(data, rows, windows, block, minimum):
    """Match complete local definitions to single draws on a specified marker block."""
    from ..adapters.discovery import unpack_dosage
    from ..models.constellations import agreement
    from ..models.short_ld import single_draws

    panel_rows = data.cohort.panel_rows[rows]
    measured = []
    for window in windows:
        if [data.positions[col] for col in window["cols"]] != window["positions"]:
            raise ValueError("Marker coordinates disagree with the frozen definition")
        cols = np.asarray(window["cols"][block], np.int64)
        state = np.asarray(window["first_allele"][block], np.int8)
        draws = single_draws(unpack_dosage(data.packed, panel_rows, cols))
        measured.append(agreement(draws, state, minimum))
    return np.column_stack(measured)
