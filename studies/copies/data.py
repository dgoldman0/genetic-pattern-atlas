"""Read the original nominated loci and component-disjoint reference and candidate pools."""
import json
import multiprocessing as mp

import numpy as np

from study_io import verify_sources, checked, digest, load_pins, require, rows
from score import FREQ_MODEL, load_tv_map, prepare, reference_counts, unpack_dosage

DATA = {}


def initialize(plan_path, panel):
    plan = json.loads(checked(plan_path.read_bytes(), verify_sources()))
    pins = load_pins()
    for name in ('panel.tsv', 'markers.snp', 'panel.npz'):
        pin = pins['merged_45panel/' + name]
        path = panel / name
        require(path.stat().st_size == int(pin['bytes']) and digest(path) == pin['sha256'], name)
    ids = [r['genetic_id'] for r in rows((panel / 'panel.tsv').read_bytes())]
    with np.load(panel / 'panel.npz') as z:
        require(z['genetic_id'].tolist() == ids, 'Roster order')
        require(str(z['snp_sha256']) == pins['merged_45panel/markers.snp']['sha256'], 'Marker order')
        packed = z['packed_mat']
    packed.setflags(write=False)
    DATA.update(packed=packed, tv=load_tv_map(panel / 'markers.snp'), pools=plan['pools'])
    tasks = []
    for name in ('parent_withheld', 'clique_carriers'):
        group = plan['tracks'][name]
        labels = sorted({r['component'] for r in group})
        for case in group:
            pool = plan['pools'][case['cohort']]
            used = [case['target'], *case['contributors']]
            if case['withheld_parent']:
                used.append(case['withheld_parent'])
            for role in ('ref', 'reserve', 'search'):
                used.extend(pool[role + '_ids'])
            require(len(used) == len(set(used)), 'Overlapping roles')
            tasks.append((name, case, labels.index(case['component'])))
    return tasks


def cases(fn, plan, panel, workers):
    tasks = initialize(plan, panel)
    with mp.get_context('fork').Pool(workers) as pool:
        return [row for batch in pool.map(fn, tasks, chunksize=1) for row in batch]


def region(case, offset=0, width=16):
    pool = DATA['pools'][case['cohort']]
    cm, idx = DATA['tv'][case['chrom']]
    start = float(case['start_cm']) + offset
    lo, hi = np.searchsorted(cm, [start, start+width])
    cols = idx[lo:hi]
    ref = unpack_dosage(DATA['packed'], np.array(pool['ref_rows']), cols)
    counts = reference_counts(ref)
    freq = prepare(counts, mode='integrated', model=FREQ_MODEL)
    use = freq.eligible & (freq.common | (counts.minor_profiles >= 2))
    block = np.floor(cm[lo:hi][use] - start).astype(int)
    params = (block, width, freq.mean[use], freq.variance[use], ~freq.common[use])
    def fetch(which):
        return unpack_dosage(DATA['packed'], np.array(which), cols[use])
    return (fetch(case['contributor_rows']), fetch([case['target_row']])[0],
            fetch(pool['search_rows']), fetch(pool['reserve_rows']), params)


def metadata(task):
    track, case, component = task
    return dict(track=track, case=case['case'], group=component,
                outside=int(case['cohort'] != 'carpathian_migration'),
                star=int(case['contrib_density'] < 0.5), unlinked=int(case['prior_edges'] == 0))
