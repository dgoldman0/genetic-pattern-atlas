"""Check the empirical census schedule and its separation of evidence sources."""
from collections import Counter
from hashlib import sha256
from importlib.util import find_spec
from itertools import combinations
import json
from pathlib import Path
import unittest

from pattern_atlas.research import lives


class CensusTests(unittest.TestCase):
    def test_comparison_separates_unsupported_and_measured_pairs(self):
        from audits.verify_pattern_lives import compare_support
        members = {k: dict(tier="rare_pair" if k != "a" else "local_combination") for k in "abc"}
        entries = [dict(id=n, scope=scope, members=list(members))
                   for n, scope in enumerate(("Global", "Global", "WestEurasia"))]
        measured = [[(0, 1), (1, 2)]] * 2
        raw = dict(tested=[[(0, 1)]] * 2, passed=[[], []])
        adjusted = dict(tested=measured, passed=measured)
        by_run = {(mode, 0): {e["id"]: row for e in entries}
                  for mode, row in (("raw", raw), ("adjusted", adjusted))}
        self.assertEqual(compare_support(entries, members, by_run),
                         {"below/recurred": [0, 2, 0], "unsupported/recurred": [0, 0, 2]})

    def test_saved_biographies_and_joint_counts(self):
        root = Path(__file__).resolve().parents[1] / "audits"
        summary = json.loads((root / "pattern_lives.json").read_bytes())
        page = (root / "pattern_lives.html").read_text()
        marker = '<script id="evidence" type="application/json">'
        self.assertEqual(page.count(marker), 1)
        raw = page.split(marker)[1].split("</script>", 1)[0]
        self.assertEqual(sha256(raw.encode()).hexdigest(), summary["biographies_sha256"])
        data = json.loads(raw)
        entries = data["lives"]
        self.assertEqual(len({e["id"] for e in entries}), 28)
        self.assertEqual(len(data["members"]), 132)
        for mode in lives.MODES:
            seen = {}
            for entry in entries:
                search = entry["search"][mode]
                self.assertEqual(search["repeat"], len(search["repeated"]))
                for pair, rows in zip(search["repeated"], search["families_by_link"], strict=True):
                    key = (entry["scope"], *(entry["members"][i] for i in pair))
                    passing = [r for r, links in zip(rows, search["passed"], strict=True) if pair in links]
                    self.assertGreaterEqual(len(passing), 2)
                    self.assertEqual(seen.setdefault(key, passing), passing)
            counts = Counter(min(2, sum(row[1] > 0 for row in rows)) for rows in seen.values())
            check = summary["pair_counts"]["modes"][mode]["distinct"]
            self.assertEqual([len(seen), counts[0], counts[1], counts[2]],
                             [check[k] for k in ("n", "none", "once", "several")])
            if mode == "adjusted":
                self.assertEqual(sum(e["search"][mode]["repeat"] > 0 for e in entries), 25)
                by_kind = Counter()
                for (_, a, b), rows in seen.items():
                    rare = sum(data["members"][m]["tier"] == "rare_pair" for m in (a, b))
                    by_kind[rare, sum(row[1] > 0 for row in rows) >= 2] += 1
                self.assertEqual(by_kind, {(0, True): 44, (0, False): 1,
                                           (2, True): 3, (2, False): 509})
                self.assertEqual(sum(e["search"][mode]["supported_events"] for e in entries), 0)

    def test_every_member_has_equal_panel_exposure(self):
        self.assertEqual(lives.panels(12), [tuple(range(12))])
        subsets = lives.panels(16)
        self.assertEqual(len(set(subsets)),4)
        self.assertTrue(all(len(p)==12 for p in subsets))
        self.assertTrue(all(sum(i in p for p in subsets)==3 for i in range(16)))
        with self.assertRaises(ValueError):
            lives.panels(13)

    def test_recurrence_keeps_gaps(self):
        group = [[(0,1),(0,2)],[],[(0,1)],[(0,3)],[]]
        self.assertEqual(lives.repeated(group), [(0,1)])
        record = lives.active_membership([dict(active=list(a)) for a in ((0,1),(),(0,1),(0,2))])
        self.assertEqual(record["always"], [])
        self.assertEqual(record["changes"], [None,None,dict(kept=[0],entered=[2],left=[1])])


@unittest.skipUnless(find_spec("numpy"), "Numerical models")
class MeasurementTests(unittest.TestCase):
    def test_pair_counts_keep_families_sites_and_observed_calls_distinct(self):
        import numpy as np
        from pattern_atlas.models.observations import pair_counts
        observed = np.array([[1, 1, 1], [1, 1, 0], [1, 1, 1], [0, 1, 1]], bool)
        flags = np.array([[1, 1, 0], [1, 1, 0], [0, 1, 1], [0, 1, 1]], bool)
        minor = flags.copy()
        minor[1, 0] = minor[2, 2] = False
        sites = np.array(["A", "A", "B", "C"])
        self.assertEqual(pair_counts(observed, flags, minor, sites),
                         [[3, 2, 1, 1], [2, 0, 0, 0], [3, 2, 1, 2]])
        with self.assertRaises(ValueError):
            pair_counts(flags, observed, minor, sites)

    def test_no_opposite_marker_leakage(self):
        import numpy as np
        from pattern_atlas.models.recognition import masked_carrier_posterior
        from pattern_atlas.models.recognition import ChainModel, TwoCopyModel
        model = TwoCopyModel(np.array([[.1,.2,.3],[.8,.9,.7]]),np.array([.8,.2]))
        chain = ChainModel((model,model),(np.array([[.8,.2],[.2,.8]]),),(.1,))
        x = np.array([[0,0,0],[1,1,1],[1,1,1],[0,0,0]],dtype=np.int8)
        mask = np.array([True,True,False,False])
        for spec in (dict(kind="binary", chain=chain, target_states=(1,1), part_draws=[x.copy(),x.copy()]),
                     dict(kind="two_copy", model=model, state_idx=1, draws=x.copy())):
            rows = np.arange(4)
            p, f, n = masked_carrier_posterior(spec,rows,mask)
            np.testing.assert_array_equal(f,np.ones(4))
            self.assertGreater(p[1],p[0])
            self.assertGreater(p[2],p[3])
            blocks = spec["part_draws"] if "chain" in spec else [spec["draws"]]
            pos = 0
            for b in blocks:
                outside = mask[:,None] != (np.arange(pos,pos+3)<n//2)
                b[outside] = -1
                pos += 3
            np.testing.assert_array_equal(p,masked_carrier_posterior(spec,rows,mask)[0])
            blocks[0][0] = -1
            self.assertTrue(np.isnan(masked_carrier_posterior(spec,rows,mask)[0][0]))

    def test_network_and_unsupported_period(self):
        from audits.pattern_lives import network
        from pattern_atlas.history import Catalog
        from pattern_atlas.components import CatalogMember
        import numpy as np
        rng = np.random.default_rng(330)
        names = [str(i) for i in range(12)]
        catalog = Catalog("0"*64,{m: CatalogMember(i+1,(m,)) for i,m in enumerate(names)})
        blocks = []
        for t in range(5):
            x = rng.normal(size=(400 if t!=2 else 40,12))
            x[:,1:4] = x[:,:1]
            blocks.append((x[:250],x[250:]))
        outcome = network(blocks, 4.772168, catalog,names)
        self.assertEqual(outcome["tested"][2],[])
        self.assertIsNone(outcome["panels"][0]["checks"][2]["choice"])
        self.assertEqual(lives.repeated(outcome["passed"]), list(combinations(range(4),2)))
        self.assertEqual(lives.describe(outcome)["repeat"],6)
        self.assertEqual(len(outcome["events"]),2)

    def test_fixed_counts_and_empty_active_period(self):
        import numpy as np
        from audits.pattern_lives import describe_life
        ids = ["a","b","c"]
        entry = dict(members=ids, history=[dict(active=a) for a in [[0], [0,1], [], [], []]])
        x = np.array([[1,1,0],[1,1,0],[0,1,1]],bool)
        h = np.array([0,1,2])
        r = describe_life(entry,ids,x,x,np.ones_like(x),h,np.tile(h,(20,1)),np.arange(3),
                          np.array(["A","B","B"]),np.array(["X","X","X"]),[x]*16)
        self.assertEqual([a["hits"] for a in r],[1,1,1,0,0])
        self.assertEqual([a["active_hits"] for a in r],[None,1,None,None,None])
        self.assertEqual(r[3]["countries"],[])
