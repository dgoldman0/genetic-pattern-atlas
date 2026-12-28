"""Family input rules, independent of the frozen prediction experiment."""
import unittest

from independence import Registry
from panel import bind


class IndependenceTests(unittest.TestCase):
    def setUp(self):
        self.names = ("child", "parent", "one", "two", "third", "other", "kept", "held", "partner")
        self.ids = {name: "master-" + name for name in self.names}
        self.registry = Registry(self.ids, frozenset(("held", "partner")), frozenset(("retired",)))
        family = list(self.ids.items())[:4]
        self.plan = dict(cases=[dict(ids=family, cohort="A", family=0, group=0)],
                         excluded=[master for name, master in family])
        self.roster = [dict(genetic_id=u, master_id=v, role="PRIMARY",
                            owning_panel="B" if u == "partner" else "A")
                       for u, v in self.ids.items()]

    def test_common_neighbor_cannot_collect_two_votes(self):
        sources = [("held", self.ids["held"]), ("partner", self.ids["partner"])]
        self.assertEqual(self.registry.independent(sources), set())
        self.assertEqual(self.registry.independent(sources + [("third", self.ids["third"])]),
                         {self.ids["third"]})
        self.assertEqual(self.registry.independent(sources[:1]), set())

    def test_repeated_paths_and_retired_assay(self):
        rep = ("kept", self.ids["kept"])
        self.assertEqual(self.registry.independent([rep, rep, ("retired", "another")]), {rep[1]})
        self.assertEqual(self.registry.independent([("retired", "another")]), set())

    def test_unknown_or_conflicting_identity_stops_use(self):
        for pair in (("unknown", "new"), ("child", self.ids["parent"])):
            with self.assertRaisesRegex(ValueError, "Unresolved"):
                self.registry.independent([pair])

    def test_every_role_requires_an_eligible_distinct_person(self):
        for i in range(4):
            for u in ("held", "partner", "retired", self.names[(i+1) % 4]):
                bad = dict(self.plan["cases"][0], ids=self.plan["cases"][0]["ids"].copy())
                bad["ids"][i] = (u, self.ids.get(u, "old"))
                with self.assertRaisesRegex(ValueError, "Family"):
                    self.registry.screen(dict(self.plan, cases=[bad]), self.roster)

    def test_reference_exclusions_apply_across_cohorts(self):
        screened = self.registry.screen(self.plan, self.roster)
        original, old, _ = bind(self.plan, self.roster)
        cases, pools, _ = bind(screened, self.roster)
        self.assertEqual(cases, original)
        self.assertEqual(old["A"], [4, 5, 6, 7])
        self.assertEqual(old["B"], [8])
        self.assertEqual(pools["A"], [4, 5, 6])
        self.assertEqual(pools["B"], [])
        self.assertEqual(len(self.plan["excluded"]), 4)


if __name__ == "__main__":
    unittest.main()
