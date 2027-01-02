"""Display names for branched family definitions on a fixed marker catalogue."""
import unittest

from pattern_atlas.cores import branch_family_names


class FamilyNamesTests(unittest.TestCase):
    def test_full_identifiers_and_repeated_observations(self):
        key = "br_66002b236f45fdd15809"
        self.assertEqual(branch_family_names([(1, key), (1, key)]), {key: "1-66002b23"})
        self.assertEqual(branch_family_names([]), {})

    def test_extend_only_ambiguous_names_on_each_chromosome(self):
        keys = ["br_01234567" + tail for tail in
                ("a10000000000", "a20000000000", "b00000000000", "a30000000000")]
        rows = list(zip((1, 1, 1, 10), keys))
        expected = dict(zip(keys, ("1-01234567a1", "1-01234567a2", "1-01234567b", "10-01234567")))
        self.assertEqual(branch_family_names(rows), expected)
        self.assertEqual(branch_family_names(reversed(rows)), expected)

    def test_distinct_last_digit(self):
        prefix = "f" * 19
        rows = [(22, "br_" + prefix + digit) for digit in "0e"]
        self.assertEqual(branch_family_names(rows), {key: "22-" + key[3:] for _, key in rows})

    def test_reject_invalid_or_inconsistent_records(self):
        key = "br_" + "a" * 20
        for rows in ([(0, key)], [(23, key)], [(True, key)], [(1, key), (2, key)],
                     [(1, "1-66002b23")], [(1, "br_66002b23")], [(1, "br_" + "z" * 20)]):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                branch_family_names(rows)
