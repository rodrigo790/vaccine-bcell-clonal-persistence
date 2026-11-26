import unittest
from longitudinal import group_key


class GroupScopeTest(unittest.TestCase):
    def test_distinct_donors_and_identical_observations(self):
        sample = ("test-v", "test-j", "test-string")
        self.assertEqual(group_key("A", *sample), group_key("A", *sample))
        self.assertNotEqual(group_key("A", *sample), group_key("B", *sample))
