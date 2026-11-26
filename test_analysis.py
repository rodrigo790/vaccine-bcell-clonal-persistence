import unittest
import pandas as pd
from analysis import cell_assignments


class AssignmentTest(unittest.TestCase):
    def test_ambiguous_and_duplicate(self):
        d = pd.DataFrame(
            dict(
                barcode=["x", "x", "y", "y"],
                raw_clonotype_id=["a", "b", "c", "c"],
                chain="IGH",
                is_cell=True,
                productive=True,
                high_confidence=True,
            )
        )
        self.assertEqual(cell_assignments(d).tolist(), ["c"])
