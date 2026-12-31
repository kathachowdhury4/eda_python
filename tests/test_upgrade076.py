import unittest,tempfile,json,gzip
from pathlib import Path
from eda.upgrade076.binding import resolve,execute_allocation
from eda.workflow031 import run,verify
from eda.errors import ValidationError
class RevisedBinding(unittest.TestCase):
    def test_binding(self):
        row=resolve('EDA-000681');self.assertEqual(row['binding_id'],'EDA-000681-U076')
        self.assertEqual(row['historical_profile_id'],'P05');self.assertGreater(row['grade'],95)
        r=execute_allocation('EDA-000681');self.assertGreaterEqual(r['grade'],95);self.assertFalse(r['exact_historical_original']);self.assertFalse(r['original_profile_qualified'])
    def test_previously_bound_rejected(self):
        with self.assertRaises(ValidationError):resolve('EDA-000601')
    def test_workflow(self):
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)/'binding';r=run({'kind':'revised_model_binding','project':{'allocation_id':'EDA-000681'}},d)
            self.assertTrue(verify(d)['verified']);self.assertGreater(r['result']['grade'],95)
if __name__=='__main__':unittest.main()
