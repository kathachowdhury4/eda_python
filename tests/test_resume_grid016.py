"""Campaign integrity: negative duplicate/identity/grade cases and actual solve."""
import gzip,json,os,unittest
from unittest.mock import patch
from eda.family_grid import configuration,validate
@unittest.skipUnless(os.environ.get("EDA_PRIOR_EVIDENCE"),"requires prior checkpoint evidence")
class ResumeGrid016Test(unittest.TestCase):
    def setUp(self):
        from resume_grid016 import audit
        self.audit=audit;self.fid='D10-F01';self.slot=201
        self.row=validate(self.fid,self.slot)
        self.assertTrue(self.row['passed'])
    def pack(self,*rows):
        return gzip.compress(('\n'.join(map(json.dumps,rows))+'\n').encode())
    def test_actual_reference(self):
        result,_=self.audit(self.fid,self.pack(self.row),set(),set())
        self.assertEqual(result['passed'],1)
    def test_prior_slot_rejected(self):
        with self.assertRaises(ValueError):self.audit(self.fid,self.pack(self.row),set(),{self.slot})
    def test_duplicate_hash_rejected(self):
        with self.assertRaises(ValueError):self.audit(self.fid,self.pack(self.row),{self.row['input_hash']},set())
    def test_forged_hash_rejected(self):
        with self.assertRaises(ValueError):self.audit(self.fid,self.pack(dict(self.row,input_hash='wrong')),set(),set())
    def test_low_grade_rejected(self):
        with self.assertRaises(ValueError):self.audit(self.fid,self.pack(dict(self.row,grade=79)),set(),set())
    def test_failure_not_counted(self):
        counts,_=self.audit(self.fid,self.pack(dict(self.row,passed=False)),set(),set())
        self.assertEqual(counts,{'checked':1,'failed':1})
