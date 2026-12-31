"""Actual reference solves plus atomic evidence corruption/duplicate checks."""
import os,tempfile,unittest,pathlib
from eda.family_grid import configuration,validate
@unittest.skipUnless(os.environ.get('EDA_PRIOR_EVIDENCE'),'checkpoint 013 evidence required')
class Campaign017Tests(unittest.TestCase):
    def test_commit_and_resume(self):
        from campaign017 import commit,read_commit
        fid='D10-F01';v=validate(fid,201)
        self.assertTrue(v['passed'])
        with tempfile.TemporaryDirectory() as d:
            folder=pathlib.Path(d);commit(fid,folder,0,[v],{},set(),set())
            seen=set();slots=set();m=read_commit(folder/'00000',fid,seen,slots)
            self.assertEqual(m['counts']['passed'],1);self.assertEqual(slots,{201});self.assertEqual(seen,{v['input_hash']})
            with self.assertRaises(ValueError):read_commit(folder/'00000',fid,seen,slots)
    def test_corrupt_commit_rejected(self):
        from campaign017 import commit,read_commit
        fid='D10-F01';v=validate(fid,201)
        with tempfile.TemporaryDirectory() as d:
            folder=pathlib.Path(d);commit(fid,folder,0,[v],{},set(),set())
            p=folder/'00000'/'cases.jsonl.gz';p.write_bytes(p.read_bytes()+b'x')
            with self.assertRaises(AssertionError):read_commit(folder/'00000',fid,set(),set())
    def test_failed_case_never_passed(self):
        from campaign017 import commit,read_commit
        fid='D10-F01';v={'id':'EDA4-D10-F01-00201','passed':False,'error':'test-only rejected case'}
        with tempfile.TemporaryDirectory() as d:
            folder=pathlib.Path(d);commit(fid,folder,0,[v],{},set(),set())
            counts=read_commit(folder/'00000',fid,set(),set())['counts']
            self.assertEqual(counts,{'checked':1,'failed':1})
