import collections,tempfile,time,unittest,os
from pathlib import Path
@unittest.skipUnless(os.environ.get("EDA_PRIOR_EVIDENCE"),"checkpoint 013 evidence required")
class ParallelChunk(unittest.TestCase):
    def test_real_worker_commit(self):
        from campaign022 import reserve,execute
        from campaign017 import commit,read_commit
        fid="D04-F06";seen=set();pending=collections.deque([201,202,203]);jobs,dups=reserve(fid,pending,seen,3)
        self.assertEqual(len(jobs),3);self.assertFalse(dups)
        got,rows=execute((fid,jobs,time.monotonic()+30));self.assertEqual(got,fid);self.assertTrue(all(x["passed"] for x in rows))
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp);commit(fid,p,0,rows,{},set(),set());h=set();slots=set();read_commit(p/"00000",fid,h,slots)
            self.assertEqual(len(h),3);self.assertEqual(slots,{201,202,203})
    def test_duplicate_and_deadline(self):
        from campaign022 import reserve,execute
        from eda.family_grid import configuration
        fid="D04-F06";h=configuration(fid,201)["input_hash"];pending=collections.deque([201,202,202])
        jobs,d=reserve(fid,pending,{h},5)
        self.assertEqual(d,[201,202]);self.assertEqual(len(jobs),1)
        self.assertEqual(execute((fid,jobs,time.monotonic()-1)),(fid,[]))
