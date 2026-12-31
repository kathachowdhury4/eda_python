"""Restart planning and durable replay evidence guard."""
import gzip,json,tempfile,unittest
from pathlib import Path
from eda.upgrade087.replay import store
from eda.upgrade090.replay import jobs_for,seal
class Resume090(unittest.TestCase):
    def test_resume_skip_and_prior_binding(self):
        f='D01-F01';v={f:36};counts={f:3};prior={f:bytearray(10001)};prior[f][1]=1
        planned={f:bytearray(prior[f])};planned[f][2]=1
        jobs=jobs_for(v,counts,planned,'root',block=2500,prior_masks=prior)
        self.assertTrue(jobs);self.assertTrue(all(x[4][1] and not x[4][2] for x in jobs))
        planned[f][3]=1;self.assertEqual(jobs_for(v,counts,planned,'root',prior_masks=prior),[])
    def test_seal_reject_prior_overlap(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);root=p/'replay';f=root/'D01-F01';f.mkdir(parents=True)
            row={'slot':2,'id':'test','grade':100.,'status':'passed','digest_match':True}
            store(f,[row]);m={'D01-F01':bytearray(10001)};m['D01-F01'][1]=1
            prior={'counts':{'passed':1},'attempted':1,'passed':1,'minimum_grade':100.,'digest_mismatches':0}
            r=seal(root,m,prior,p/'delta.gz',p/'summary.json',{'D01-F01':2})
            self.assertEqual(r['passed'],1);self.assertEqual(r['cumulative_passed'],2)
            with gzip.open(p/'delta.gz','rt') as s:self.assertEqual(json.loads(s.readline())['slot'],2)
            with self.assertRaises(Exception):seal(root,m,prior,p/'duplicate.gz',p/'bad.json',{'D01-F01':2})
if __name__=='__main__':unittest.main()
