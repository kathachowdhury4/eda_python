import unittest
from eda.upgrade039 import kernels as k,registry as r,unified as u
class Upgrade039(unittest.TestCase):
    def test_reset_scan(self):
        params=dict(width=4,initial=7,inputs=[3,4,15,2,3],enables=[True,True,False,True,True],resets=[False,True,False,False,False])
        self.assertTrue(r.certify('D05-F15',params,k.rtl(**params)))
    def test_region_union(self):
        p=dict(rows=5,cols=5,regions=[[0,0,2,3],[1,2,3,2]])
        self.assertTrue(r.certify('D08-F15',p,k.reconfig(**p)))
    def test_sequence_pair(self):
        p=dict(sizes={'a':[2,3],'b':[1,1],'c':[2,2]},positive_seq=['b','a','c'],negative_seq=['c','a','b'])
        self.assertTrue(r.certify('D09-F02',p,k.seqpair(**p)))
    def test_dag_cycle(self):
        with self.assertRaises(Exception):k.schedule([dict(id='a',deps=['b'],cycles=1),dict(id='b',deps=['a'],cycles=1)])
    def test_catalog(self):self.assertEqual(len(u.catalog()),400)
if __name__=='__main__':unittest.main()
