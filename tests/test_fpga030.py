import unittest,itertools,tempfile,json,hashlib
from pathlib import Path
from eda.fpga_dft030 import map_luts,scan_insert,execute
from eda.spec import ValidationError
N=dict(inputs=['a','b','c','d','e'],gates=[dict(id='n',op='NAND',args=['a','b','c','d','e']),dict(id='y',op='XOR',args=['n','a','b','c'])],outputs=['y'])
def v(enable,d,s,reset=False):return dict(scan_enable=enable,functional_d=dict(zip(['a','b','c'],d)),scan_in=s,reset=reset)
S=dict(flops=['a','b','c'],chains=1,vectors=[v(False,[1,0,1],[0]),v(True,[0,0,0],[0]),v(True,[0,0,0],[1]),v(False,[0,1,1],[0]),v(True,[0,0,0],[1],True)])
class FPGA(unittest.TestCase):
 def test_mapping_truth_and_variants(self):
    for k in (2,3,6):
      r=map_luts(N,k);self.assertEqual(r['verified_vectors'],32);self.assertLessEqual(max(len(l['inputs']) for l in r['luts']),k)
      for bits in itertools.product((0,1),repeat=5):
        a=dict(zip(N['inputs'],bits));d=dict(a)
        for l in r['luts']:d[l['id']]=(l['init']>>sum(d[i]<<j for j,i in enumerate(l['inputs'])))&1
        self.assertEqual(d['y'],(int(not all(bits))+sum(bits[:3]))%2)
    with self.assertRaises(ValidationError):map_luts(N,1)
 def test_scan_mux_and_export(self):
    r=scan_insert(S);self.assertEqual([list(x['state'].values()) for x in r['trace']],[[1,0,1],[0,1,0],[1,0,1],[0,1,1],[0,0,0]])
    self.assertEqual(r['wiring']['b']['scan_d'],'a')
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'out';execute(dict(netlist=N,k=3,scan=S),d)
      for f,h in json.loads((d/'manifest.json').read_text()).items():self.assertEqual(hashlib.sha256((d/f).read_bytes()).hexdigest(),h)
