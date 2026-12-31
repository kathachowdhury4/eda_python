import unittest,copy
from eda.upgrade067.routed_compiler import execute,independently_extract
from eda.upgrade066.compiler import compile_project
from eda.errors import ValidationError
class GridRoutingTests(unittest.TestCase):
    NET={'inputs':['a','b'],'gates':[{'id':'y','op':'AND','args':['a','b']}],'outputs':['y']}
    def test_route_and_extract(self):
        r=execute(self.NET)
        self.assertTrue(r['verification']['lvs']['equivalent'])
        self.assertTrue(r['verification']['erc']['passes'])
        self.assertEqual(r['verification']['grid_drc']['status'],'PASS')
        self.assertEqual(r['metrics']['nets'],3)
    def test_corrupt_route(self):
        r=execute(self.NET);bad=copy.deepcopy(r['routing'])
        bad['nets'][0]['edges']=[]
        with self.assertRaises(ValidationError):independently_extract(r['project'],bad)
    def test_compiler_route(self):
        src='@hardware\ndef and_gate(a:UInt[1],b:UInt[1])->UInt[1]:\n return a&b'
        r=compile_project(src,require_proof=True,route_grid=True)
        self.assertEqual(r['grid_routing']['status'],'PASS')
        self.assertEqual(r['qualification']['physical_signoff'],'NOT_RUN')
if __name__=='__main__':unittest.main()
