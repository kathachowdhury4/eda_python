import unittest,itertools
from eda.upgrade066.compiler import compile_project
from eda.upgrade066.netlist import order,packed_evaluate,scalar_evaluate
class WiderProofTests(unittest.TestCase):
    def test_uploaded_full_adder(self):
        r=compile_project('@hardware\ndef adder(a:UInt[8],b:UInt[8])->UInt[9]:\n return a+b',require_proof=True)
        self.assertEqual(r['gate_proof']['checked'],65536);self.assertEqual(r['gate_proof']['failed'],0)
        self.assertEqual(r['gate_proof']['eda_scalar_crosschecks'],0) # outside original D05 bound
    def test_division_signed(self):
        for t in ('UInt','SInt'):
            for w in (2,3,4):
                src=f'@hardware\ndef divide(a:{t}[{w}],b:{t}[{w}])->{t}[{w}]:\n return a/b'
                r=compile_project(src,require_proof=True)
                self.assertEqual(r['gate_proof']['checked'],1<<(2*w))
    def test_packed_scalar_order(self):
        r=compile_project('@hardware\ndef trial(a:UInt[4],b:UInt[4])->UInt[4]:\n return a/b',require_proof=True)
        n=r['gate_proof']['netlist'];seq=order(n);packed=packed_evaluate(n,seq)
        for i,row in enumerate(itertools.product((0,1),repeat=8)):
            actual=scalar_evaluate(n,dict(zip(n['inputs'],row)),seq)
            self.assertEqual(actual,{k:(v>>i)&1 for k,v in packed.items()})
if __name__=='__main__':unittest.main()
