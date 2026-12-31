import unittest,tempfile,pathlib,json,hashlib,itertools
from eda.upgrade066.compiler import compile_project,export_project,check_manifest,DEFAULT_SOURCE
from eda.errors import ValidationError,UnsupportedError
from eda.upgrade066.gate_lowering import verify,lower
from eda.pycx.unified import compile_source
class Compiler66(unittest.TestCase):
    def test_adder(self):
        r=compile_project(DEFAULT_SOURCE,require_proof=True)
        self.assertEqual(r['gate_proof']['checked'],256);self.assertEqual(r['gate_proof']['failed'],0)
        self.assertEqual(r['qualification']['rtl_simulation'],'NOT_RUN')
        self.assertIn('module adder',r['rtl'])
    def test_signed_arithmetic(self):
        for op in ('+','-','*','&','|','^'):
            with self.subTest(op=op):
                source=f'@hardware\ndef arithmetic(a:SInt[3],b:SInt[3])->SInt[5]:\n return a {op} b'
                r=compile_project(source,require_proof=True);self.assertEqual(r['gate_proof']['checked'],64)
    def test_mixed_width_and_conversion(self):
        for output in ('SInt','UInt'):
            for typ in ('SInt','UInt'):
                r=compile_project(f'@hardware\ndef conversion(a:SInt[3],b:{typ}[2])->{output}[6]:\n return (a+b) ^ b',require_proof=True)
                self.assertEqual(r['gate_proof']['checked'],32)
    def test_signed_conversion(self):
        for out in ('UInt','SInt'):
            r=compile_project(f'@hardware\ndef converter(a:SInt[4])->{out}[8]:\n return a',require_proof=True)
            self.assertEqual(r['gate_proof']['checked'],16)
    def test_counter(self):
        code='@sequential\ndef counter(enable:UInt[1])->UInt[3]:\n return state+enable'
        r=compile_project(code,require_proof=True);self.assertEqual(r['gate_proof']['checked'],32)
    def test_fsm(self):
        code='@fsm\ndef walker(advance:UInt[1])->UInt[2]:\n return state+1 if advance else state'
        self.assertEqual(compile_project(code,require_proof=True)['gate_proof']['checked'],16)
    def test_multireg(self):
        code='@multisequential\ndef dual(en:UInt[1])->Registers[2,2]:\n return (state0+en,state1+(1 if state0==3 and en else 0))'
        # Python logical AND deliberately unsupported, use nested selection.
        with self.assertRaises(ValidationError):compile_project(code)
        code=code.replace('state0==3 and en','state0==3').replace('state1+(1 if state0==3 else 0)','state1+((1 if state0==3 else 0) if en else 0)')
        r=compile_project(code,require_proof=True);self.assertEqual(r['gate_proof']['checked'],64)
    def test_division(self):
        src='@hardware\ndef divide(a:UInt[3],b:UInt[3])->UInt[3]:\n return a/b'
        self.assertEqual(compile_project(src,require_proof=True)['gate_proof']['checked'],64)
    def test_proof_budget(self):
        src='@hardware\ndef wide(a:UInt[16],b:UInt[16])->UInt[17]:\n return a+b'
        self.assertEqual(compile_project(src)['gate_proof']['status'],'NOT_RUN')
    def test_cpp(self):
        r=compile_project('uint8_t add8(uint8_t a, uint8_t b) { return a + b; }',language='cpp')
        self.assertIn('assign result = a + b',r['rtl']);self.assertEqual(r['gate_proof']['status'],'PASS');self.assertEqual(r['gate_proof']['checked'],65536)
    def test_manifest_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest=pathlib.Path(tmp)/'project';export_project(DEFAULT_SOURCE,dest,require_proof=True)
            self.assertTrue(all(check_manifest(dest).values()))
            (dest/'design.sv').write_text('tampered')
            self.assertFalse(check_manifest(dest)['design.sv'])
            with self.assertRaises(FileExistsError):export_project(DEFAULT_SOURCE,dest)
    def test_rejected(self):
        for src in ('', 'x'*32769,'@hardware\ndef wire(a:UInt[1])->UInt[1]:\n return a','@hardware\ndef malicious(a:UInt[1])->UInt[1]:\n return open("sample")'):
            with self.assertRaises(ValidationError):compile_project(src)
    def test_reproducibility(self):
        self.assertEqual(compile_project(DEFAULT_SOURCE),compile_project(DEFAULT_SOURCE))
    def test_web(self):
        from fastapi.testclient import TestClient
        from eda.web import create_app
        with tempfile.TemporaryDirectory() as tmp:
            app=create_app(str(pathlib.Path(tmp)/'eda.sqlite'));client=TestClient(app)
            self.assertEqual(client.get('/compiler').status_code,200)
            self.assertEqual(client.post('/api/compiler/compile',json={'source':DEFAULT_SOURCE}).status_code,403)
            res=client.post('/api/compiler/compile',json={'source':DEFAULT_SOURCE,'require_proof':True},headers={'X-EDA-Token':app.state.local_token})
            self.assertEqual(res.status_code,200);self.assertEqual(res.json()['gate_proof']['checked'],256)
            res=client.post('/compiler',data={'source':DEFAULT_SOURCE,'token':app.state.local_token,'require_proof':'yes'})
            self.assertEqual(res.status_code,200);self.assertIn('SystemVerilog',res.text)
if __name__=='__main__':unittest.main()
