import unittest,tempfile,copy
from pathlib import Path
from eda.brd_schematic031 import compile_design,execute,revise
from eda.workflow031 import verify
from eda.spec import ValidationError
S=dict(library=[dict(part='R',revision=1,pins=['a','b'],footprint='R0402')],instances=[dict(path='block/R1',part='R',revision=1),dict(path='block/R2',part='R',revision=1)],connections=[dict(name='n1',terminals=['block/R1:a','block/R2:a']),dict(name='n2',terminals=['block/R1:b','block/R2:b'])])
class Schematic(unittest.TestCase):
 def test_connectivity_revision_and_bom(self):
    r=compile_design(S);self.assertEqual(r['bom'][0]['quantity'],2);self.assertEqual(r['cross_probe']['block/R2:b'],'n2')
    c=copy.deepcopy(S['connections']);c[0]['terminals'][1]='block/R2:b';c[1]['terminals'][1]='block/R2:a';n=revise(S,dict(connections=c));self.assertNotEqual(compile_design(n)['design_sha256'],r['design_sha256']);self.assertEqual(compile_design(S),r)
    c[1]['terminals'][1]='block/R2:b'
    with self.assertRaises(ValidationError):revise(S,dict(connections=c))
    with tempfile.TemporaryDirectory() as t:
      d=Path(t)/'out';execute(S,d);self.assertTrue(verify(d)['verified'])
