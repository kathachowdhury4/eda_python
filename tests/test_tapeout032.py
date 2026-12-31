import unittest,tempfile,copy
from pathlib import Path
from eda.tapeout032 import release,eco,read_rectangles
from eda.workflow031 import verify
from eda.spec import ValidationError
S=dict(pdk=dict(name='synthetic',version='v1',layers={'1':dict(min_width_nm=10,min_spacing_nm=10)}),geometry=[dict(id='a',layer=1,rect_nm=[0,0,100,20]),dict(id='b',layer=1,rect_nm=[100,0,200,20]),dict(id='c',layer=1,rect_nm=[0,40,200,60])],terminals=[dict(name='A',layer=1,xy_nm=[0,10]),dict(name='B',layer=1,xy_nm=[200,10]),dict(name='C',layer=1,xy_nm=[0,50]),dict(name='D',layer=1,xy_nm=[200,50])],schematic=[dict(name='top',terminals=['A','B']),dict(name='bottom',terminals=['C','D'])],revision=1)
class Tapeout(unittest.TestCase):
 def test_generic_release_and_eco(self):
    with tempfile.TemporaryDirectory() as t:
      d=Path(t);a=release(S,d/'v1');self.assertFalse(a['qualification_issued']);self.assertTrue(a['lvs']['equivalent']);self.assertTrue(verify(d/'v1')['verified']);self.assertEqual(read_rectangles((d/'v1/layout.gds').read_bytes())[1]['rect_nm'],[100,0,200,20])
      b=eco(S,dict(base_revision=1,rectangles={'b':[95,0,210,20]}),d/'v2');self.assertEqual(b['revision'],2);self.assertNotEqual(a['design_sha256'],b['design_sha256']);self.assertEqual(a['pdk_sha256'],b['pdk_sha256']);self.assertTrue(verify(d/'v2')['verified'])
      for i,r in enumerate(([110,0,210,20],[100,0,210,45],[100,0,210,5])):
       with self.assertRaises(ValidationError):eco(S,dict(base_revision=1,rectangles={'b':r}),d/f'bad{i}')
       self.assertFalse((d/f'bad{i}').exists())
