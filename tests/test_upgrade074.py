import unittest,math,tempfile
from pathlib import Path
import numpy as np
from eda.upgrade074.network import multiport,metrics,mixed_mode,renormalize,cascade,deembed,from_abcd,to_abcd
from eda.upgrade074.touchstone import parse,export
from eda.workflow031 import run,verify
from eda.errors import ValidationError

def array(r):return np.array(r['s_real'])+1j*np.array(r['s_imag'])
class MultiportTests(unittest.TestCase):
    def test_series(self):
        p={'ports':[{'node':'a','reference_ohm':50.},{'node':'b','reference_ohm':75.}],'elements':[{'name':'r','kind':'R','a':'a','b':'b','value':20.}],'frequencies_hz':[1e6]}
        S=array(multiport(p)['rows'][0]);ref=np.array([[(75+20-50)/145,2*math.sqrt(50*75)/145],[2*math.sqrt(50*75)/145,(50+20-75)/145]])
        np.testing.assert_allclose(S,ref,atol=1e-12)
    def test_line(self):
        p={'ports':[{'node':'a','reference_ohm':50.},{'node':'b','reference_ohm':50.}],'elements':[{'name':'line','kind':'TL','a':'a','b':'b','impedance_ohm':50.,'length_m':.15,'velocity_m_s':2e8,'attenuation_np_m':.3}],'frequencies_hz':[1e8,2e8,3e8]}
        r=multiport(p)
        for row in r['rows']:
            f=row['frequency_hz'];a=np.exp(-.15*(.3+2j*np.pi*f/2e8));np.testing.assert_allclose(array(row),[[0,a],[a,0]],atol=1e-12)
    def test_deembed(self):
        z=50.;L=np.array([[1,13+2j],[0,1]]);R=np.array([[1,0],[.002j,1]]);D=np.array([[1,25.],[0,1]],complex)
        l,r,d,m=[from_abcd(x,z) for x in (L,R,D,L@D@R)]
        np.testing.assert_allclose(deembed(m,l,r,z),d,atol=1e-12);np.testing.assert_allclose(cascade([l,d,r],z),m,atol=1e-12)
        np.testing.assert_allclose(to_abcd(d,z),D,atol=1e-12)
    def test_renorm(self):
        Z=np.array([[65,12],[12,70]],complex)
        S=(Z-50*np.eye(2))@np.linalg.inv(Z+50*np.eye(2))
        S2=renormalize(S,[50.,50.],[75.,75.]);ref=(Z-75*np.eye(2))@np.linalg.inv(Z+75*np.eye(2))
        np.testing.assert_allclose(S2,ref,atol=1e-12)
    def test_touchstone_orientation(self):
        S=np.array([[.1,.2,.3],[.4,.5,.6],[.7,.8,.9]],complex)
        row={'frequency_hz':1e9,'s_real':S.real.tolist(),'s_imag':S.imag.tolist()}
        text=export([row],50.);self.assertEqual(float(text.splitlines()[1].split()[3]),.2)
        r=parse(text,3);np.testing.assert_allclose(array(r['rows'][0]),S)
        x=parse('# GHz S MA R 50\n1 0 0 0.5 90 0.2 0 0 0\n',2)
        np.testing.assert_allclose(array(x['rows'][0]),[[0,.2],[.5j,0]],atol=1e-12)
    def test_mixed(self):
        S=np.zeros((4,4),complex);S[2,0]=S[0,2]=S[3,1]=S[1,3]=.8
        M,names,diag=mixed_mode(S,[50]*4,[[0,1],[2,3]])
        np.testing.assert_allclose(M,S,atol=1e-12);self.assertTrue(diag['passive'])
    def test_workflow(self):
        p={'ports':[{'node':'a','reference_ohm':50.},{'node':'b','reference_ohm':50.}],'elements':[{'name':'r','kind':'R','a':'a','b':'b','value':20.}],'frequencies_hz':[1e6,2e6]}
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp)/'network';r=run({'kind':'multiport_rf_network','project':{'mode':'network','parameters':{'network':p,'mixed_mode_pairs':[]}}},d)
            self.assertTrue(verify(d)['verified']);self.assertEqual(r['result']['passive_rows'],2);self.assertTrue((d/'network.s2p').exists())
if __name__=='__main__':unittest.main()
