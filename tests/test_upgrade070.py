import unittest,math
from scipy.optimize import brentq
from eda.upgrade070.mna import Circuit
from eda.compact_research import MODELS
from eda.upgrade056.device import evaluate
def element(name,kind,a,b,value,**kw):return dict(name=name,kind=kind,a=a,b=b,value=value,**kw)
class NonlinearMNA(unittest.TestCase):
    def test_linear_ac(self):
        spec={'elements':[element('V','V','in','0',1.,ac_magnitude=1.),element('R','R','in','out',1000.),element('C','C','out','0',1e-9)],'devices':[]}
        r=Circuit(spec).ac([1e3,1e6])
        for row in r['rows']:
            f=row['frequency_hz'];ref=1/(1+2j*math.pi*f*1e-6);x=row['node_voltages']['out'];self.assertAlmostEqual(x['real_v'],ref.real,places=10);self.assertAlmostEqual(x['imag_v'],ref.imag,places=10)
    def test_rc_transient(self):
        s={'elements':[element('V','V','in','0',0.,waveform=[[0.,0.],[1e-9,1.]]),element('R','R','in','out',1000.),element('C','C','out','0',1e-9)],'devices':[]}
        r=Circuit(s).transient(5e-6,1e-7,rtol=2e-4)
        self.assertLess(abs(r['rows'][-1]['node_voltages_v']['out']-(1-math.exp(-5))),.001)
    def test_reduced_families_dc(self):
        for fid,m in MODELS.items():
            p=m.params(None);gate='vbe' if 'vbe' in p else 'vgs';node='vce' if 'vbe' in p else 'vds';g,v=p[gate],p[node]
            current=evaluate(fid,p,0.)['metrics']['output_current_a'];R=100.;supply=v+R*current
            s={'elements':[element('Vg','V','g','0',g,ac_magnitude=.01),element('Vd','V','s','0',supply),element('R','R','s','d',R)],'devices':[{'name':'M','family_id':fid,'terminals':['g','d','0'],'parameters':{}}]}
            c=Circuit(s);_,_,r=c.dc({'g':g,'s':supply,'d':v})
            self.assertAlmostEqual(r['node_voltages_v']['d'],v,places=7)
            a=c.ac([1e6],{'g':g,'s':supply,'d':v});self.assertLess(a['rows'][0]['relative_residual'],1e-7)
    def test_multi_device(self):
        f='D03-F10';p=MODELS[f].params(None);g=p['vgs'];v=p['vds'];i=evaluate(f,p,0.)['metrics']['output_current_a'];supply=v+2*i*100
        s={'elements':[element('Vg','V','g','0',g),element('Vd','V','s','0',supply),element('R','R','s','d',100.)],'devices':[{'name':k,'family_id':f,'terminals':['g','d','0'],'parameters':{}} for k in ('M1','M2')]}
        _,_,r=Circuit(s).dc({'g':g,'s':supply,'d':v*.98});self.assertAlmostEqual(r['node_voltages_v']['d'],v,places=7)
if __name__=='__main__':unittest.main()
