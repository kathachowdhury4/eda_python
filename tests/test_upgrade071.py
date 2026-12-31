import tempfile, unittest, json
from pathlib import Path
import numpy as np
from eda.upgrade071.capacitance import extract,FACES,EPS0
from eda.upgrade071.geometry import plate_stack,compile_geometry
from eda.upgrade071.reference import stack_reference,grade
from eda.upgrade071.coupling import stamp_capacitors
from eda.workflow031 import run,verify
from eda.errors import ValidationError
class CapacitanceTests(unittest.TestCase):
    def stack(self):
        return dict(shape=[5,6,11],spacing=[1e-6,2e-6,1e-6],layers=[[5,2.],[6,4.]],electrodes=[[0,1],[5,2],[10,3]])
    def test_stack(self):
        p=self.stack();spec=plate_stack(**p);lab,er=compile_geometry(spec)
        r=extract(lab,er,spec['spacing_m'],1,voltages_v={'1':0.,'2':1.,'3':-.5})
        self.assertGreater(grade(r,stack_reference(**p))['minimum_grade'],99.99)
        self.assertLess(r['stored_energy_relative_error'],1e-10)
        self.assertLess(r['reciprocity_error'],1e-10)
        caps,error=stamp_capacitors(r,{'1':'0','2':'a','3':'b'})
        self.assertEqual(len(caps),2);self.assertLess(error,1e-9)
    def test_shorts_rejected(self):
        lab=np.zeros((5,5,5),int);lab[0]=1;lab[1]=2
        with self.assertRaises(ValidationError):extract(lab,np.ones(lab.shape),[1e-6]*3,1)
    def test_ground_wall_contact(self):
        lab=np.zeros((5,5,5),int);lab[1,1,1]=1;lab[4,3,3]=2
        b={f:'ground' for f in FACES}
        with self.assertRaises(ValidationError):extract(lab,np.ones(lab.shape),[1e-6]*3,1,boundary=b)
    def test_fringe_reciprocity(self):
        lab=np.zeros((15,15,15),int);lab[1:14,1:14,1]=1;lab[4:7,5:10,5]=2;lab[8:11,5:10,5]=3
        r=extract(lab,np.ones(lab.shape)*3,[1e-6]*3,1,boundary={f:'ground' for f in FACES})
        C=np.array(r['maxwell_matrix_f']);self.assertLess(C[1,2],0);self.assertAlmostEqual(C[1,1]/C[2,2],1.,places=7)
        self.assertGreater(r['smallest_reduced_eigenvalue_f'],0.)
    def test_workflow(self):
        p=self.stack()
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'cap';r=run({'kind':'capacitance_extraction_3d','project':{'mode':'plate_stack','parameters':p}},out)
            self.assertTrue(verify(out)['verified']);self.assertTrue((out/'viewer.html').exists());self.assertGreater(r['result']['reference']['minimum_grade'],95)
    def test_coupled_circuit(self):
        p=self.stack();geom=plate_stack(**p)
        circuit={'elements':[dict(name='Va',kind='V',a='src',b='0',value=0.,ac_magnitude=1.),dict(name='Ra',kind='R',a='src',b='a',value=100.),dict(name='Rb',kind='R',a='b',b='0',value=100.)],'devices':[]}
        project={'geometry':geom,'circuit':circuit,'electrode_node_map':{'1':'0','2':'a','3':'b'},'analyses':[{'name':'ac','kind':'ac','parameters':{'frequencies_hz':[1e9,1e12]}}]}
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'coupled';r=run({'kind':'coupled_capacitance_circuit','project':project},out)
            self.assertTrue(verify(out)['verified']);self.assertEqual(r['result']['extracted_capacitors'],2)
            C=stack_reference(**p)[1][1:,1:];G=np.eye(2)/100
            rows=json.loads((out/'circuit_results.json').read_text())['ac']['rows']
            for row in rows:
                a=np.linalg.solve(G+2j*np.pi*row['frequency_hz']*C,[.01,0.])
                for v,k in zip(a,['a','b']):
                    got=row['node_voltages'][k];self.assertAlmostEqual(v,complex(got['real_v'],got['imag_v']),places=10)
if __name__=='__main__':unittest.main()
