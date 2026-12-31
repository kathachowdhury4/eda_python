import unittest
from eda.compact_research import MODELS,configuration
from eda.upgrade056.device import evaluate
from eda.upgrade056.reference import check,coupled_check
from eda.upgrade056.coupled import run
class Upgrade056(unittest.TestCase):
    def test_all_research_families(self):
        for f in MODELS:
            for slot in (1,4500,10000):
                with self.subTest(f=f,slot=slot):
                    p=configuration(f,slot)['parameters'];o=evaluate(f,p);c=check(f,p,o);self.assertTrue(c['passed'],c)
    def test_coupled_mos(self):
        p=dict(fid='D03-F11',parameters={'vgs':1.1},supply_v=2.,load_ohm=1000.,capacitance_f=1e-10,thermal_resistance_k_w=150.,thermal_capacitance_j_k=1e-5,ambient_k=300.,dt_s=1e-6,controls=[1.1,1.2,1.3,1.15],initial_node_v=1.,initial_temperature_k=300.)
        r=run(**p);self.assertTrue(coupled_check(p,r)['passed'])
    def test_coupled_bjt(self):
        p=dict(fid='D03-F04',parameters={'vbe':.6},supply_v=2.,load_ohm=1000.,capacitance_f=1e-10,thermal_resistance_k_w=100.,thermal_capacitance_j_k=1e-5,ambient_k=300.,dt_s=1e-6,controls=[.6,.61,.62,.6],initial_node_v=1.,initial_temperature_k=300.)
        r=run(**p);self.assertTrue(coupled_check(p,r)['passed'])
