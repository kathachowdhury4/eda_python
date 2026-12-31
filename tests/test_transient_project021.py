import copy,json,tempfile,unittest,hashlib
from pathlib import Path
from eda.simulation_project import DEFAULT
from eda.transient_project import solve_transient,write_transient
from eda.orthogonal_mesh import build
from eda.project_benchmark020 import GEOMETRY,parameters
from eda.spec import ValidationError

def fixture(n=20):
    p=copy.deepcopy(DEFAULT);p.update(mesh=[2,2,2],temperature_k={},analytic_reference=False,voltage_v={"x_min":0.,"x_max":.4})
    d={"duration_step_s":1/n,"voltage_scale":[1.]*n,"initial_temperature_k":300.,"materials":{"Conductive solid":{"volumetric_heat_capacity_j_m3k":1e6,"resistivity_temp_coeff_per_k":.004}},"coupling_tolerance_k":1e-7,"max_iterations":40,"relaxation":1.,"analytic_adiabatic_reference":True}
    return p,d

class TransientProject(unittest.TestCase):
    def test_closed_form_and_refinement(self):
        p,d=fixture(20);s=solve_transient(p,d)
        p2,d2=fixture(40);s2=solve_transient(p2,d2)
        self.assertGreater(s["analytic_references"]["temperature_rise"]["grade"],99.)
        self.assertGreater(s2["analytic_references"]["temperature_rise"]["grade"],s["analytic_references"]["temperature_rise"]["grade"])
        self.assertGreater(s2["analytic_references"]["final_joule_power"]["grade"],99.)
        self.assertAlmostEqual(s["metrics"]["thermal_energy_change_j"],s["metrics"]["integrated_net_energy_j"],places=9)
        self.assertLess(max(x["material_relative_closure"] for x in s["history"]),1e-6)
    def test_pulsed_load(self):
        p,d=fixture(20);d["voltage_scale"]=[1.]*10+[0.]*10;s=solve_transient(p,d)
        self.assertEqual(s["history"][-1]["joule_power_w"],0.)
        self.assertAlmostEqual(s["history"][9]["max_temperature_k"],s["history"][-1]["max_temperature_k"],places=8)
        self.assertTrue(s["analytic_references"]["final_joule_power"]["zero_gate_pass"])
    def test_zero_load(self):
        p,d=fixture(4);d["voltage_scale"]=[0.]*4;s=solve_transient(p,d)
        self.assertTrue(s["analytic_references"]["temperature_rise"]["zero_gate_pass"])
        self.assertAlmostEqual(s["metrics"]["max_temperature_k"],300.,places=9)
    def test_heterogeneous_mixed_boundaries(self):
        p,d=fixture(5);p["layers"].append({**p["layers"][0],"name":"substrate","sigma_s_m":5000.})
        p["temperature_k"]={"z_min":300.};p["convection"]={"z_max":{"h_w_m2k":1000.,"ambient_k":300.}}
        p["heat_flux_w_m2"]={"y_max":100.};d["materials"]["substrate"]={"volumetric_heat_capacity_j_m3k":2e6,"resistivity_temp_coeff_per_k":.002};d["analytic_adiabatic_reference"]=False
        s=solve_transient(p,d);self.assertGreater(s["metrics"]["max_temperature_k"],300.)
        self.assertAlmostEqual(s["metrics"]["thermal_energy_change_j"],s["metrics"]["integrated_net_energy_j"],places=8)
    def test_imported_mesh(self):
        spec=copy.deepcopy(GEOMETRY);spec["max_cell_m"]=.001;p=parameters(build(spec))
        p["temperature_k"]={"z_min":300.};p["voltage_v"]={"z_min":0.,"z_max":.1};_,d=fixture(4);d["materials"]={"solid":d["materials"]["Conductive solid"]};d["analytic_adiabatic_reference"]=False
        s=solve_transient(p,d);self.assertGreater(s["metrics"]["max_temperature_k"],300.)
    def test_fail_closed(self):
        p,d=fixture(20)
        for update in ({"max_iterations":1},{"duration_step_s":0.},{"materials":{}},{"initial_temperature_k":0.}):
            with self.subTest(update=update),self.assertRaises(ValidationError):solve_transient(p,{**d,**update})
        with self.assertRaises(ValidationError):solve_transient({**p,"temperature_k":{"z_min":310.}},d)
        with self.assertRaises(ValidationError):solve_transient({**p,"temperature_k":{"z_min":300.}},d)
    def test_export(self):
        p,d=fixture(5)
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/"run";s=write_transient(p,d,out)
            self.assertGreater(len(s["fields"][1]["frames"]),1)
            self.assertIn("Transient temperature",(out/"viewer.html").read_text())
            for name,h in json.loads((out/"manifest.json").read_text()).items():self.assertEqual(hashlib.sha256((out/name).read_bytes()).hexdigest(),h)

if __name__=="__main__":unittest.main()
