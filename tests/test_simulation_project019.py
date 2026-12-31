import copy,json,hashlib
from xml.etree import ElementTree as ET
import numpy as np
import unittest
import tempfile
from pathlib import Path
from eda.simulation_project import DEFAULT,solve_project,write_project
from eda.spec import ValidationError

class SimulationProjectTests(unittest.TestCase):
 def test_analytic_coupled(self):
    s=solve_project(copy.deepcopy(DEFAULT))
    self.assertAlmostEqual(s["metrics"]["joule_power_w"],.4)
    self.assertAlmostEqual(s["metrics"]["max_temperature_k"],300.3125)
    assert s["metrics"]["max_displacement_m"]>0
    assert all(x["grade"]>=95 for x in s["analytic_references"].values())
    assert s["verification"]["heat_balance_relative_error"]<1e-6

 def test_analytic_mechanical(self):
    p=copy.deepcopy(DEFAULT);p["layers"][0].update(alpha_per_k=0.,poisson=0.)
    p["traction_pa"]={"z_max":[0.,0.,1e6]}
    s=solve_project(p)
    self.assertAlmostEqual(s["metrics"]["max_displacement_m"],2e-8,delta=1e-14)
    assert s["analytic_references"]["uniaxial_displacement"]["grade"]>=95
    assert s["analytic_references"]["uniaxial_von_mises"]["grade"]>=95

 def test_zero_load(self):
    p=copy.deepcopy(DEFAULT);p["voltage_v"]={"x_min":0.,"x_max":0.}
    p["layers"][0].update(alpha_per_k=0.,poisson=0.)
    s=solve_project(p)
    assert all(x.get("zero_gate_pass") for x in s["analytic_references"].values())
    assert s["metrics"]["max_displacement_m"]==0
 def test_heterogeneous_mixed_boundaries(self):
    p=copy.deepcopy(DEFAULT);p["analytic_reference"]=False
    p["layers"].append({**p["layers"][0],"name":"Substrate","k_w_mk":8.,"sigma_s_m":4000.})
    p["temperature_k"]={"z_min":300.};p["convection"]={"z_max":{"h_w_m2k":100.,"ambient_k":300.}}
    p["heat_flux_w_m2"]={"y_max":500.}
    s=solve_project(p)
    assert set(s["material_ids"])=={0,1}
    assert s["metrics"]["convection_out_w"]>0
    self.assertAlmostEqual(s["metrics"]["inward_flux_w"],.008)
    assert not s["analytic_references"]
    assert s["qualification"]=="not_industry_qualified"

 def test_invalid(self):
    for mut in [
      {"voltage_v":{"x_min":0.,"y_min":1.}},
      {"heat_flux_w_m2":{"z_min":10.}},
      {"convection":{"z_max":{"h_w_m2k":5.,"ambient_k":300.}}},
      {"mesh":[4,4,100]},
      {"clamp_faces":[]},
      {"voltage_v":{"x_min":0.,"z_max":0.}},
    ]:
      with self.subTest(mut=mut):
        p={**copy.deepcopy(DEFAULT),**mut}
        with self.assertRaises(ValidationError):solve_project(p)

 def test_files_and_hashes(self):
    tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup);tmp_path=Path(tmp.name)
    p=copy.deepcopy(DEFAULT);dest=tmp_path/"project";s=write_project(p,dest)
    m=json.loads((dest/"manifest.json").read_text())
    assert set(m)=={"project.json","results.json","fields.vtu","viewer.html"}
    assert all(hashlib.sha256((dest/name).read_bytes()).hexdigest()==digest for name,digest in m.items())
    piece=ET.parse(dest/"fields.vtu").find(".//Piece")
    assert int(piece.attrib["NumberOfPoints"])==s["metrics"]["nodes"]
    assert int(piece.attrib["NumberOfCells"])==s["metrics"]["tetrahedra"]
    assert len(piece.find(".//DataArray[@Name='displacement_m']").text.split())==3*s["metrics"]["nodes"]
    assert "computed_project_result" in (dest/"viewer.html").read_text()
    with self.assertRaises(FileExistsError):write_project(p,dest)

 def test_step_roundtrip(self):
    try:import cadquery
    except ImportError:self.skipTest("CadQuery missing")
    tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup);tmp_path=Path(tmp.name)
    dest=tmp_path/"step";write_project(copy.deepcopy(DEFAULT),dest,step=True)
    assert (dest/"geometry.step").stat().st_size>1000
