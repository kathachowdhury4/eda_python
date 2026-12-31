import unittest,tempfile,pathlib,json
from eda.upgrade066.compiler import compile_project,export_project,check_manifest
from eda.errors import ValidationError
SOURCE='@hardware\ndef and_gate(a:UInt[1],b:UInt[1])->UInt[1]:\n return a&b'
class FullCompilerRouteTests(unittest.TestCase):
    def test_e2e(self):
        with tempfile.TemporaryDirectory() as d:
            dest=pathlib.Path(d)/'compiled'
            r=export_project(SOURCE,dest,require_proof=True,route_grid=True,interconnect_options={'steps':40},thermal_options={'switching_events_per_s':1e8})
            for name in ('grid_routing','interconnect','thermal'):self.assertEqual(r[name]['status'],'PASS')
            self.assertTrue(all(check_manifest(dest).values()))
            for name in ('design.sv','gates.json','grid_routing.json','interconnect.json','thermal.json','thermal_field.html','routed_geometry.html'):self.assertTrue((dest/name).is_file())
            self.assertGreater(r['thermal']['mapped_joule_power_w'],0)
    def test_controls(self):
        with self.assertRaises(ValidationError):compile_project(SOURCE,thermal_options={'switching_events_per_s':1e8})
        with self.assertRaises(ValidationError):compile_project(SOURCE,route_grid=True,thermal_options={'switching_events_per_s':1e8})
if __name__=='__main__':unittest.main()
