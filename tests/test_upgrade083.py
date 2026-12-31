import copy, math, struct, unittest
from validate_upgrade083 import timing_fixture, layout_fixture, spice_fixture, ams_fixture
from eda.upgrade083 import sta, layout, liberty, spice, ams
from eda.upgrade083.implementation import implement
from eda.upgrade083.project import dispatch
from eda.tapeout032 import _record,_real,_name

def liberty_fixture():
    tables=' '.join(f'{name}(t) {{ values("0.02,0.03","0.04,0.05"); }}' for name in ('cell_rise','cell_fall','rise_transition','fall_transition'))
    return 'library (demo) { time_unit : "1ns"; capacitive_load_unit (1,pf); lu_table_template(t) { variable_1 : input_net_transition; variable_2 : total_output_net_capacitance; index_1("0.001, 0.1"); index_2("0.001,0.1"); } cell(BUF1) { area : 1; pin(A) { direction : input; capacitance : 0.001; } pin(Y) { direction : output; function : "A"; timing() { related_pin : "A"; timing_sense : positive_unate; '+tables+' } } } }'
def gds_fixture():
    rec=_record
    xy=lambda points:rec(16,3,struct.pack(">"+str(2*len(points))+"i",*(v for p in points for v in p)))
    cell=lambda name:rec(5,2,b'\0'*24)+rec(6,6,_name(name))
    ref=lambda name:rec(18,6,_name(name))
    return (rec(3,5,_real(.001)+_real(1e-9))+cell("CHILD")+rec(8,0)+rec(13,2,struct.pack(">h",1))+rec(14,2,struct.pack(">h",0))+xy([(0,0),(10,0),(10,20),(0,20),(0,0)])+rec(17,0)+rec(7,0)+cell("TOP")+rec(10,0)+ref("CHILD")+rec(28,5,_real(90))+xy([(100,100)])+rec(17,0)+rec(11,0)+ref("CHILD")+rec(19,2,struct.pack(">2h",2,1))+xy([(200,200),(240,200),(200,230)])+rec(17,0)+rec(7,0)+rec(4,0))
class Depth(unittest.TestCase):
    def test_timing_and_sizing(self):
        f=timing_fixture();r=sta.analyze(**f);self.assertAlmostEqual(r["worst_slack_s"],-35.4e-12,places=20)
        a=sta.optimize(**f);self.assertTrue(a["analysis"]["passed"]);self.assertAlmostEqual(a["analysis"]["worst_slack_s"],7.8e-12,places=20)
    def test_invalid_liberty(self):
        self.assertRaises(Exception,liberty.import_nldm,liberty_fixture(),{"BUF1":"NOT"})
    def test_liberty(self):
        l=liberty.import_nldm(liberty_fixture(),{"BUF1":"BUF"});self.assertAlmostEqual(l["BUF1"]["pins"][0],1e-15,places=24)
        self.assertAlmostEqual(l["BUF1"]["arcs"][0]["cell_rise"]["values_s"][1][1],5e-11,places=22)
    def test_hierarchy(self):
        g=layout.read_gds(gds_fixture(),"TOP");self.assertEqual(len(g["shapes"]),3);self.assertAlmostEqual(g["dbu_m"],1e-9,places=18)
        bounds=[(min(x for x,y in s["polygon"]),max(x for x,y in s["polygon"]),min(y for x,y in s["polygon"]),max(y for x,y in s["polygon"])) for s in g["shapes"]]
        self.assertEqual(bounds,[(80,100,100,110),(200,210,200,220),(220,230,200,220)])
    def test_layout(self):
        f=layout_fixture();self.assertTrue(layout.check(**f)["passed"])
        f["shapes"].pop(2);self.assertFalse(layout.check(**f)["lvs"]["equivalent"])
    def test_implementation(self):
        f=timing_fixture();f.pop("wire");r=implement(**f)
        self.assertTrue(r["passed"]);self.assertTrue(r["routing"]["verification"]["lvs"]["equivalent"])
        self.assertGreater(r["extracted_wire"]["g2"]["sink_delay_s"]["@output"],0)
    def test_spice_ac(self):
        r=spice.run(spice_fixture("ac"));self.assertEqual(len(r["scale"]),21)
        for f,v in zip(r["scale"],r["voltages"]["out"]):self.assertLess(abs(complex(*v)-1/(2+2j*math.pi*f*.001)),1e-10)
    def test_api_and_sealed_cli(self):
        import tempfile,json,hashlib
        from pathlib import Path
        from fastapi.testclient import TestClient
        from eda.web import create_app
        from eda.upgrade083.project import main
        with tempfile.TemporaryDirectory() as d:
            root=Path(d);app=create_app(root/"test.sqlite");client=TestClient(app)
            payload={"kind":"sta","parameters":timing_fixture()}
            self.assertEqual(client.post("/api/competitor-depth",json=payload).status_code,403)
            r=client.post("/api/competitor-depth",json=payload,headers={"X-EDA-Token":app.state.local_token})
            self.assertEqual(r.status_code,200);self.assertFalse(r.json()["passed"])
            import contextlib,io
            spec=root/"input.json";spec.write_text(json.dumps(payload))
            with contextlib.redirect_stdout(io.StringIO()):self.assertEqual(main([str(spec),str(root/"sealed")]),0)
            for name,digest in json.loads((root/"sealed/manifest.json").read_text()).items():
                self.assertEqual(hashlib.sha256((root/"sealed"/name).read_bytes()).hexdigest(),digest)
    def test_higher_order_cavity(self):
        from eda.upgrade083.higher_edge import cavity
        r=cavity(5);self.assertGreaterEqual(r["grade"],95);self.assertLess(r["power_balance"],1e-9)
    def test_ams_feedback(self):
        r=ams.simulate(ams_fixture());events=r["events"];self.assertGreaterEqual(len(events),5)
        for a,b in zip(events,events[1:]):
            self.assertNotEqual(a["logic"],b["logic"]);self.assertLess(abs((b["time_s"]-a["time_s"])/(.001*math.log(3))-1),.003)
if __name__=="__main__":unittest.main()
