import base64,copy,hashlib,json,math,tempfile,unittest
from pathlib import Path
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import Encoding,PublicFormat
from eda.signoff import canonical
from eda.upgrade084 import pdk,qualification,device_extract,sequential,rf_ports
from validate_upgrade084 import seq_args,layout_fixture
def sign(root,m,key,filename):
    (root/filename).write_text(json.dumps(m));(root/"signature.txt").write_text(base64.b64encode(key.sign(canonical(m))).decode())
def keypair():
    k=Ed25519PrivateKey.generate();return k,base64.b64encode(k.public_key().public_bytes(Encoding.Raw,PublicFormat.Raw)).decode()
class Upgrade084(unittest.TestCase):
    def test_signed_pdk_and_tamper(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);k,pub=keypair();roles=("technology","drc","lvs","models","liberty","pex","corners");artifacts=[]
            for role in roles:
                (p/role).write_text("test-only "+role);artifacts.append({"role":role,"path":role,"sha256":hashlib.sha256((p/role).read_bytes()).hexdigest()})
            m={"schema":"eda.pdk.v1","authority":"test","organization":"TEST FIXTURE","process":"test_process","revision":"1","artifacts":artifacts}
            trust=p/"trust.json";trust.write_text(json.dumps({"test":{"organization":"TEST FIXTURE","public_key":pub,"approved_processes":["test_process"]}}))
            sign(p,m,k,"pdk_manifest.json");self.assertEqual(pdk.verify(p,trust)["status"],"authenticated_pdk_package")
            (p/"drc").write_text("tampered");self.assertRaises(Exception,pdk.verify,p,trust)
    def test_signed_typed_deck_execution(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);k,pub=keypair();f=layout_fixture();process=f.pop("process")
            content={"technology":{"schema":"eda.planar-mos.technology.v1","layers":process.pop("layers"),"dbu_m":process.pop("dbu_m")},"drc":{"schema":"eda.planar-mos.drc.v1",**process},"lvs":{"schema":"eda.planar-mos.lvs.v1","source_drain_symmetric":True}}
            artifacts=[]
            for role in ("technology","drc","lvs","models","liberty","pex","corners"):
                (p/role).write_text(json.dumps(content.get(role,{"fixture":role})));artifacts.append({"role":role,"path":role,"sha256":hashlib.sha256((p/role).read_bytes()).hexdigest()})
            m={"schema":"eda.pdk.v1","authority":"test","organization":"TEST FIXTURE","process":"test_process","revision":"1","artifacts":artifacts}
            trust=p/"trust.json";trust.write_text(json.dumps({"test":{"organization":"TEST FIXTURE","public_key":pub,"approved_processes":["test_process"]}}))
            sign(p,m,k,"pdk_manifest.json");design=p/"design.json";design.write_text(json.dumps(f))
            r=pdk.signed_layout(p,trust,design);self.assertTrue(r["verification"]["passed"]);self.assertFalse(r["foundry_signoff_issued"])
    def test_extracted_cmos_inverter(self):
        from validate_upgrade084 import inverter_fixture
        r=device_extract.simulate_layout(**inverter_fixture());y=r["simulation"]["voltages"]["out"]
        self.assertTrue(r["physical"]["passed"]);self.assertGreater(y[0],.999);self.assertLess(y[-1],.001)
        self.assertAlmostEqual(y[20],.5,places=5)
    def test_reference_gate_exact_and_binding(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);k,pub=keypair();fid="D01-F01";actual={1:{"allocation_id":"EDA-000001","input_hash":"a"*64,"actual_sha256":"b"*64,"solver_output_sha256":"e"*64}}
            row={"slot":1,"allocation_id":"EDA-000001","input_hash":"a"*64,"expected_sha256":"b"*64,"expected_solver_output_sha256":"e"*64}
            trust={"test":{"organization":"TEST ONLY","public_key":pub,"allowed_families":[fid]}}
            def update(r):
                (p/"ref.jsonl").write_text(json.dumps(r)+"\n");m={"schema":"eda.independent.exact-output.v1","family":fid,"authority":"test","organization":"TEST ONLY","method":"independent_simulator","engine":"fixture simulator","engine_release":"1","file":"ref.jsonl","sha256":hashlib.sha256((p/"ref.jsonl").read_bytes()).hexdigest(),"count":1,"output_canonicalization":"eda-canonical-full-and-observed-output-sha256-v1"};sign(p,m,k,"manifest.json")
            update(row);self.assertEqual(qualification.compare_family(p,trust,fid,actual)["passed"],1)
            row["expected_sha256"]="c"*64;update(row);self.assertEqual(qualification.compare_family(p,trust,fid,actual)["passed"],0)
            row["input_hash"]="d"*64;update(row);self.assertRaises(Exception,qualification.compare_family,p,trust,fid,actual)
    def test_sequential_closure(self):
        r=sequential.close(**seq_args());self.assertTrue(r["passed"]);self.assertFalse(r["before"]["passed"]);self.assertLess(r["clock_tree"]["skew_after_s"],r["clock_tree"]["skew_before_s"])
    def test_device_and_corruption(self):
        f=layout_fixture();r=device_extract.extract(**f);self.assertTrue(r["passed"]);self.assertEqual(r["devices"][0]["kind"],"NMOS")
        f["schematic"][0]["pins"][1]="D";self.assertFalse(device_extract.extract(**f)["lvs_equivalent"])
    def test_gate_open(self):
        f=layout_fixture();f["shapes"]=[s for s in f["shapes"] if s["id"]!="cg"];self.assertFalse(device_extract.extract(**f)["passed"])
    def test_radiation(self):
        r=rf_ports.radiation([[0,0,0]],[[0,0,1]],1e9,[[1,0,0],[0,0,1],[1,0,1]])
        self.assertAlmostEqual(r["normalized_pattern"][0],1.);self.assertAlmostEqual(r["normalized_pattern"][1],0.);self.assertAlmostEqual(r["normalized_pattern"][2],.5)
    def test_port_balance(self):
        r=rf_ports.waveguide([.02286,.01016,.04],[6,3,10],10e9);self.assertLess(r["linear_residual"],1e-7);self.assertLess(r["power_balance"],1e-8)
    def test_fed_dipole(self):
        r=rf_ports.dipole(rf_ports.C0/1e9*.5,rf_ports.C0/1e9*.001,1e9,40)
        self.assertGreater(r["impedance_ohm"][0],0.);self.assertLess(r["power_balance"],1e-3)
        self.assertLess(r["linear_residual"],1e-8)
    def test_imported_waveguide(self):
        import numpy as np
        from eda.upgrade083.emfem import box_tets
        size=[.02286,.01016,.04];n=[6,3,10];v,t=box_tets(tuple(n),tuple(size))
        inner=np.all((v>1e-10)&(v<np.asarray(size)-1e-10),axis=1);v[inner,0]+=.0001*np.sin(v[inner,2]/size[2]*math.pi)
        r=rf_ports.waveguide(size,n,10e9,mesh={"nodes_m":v.tolist(),"tets":t.tolist()})
        self.assertGreaterEqual(r["grade"],95.);self.assertLess(r["power_balance"],1e-8)
    def test_dispatch(self):
        from eda.upgrade083.project import dispatch
        self.assertTrue(dispatch({"kind":"device_lvs","parameters":layout_fixture()})["passed"])
    def test_invalid_frequency(self):
        self.assertRaises(Exception,rf_ports.waveguide,[.02286,.01016,.04],[6,3,10],1e9)
if __name__=="__main__":unittest.main()
