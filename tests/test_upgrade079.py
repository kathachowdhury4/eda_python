import unittest
from eda.upgrade079.catalog import ALL_FAMILIES,OSDI_MODELS,device,artifact
from eda.compact_provider import BLOCKED_FAMILIES
from eda.upgrade078.native import solve,compare
from eda.upgrade079.qualification import row_grade,identity
class UpstreamTests(unittest.TestCase):
    def test_full_registry(self):
        self.assertEqual(ALL_FAMILIES,BLOCKED_FAMILIES)
        self.assertEqual(len(OSDI_MODELS),6)
        for f,r in OSDI_MODELS.items():
            self.assertTrue(artifact(f).is_file())
            self.assertEqual(identity(f)["osdi_sha256"],r.sha256)
    def test_six_midpoints(self):
        for f in OSDI_MODELS:
            with self.subTest(f=f):
                d=device(f);r=solve(f,point=[sum(d.gate_range)/2,sum(d.drain_range)/2],upstream=True)
                self.assertEqual(r["osdi_sha256"],OSDI_MODELS[f].sha256)
                self.assertGreater(abs(r["currents"]["d"][0]),1e-14)
    def test_reference_rules(self):
        self.assertEqual(row_grade({"g":0.,"s":0.},{"g":0.,"s":0.},.001,1e-12,["g","s"]),(100.,True))
        self.assertFalse(row_grade({"g":1.,"s":-1.},{"g":.5,"s":-.5},.001,1e-12,["g","s"])[1])
        with self.assertRaises(Exception):row_grade({"g":0.},{"g":0.,"s":0.},.001,1e-12,["g","s"])
    def test_signed_reference_identity(self):
        import base64
        from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
        from cryptography.hazmat.primitives import serialization
        from eda.signoff import canonical
        from eda.upgrade079.qualification import authenticate
        f="D03-F07";key=Ed25519PrivateKey.generate()
        public=key.public_key().public_bytes(serialization.Encoding.Raw,serialization.PublicFormat.Raw)
        trust={"fixture-key":{"public_key":base64.b64encode(public).decode(),"organization":"Example lab","allowed_families":[f]}}
        m={"schema":"eda.compact.independent-reference.v1","authority":"fixture-key","organization":"Example lab","reference_method":"independent_simulator","reference_engine":"Example solver","reference_release":"1","benchmark":identity(f),"reference_file":"example.jsonl","reference_sha256":"0"*64,"rtol":.001,"atol_A":1e-12}
        sig=base64.b64encode(key.sign(canonical(m))).decode()
        authenticate(m,sig,trust,f)
        m["reference_release"]="2"
        with self.assertRaises(Exception):authenticate(m,sig,trust,f)
    def test_grid(self):
        for f in OSDI_MODELS:
            with self.subTest(f=f):
                r=compare(f,5,upstream=True)
                self.assertEqual(r["tested"],25)
                self.assertEqual(r["passed"],25)
                self.assertFalse(r["industry_qualified"])
if __name__=="__main__":unittest.main()
