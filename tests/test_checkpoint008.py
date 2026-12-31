import unittest
import tempfile
import json
import base64
from pathlib import Path
from eda.scale_solver import PoissonBox,manufactured_case,scale_campaign
from eda.signoff import assess,TrustPolicy,REQUIRED_CHECKS,canonical,file_digest
from eda.compact_provider import CompactProviderRegistry,BLOCKED_FAMILIES,KnownReference
from eda.errors import UnsupportedError,ValidationError
from eda.campaign import CASES,RANGES
from eda.campaign008 import STRUCTURED
from eda.models import MODELS
from eda.catalog import DATA
from eda.module_runtime import expected_binding,validate_module

class TestScale(unittest.TestCase):
    def test_three_dimensional_convergence(self):
        r=scale_campaign((12,24,48));self.assertTrue(r["metrics"]["passed"]);self.assertEqual(r["metrics"]["largest_dofs"],110592)
    def test_bounds_rejected(self):
        with self.assertRaises(ValidationError):PoissonBox((256,256,256))
    def test_numerical_residual(self):
        r=manufactured_case(20);self.assertTrue(r["passed"]);self.assertLess(r["relative_discrete_residual"],1e-9)

class TestSignoff(unittest.TestCase):
    def test_no_authority_fail_closed(self):
        self.assertEqual(assess(Path("."),{},"",TrustPolicy({},frozenset()))["status"],"blocked_missing_or_invalid_evidence")
    def test_signed_manifest_and_tamper(self):
        from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
        from cryptography.hazmat.primitives.serialization import Encoding,PublicFormat
        key=Ed25519PrivateKey.generate();pub=key.public_key().public_bytes(Encoding.Raw,PublicFormat.Raw)
        with tempfile.TemporaryDirectory() as td:
            p=Path(td);(p/"pdk.txt").write_text("synthetic test PDK only");(p/"design.txt").write_text("synthetic test layout only");(p/"check.txt").write_text("synthetic test evidence only")
            pd,dd,cd=[file_digest(p/f) for f in ("pdk.txt","design.txt","check.txt")]
            rows=[dict(check=x,status="passed",pdk_sha256=pd,design_sha256=dd,tool="test_harness",version="1",path="check.txt",sha256=cd) for x in sorted(REQUIRED_CHECKS)]
            m=dict(schema="eda.foundry.evidence.v1",authority="synthetic test key",reviewer="test fixture",toolchain={"test_harness":"1"},pdk={"path":"pdk.txt","sha256":pd,"version":"test"},design={"path":"design.txt","sha256":dd,"version":"test"},checks=rows)
            sig=base64.b64encode(key.sign(canonical(m))).decode();policy=TrustPolicy({"synthetic test key":pub},frozenset({pd}))
            a=assess(p,m,sig,policy);self.assertEqual(a["status"],"authority_evidence_eligible");self.assertFalse(a["foundry_signoff_issued_by_platform"])
            (p/"check.txt").write_text("tampered")
            self.assertEqual(assess(p,m,sig,policy)["status"],"blocked_missing_or_invalid_evidence")
    def test_compact_provider_unbound(self):
        r=CompactProviderRegistry();self.assertEqual(len(r.inventory()),18)
        for family in BLOCKED_FAMILIES:
            with self.assertRaises(UnsupportedError):r.evaluate(family,{})
    def test_invalid_policy(self):
        with self.assertRaises(ValidationError):TrustPolicy({},frozenset(),frozenset())

class TestCampaign(unittest.TestCase):
    def test_expanded_profiles(self):
        self.assertIn("P10",RANGES);self.assertGreater(len(CASES),133);self.assertGreater(len(STRUCTURED),30)
    def test_new_structured_source(self):
        with (DATA/"model_configuration_design_trace.jsonl").open() as f:
            for l in f:
                r=json.loads(l)
                if r["family_id"]=="D05-F16" and r["profile_id"]=="P05" and r["configuration_slot"]==3:
                    st,p,e=expected_binding(r);self.assertEqual(st,"synthetic_structured_reference");self.assertTrue(validate_module(r,st,p,e)["passed"]);return
        self.fail("Missing design allocation")
