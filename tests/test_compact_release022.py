"""Verify authority and tampering rejection using artificial non-production fixtures."""
import json,base64,tempfile,unittest,hashlib
from pathlib import Path
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import Encoding,PublicFormat
from eda.compact_release import admit,ReleaseTrust,validate_admitted
from eda.signoff import canonical
from eda.errors import ValidationError

def sha(data):return hashlib.sha256(data).hexdigest()
class SignedReleaseTests(unittest.TestCase):
    def setUp(self):
        self.t=tempfile.TemporaryDirectory();self.path=Path(self.t.name)
        self.key=Ed25519PrivateKey.generate()
        deck={"family_id":"D03-F04","implementation_version":"training-fixture-v1",
              "parameters":{"v":{"lower":0.,"upper":10.,"unit":"V"}},
              "equations":[{"name":"i","expression":"2*v"}],"outputs":["i"],"conservation":[]}
        deck_hash=sha(json.dumps(deck,sort_keys=True,separators=(",",":"),allow_nan=False).encode())
        b={"schema_version":1,"deck":deck,"approved_deck_digest":deck_hash,
           "source":{"publisher":"unit-test authority","release":"training-fixture-v1","license":"training-fixture-license","locator":"test fixture"},
           "fixtures":[{"slot":n,"parameters":{"v":float(n)},"expected":{"i":2.*n},"reference_source":"training arithmetic","rtol":1e-6,"atol":1e-12} for n in (1,2,3)]}
        self.bundle=b
        def put(name,buf):
            (self.path/name).write_bytes(buf);return {"path":name,"sha256":sha(buf)}
        self.manifest={"schema":"eda.compact.release.v1","authority":"local-training","family_id":"D03-F04","release":"training-fixture-v1",
                       "deck_sha256":deck_hash,"bundle_digest":sha(json.dumps(b,sort_keys=True,separators=(",",":"),allow_nan=False).encode()),
                       "equation_source":put("equations.json",canonical(deck)),
                       "model_card":put("card.txt",b"training fixture parameter card"),
                       "reference_source":put("refs.json",canonical(b["fixtures"])),
                       "bundle":put("bundle.json",canonical(b)),"license_id":"training-fixture-license"}
        self.policy=ReleaseTrust({"local-training":self.key.public_key().public_bytes(Encoding.Raw,PublicFormat.Raw)},
                                 frozenset({("D03-F04","training-fixture-v1",deck_hash)}))
    def tearDown(self):self.t.cleanup()
    def signed(self,manifest=None):return base64.b64encode(self.key.sign(canonical(self.manifest if manifest is None else manifest))).decode()
    def test_signed_partial_is_not_complete(self):
        bundle,receipt=admit(self.path,self.manifest,self.signed(),self.policy)
        self.assertEqual(receipt["fixture_slots"],3);self.assertEqual(receipt["missing_slots"],9997)
        out=validate_admitted(self.path,self.manifest,self.signed(),self.policy)
        self.assertEqual(out["passed"],3);self.assertFalse(out["all_10000_supplied_references_passed"])
        self.assertFalse(out["automatic_global_qualification"])
    def test_modified_artifact_rejected(self):
        sig=self.signed();(self.path/"card.txt").write_text("tampered")
        with self.assertRaises(ValidationError):admit(self.path,self.manifest,sig,self.policy)
    def test_bad_signature_and_forbidden_release(self):
        with self.assertRaises(ValidationError):admit(self.path,self.manifest,base64.b64encode(b"?"*64).decode(),self.policy)
        bad=dict(self.manifest,release="wrong")
        with self.assertRaises(ValidationError):admit(self.path,bad,self.signed(bad),self.policy)
if __name__=="__main__":unittest.main()
