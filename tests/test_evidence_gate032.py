import unittest,tempfile,base64,hashlib,copy
from pathlib import Path
from cryptography.hazmat.primitives.asymmetric.ed25519 import Ed25519PrivateKey
from cryptography.hazmat.primitives.serialization import Encoding,PublicFormat
from eda.evidence_gate032 import assess
from eda.signoff import canonical
from eda.spec import ValidationError
from eda.workflow031 import verify
class Intake(unittest.TestCase):
 def test_five_external_receipts_fail_closed(self):
    key=Ed25519PrivateKey.generate();policy={'TEST_ONLY':key.public_key().public_bytes(Encoding.Raw,PublicFormat.Raw)}
    sign=lambda m:base64.b64encode(key.sign(canonical(m))).decode()
    with tempfile.TemporaryDirectory() as t:
      root=Path(t)
      for kind,roles in [('compact_release',['model_card','equation_source','reference']),('design_rules',['rule_deck','report']),('foundry_deck',['pdk','report']),('package_drc',['assembly_rules','report']),('hardware_correlation',['measurement','prediction'])]:
       m=dict(schema='eda.external.intake.v1',kind=kind,authority='TEST_ONLY',release='synthetic fixture only',design_sha256='0'*64,artifacts=[],metrics=[dict(name='dummy',actual=1.,reference=1.)])
       for name in roles:
        p=root/(kind+name);p.write_text('non-production synthetic fixture');m['artifacts'].append(dict(role=name,path=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
       r=assess(root,m,sign(m),policy,root/(kind+'receipt'));self.assertFalse(r['qualification_issued']);self.assertEqual(r['minimum_grade'],100.);self.assertTrue(verify(root/(kind+'receipt'))['verified'])
       for i,bad in enumerate([dict(m,metrics=[dict(name='dummy',actual=.8,reference=1.)]),dict(m,artifacts=m['artifacts'][:-1]),dict(m,authority='unknown')]):
        with self.assertRaises(ValidationError):assess(root,bad,sign(bad),policy,root/(kind+'bad'+str(i)))
       with self.assertRaises(ValidationError):assess(root,m,sign(m)+'x',policy,root/(kind+'bad_sig'))
       (root/m['artifacts'][0]['path']).write_text('changed')
       with self.assertRaises(ValidationError):assess(root,m,sign(m),policy,root/(kind+'tamper'))
