import copy,json,tempfile,unittest,pathlib,gzip
from eda.compact_campaign import evaluate_manifest
from eda.errors import ValidationError
from test_family_grid_extended import fixture_bundle,digest
class CompactCampaignTests(unittest.TestCase):
    def fixture(self,root,changes=None):
        p=fixture_bundle()
        if changes:changes(p)
        (root/'fixture.json').write_text(json.dumps(p))
        return {'schema_version':1,'bundles':[{'family_id':'D03-F04','file':'fixture.json','approved_bundle_digest':digest(p)}]}
    def test_missing_decks(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);r=evaluate_manifest({'schema_version':1,'bundles':[]},root,root/'out')
            self.assertEqual(r['blocked'],180000);self.assertEqual(r['supplied_reference_passes'],0)
    def test_test_fixture_excluded_by_default(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);m=self.fixture(root);r=evaluate_manifest(m,root,root/'out')
            self.assertEqual(r['blocked'],180000);self.assertEqual(r['families'][0]['status'],'rejected_bundle')
    def test_supplied_comparison_and_heldout_failure(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);m=self.fixture(root,lambda p:p['fixtures'][2]['expected'].update(current=999.))
            r=evaluate_manifest(m,root,root/'out',allow_test_only=True)
            self.assertEqual((r['supplied_reference_passes'],r['failed'],r['blocked']),(3,1,179996))
            with gzip.open(root/'out'/'D03-F04.jsonl.gz','rt') as f:self.assertEqual(len(f.readlines()),4)
    def test_reject_digest_and_duplicate(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);m=self.fixture(root);m['bundles'][0]['approved_bundle_digest']='0'*64
            self.assertEqual(evaluate_manifest(m,root,root/'out',allow_test_only=True)['blocked'],180000)
            m['bundles'].append(copy.deepcopy(m['bundles'][0]))
            with self.assertRaises(ValidationError):evaluate_manifest(m,root,root/'out')
