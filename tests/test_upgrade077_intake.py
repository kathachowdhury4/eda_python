import unittest,tempfile,json,base64
from pathlib import Path
from eda.upgrade077.exact_intake import qualify
from eda.compact_provider import BLOCKED_FAMILIES
class ExactIntake(unittest.TestCase):
    def test_missing_releases_not_certified(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)/'in';root.mkdir();trust=Path(tmp)/'trust.json';trust.write_text(json.dumps({'keys':{'training-only':base64.b64encode(b'x'*32).decode()},'permitted':[]}))
            r=qualify(root,trust,Path(tmp)/'out')
            self.assertEqual(r['remaining'],180000);self.assertEqual(r['supplied_reference_passed'],0);self.assertEqual(r['fully_passing_families'],0)
            self.assertEqual({x['family_id'] for x in r['families']},BLOCKED_FAMILIES)
if __name__=='__main__':unittest.main()
