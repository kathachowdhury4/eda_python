import unittest,copy
from eda.models import MODELS
from eda.spec import clean
from eda.upgrade052 import registry as r
from eda.upgrade052.unified import admissions,cumulative_admissions
class Upgrade052(unittest.TestCase):
    def test_all_admitted(self):
        self.assertEqual(len(admissions()),10)
        for f,(fn,stress,_) in r.D.items():
            for p in (MODELS[f].parameters(),stress):
                with self.subTest(f=f):
                    o=clean(fn(**p));self.assertTrue(r.certify(f,p,o))
    def test_tamper(self):
        for f,key in [('D19-F06','prediction_std'),('D19-F08','training_rmse_history'),('D19-F09','predictions'),('D19-F11','embedding'),('D19-F16','anomaly_scores')]:
            fn,p,_=r.D[f];o=clean(fn(**p));o[key]=[999.]
            with self.subTest(f=f):
                try:ok=r.certify(f,p,o)
                except (ValueError,TypeError):ok=False
                self.assertFalse(ok)
    def test_optimizer_certificates(self):
        for f in ('D19-F21','D19-F23','D19-F24','D19-F25'):
            fn,p,_=r.D[f];o=clean(fn(**p));self.assertTrue(r.certify(f,p,o))
