import unittest
from eda.compact_research import MODELS
from eda.compact_research_circuit import solve,validate,sweep
from eda.errors import ValidationError,NumericalError

class ResearchLoadLineTests(unittest.TestCase):
    def test_all_eighteen_loaded_devices(self):
        for f,m in MODELS.items():
            p=m.card()
            source=2. if "vbe" in p else 1.
            # The BJT bias scope deliberately excludes saturation.
            resistance=10. if "vbe" in p else 1000.
            row=validate(f,source,resistance)
            self.assertTrue(row["passed"],(f,row));self.assertGreaterEqual(row["grade"],95)
    def test_bias_sweep(self):
        x=sweep("D03-F11",1.,1000.,[.7,.8,.9,1.])
        self.assertEqual(len(x["points"]),4)
        self.assertGreater(x["points"][0]["output_node_v"],x["points"][-1]["output_node_v"])
    def test_reject_unmodeled(self):
        with self.assertRaises(ValidationError):solve("D03-F04",.4,100.)
        with self.assertRaises(NumericalError):solve("D03-F04",1.,1e8,{"vbe":.8})
if __name__=="__main__":unittest.main()
