"""Independent 95-grade gate tests for all common verification paths."""
import unittest
from eda.reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
from eda.family_grid import validate
from eda.solver_depth import AdaptiveDepthBudget,adaptive_refine
from eda.errors import ValidationError

class ReferenceQualityTests(unittest.TestCase):
    def test_95_is_inclusive_but_94_99_fails(self):
        self.assertEqual(MIN_REFERENCE_GRADE,95)
        self.assertTrue(grade_check(105.,100.,True)['passed'])
        self.assertFalse(grade_check(105.01,100.,True)['passed'])
    def test_near_zero_relative_error_is_not_hidden_by_absolute_tolerance(self):
        self.assertFalse(grade_check(1.1e-15,1e-15,True)['passed'])
    def test_exact_zero_and_categorical_retain_original_gate(self):
        for actual,expected,ok in [(0.,0.,True),(1e-7,0.,False),('pass','pass',True),('fail','pass',False)]:
            row=grade_check(actual,expected,ok)
            self.assertIsNone(row['grade']);self.assertEqual(row['passed'],ok)
    def test_reference_tolerance_still_required(self):
        self.assertFalse(grade_check(100.,100.,False)['passed'])
    def test_grid_original_and_extension(self):
        for slot in (1,201):
            out=validate('D01-F01',slot)
            self.assertTrue(out['passed'])
            self.assertGreaterEqual(out['grade'],95)
            self.assertEqual(out['minimum_grade_required'],95)
    def test_nominal_api_rejects_relative_grade_below_95(self):
        from eda.spec import Model
        m=Model("TEST","test-only","test-only","unit",{},{"x":1e-15},lambda:{"metrics":{"x":1.1e-15}},1e-6,1e-12)
        r=m.check();self.assertFalse(r["passed"]);self.assertLess(r["grade"],95)
    def test_adaptive_95_rejects_90_even_when_tolerance_allows(self):
        with self.assertRaises(ValidationError):AdaptiveDepthBudget(min_grade=94.99)
        r=adaptive_refine(lambda n:{'n':n},lambda _:0.1,lambda n:n,AdaptiveDepthBudget(2,3,100,.2))
        self.assertEqual(r['status'],'blocked_unverified')
        self.assertIsNone(r['result'])
