"""Common 95-grade reference gate; independent metric tolerances remain mandatory.

A relative agreement grade exists only for finite nonzero numeric references.
Zero and non-numeric references retain their original absolute/exact gates.
This metric is scoped agreement, never physical qualification.
"""
from typing import Any as _EDAAny
import math
MIN_REFERENCE_GRADE=95.0

def metric_grade(actual: '_EDAAny',expected: '_EDAAny') -> '_EDAAny':
    if type(actual) not in (int,float) or type(expected) not in (int,float) or expected==0:
        return None
    if not math.isfinite(actual) or not math.isfinite(expected):
        return 0.0
    return max(0.,min(100.,100.*(1.-abs(actual-expected)/abs(expected))))

def grade_check(actual: '_EDAAny',expected: '_EDAAny',tolerance_pass: '_EDAAny') -> 'dict[str, _EDAAny]':
    grade=metric_grade(actual,expected)
    return {'actual':actual,'expected':expected,'grade':grade,
            'passed':bool(tolerance_pass and (grade is None or grade>=MIN_REFERENCE_GRADE))}

def grade_checks(checks: '_EDAAny') -> '_EDAAny':
    grades=[v['grade'] for v in checks.values() if v['grade'] is not None]
    return min(grades) if grades else None

def check_existing(checks: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Re-grade previously recorded raw comparisons without altering history."""
    return {k:grade_check(v['actual'],v['expected'],v['passed'] is True) for k,v in checks.items()}
