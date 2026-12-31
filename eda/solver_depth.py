"""Pluggable numerical refinement and verification. No unbounded resource claim."""
from dataclasses import dataclass
from typing import Callable, Protocol
import logging
import math
import time
from .errors import NumericalError
from .spec import require

LOG = logging.getLogger(__name__)

@dataclass(frozen=True)
class DepthBudget:
    levels: tuple[int, ...] = (4, 8, 12)
    tolerance: float = 0.015
    max_seconds: float = 120.0

    def __post_init__(self: 'DepthBudget') -> None:
        require(1 <= len(self.levels) <= 12 and all(type(n) is int and 2 <= n <= 256 for n in self.levels), "Invalid depth levels")
        require(tuple(sorted(set(self.levels))) == self.levels, "Strictly increasing depth levels required")
        require(math.isfinite(self.tolerance) and 0 < self.tolerance < 1 and 0 < self.max_seconds <= 3600, "Invalid depth budget")

class CandidateSolver(Protocol):
    def __call__(self: 'CandidateSolver', resolution: int) -> dict: ...

def refine_until_verified(solve: CandidateSolver, verify: Callable[[dict], float], budget: DepthBudget) -> dict:
    """Strategy + independent verifier. Release only a verified solution, not the last attempt.
    The time budget is checked between candidates; each backend must enforce its own limits.
    """
    started = time.monotonic()
    evidence = []
    best = None
    for level in budget.levels:
        if time.monotonic() - started >= budget.max_seconds:
            break
        try:
            candidate = solve(level)
            error = float(verify(candidate))
            require(math.isfinite(error) and error >= 0, "Invalid independent error")
        except (ValueError, NumericalError, ArithmeticError) as exc:
            LOG.warning("Depth candidate %d rejected: %s", level, type(exc).__name__)
            evidence.append({"resolution": level, "status": "rejected", "reason": type(exc).__name__})
            continue
        accepted = error <= budget.tolerance and time.monotonic() - started <= budget.max_seconds
        evidence.append({"resolution": level, "error": error, "status": "verified" if accepted else "above_tolerance"})
        if best is None or error < best:
            best = error
        if accepted:
            return {"status": "verified_reference", "resolution": level, "evidence": evidence, "result": candidate}
    return {"status": "blocked_unverified", "best_error": best, "evidence": evidence, "result": None}

@dataclass(frozen=True)
class AdaptiveDepthBudget:
    """95-stage default budget; resolution, work, time and error determine
    when the solver actually stops. The stage limit is configurable. min_grade is a normalized reference-accuracy
    floor, not a claim of general model or manufacturing qualification.
    """
    initial_resolution: int = 4
    max_resolution: int = 256
    max_unknowns: int = 4_096_000
    tolerance: float = .004
    min_grade: float = 95.
    max_seconds: float = 120.
    growth: float = 1.5
    max_stages: int = 95
    def __post_init__(self: 'AdaptiveDepthBudget') -> None:
        require(type(self.initial_resolution) is int and type(self.max_resolution) is int
                and 2 <= self.initial_resolution <= self.max_resolution <= 100_000_000,
                "Adaptive resolution budget")
        require(type(self.max_unknowns) is int and 1 <= self.max_unknowns <= 1_000_000_000,
                "Adaptive unknowns budget")
        require(type(self.max_stages) is int and 1<=self.max_stages<=10000, "Adaptive stage budget")
        require(math.isfinite(self.tolerance) and 0 < self.tolerance < 1
                and math.isfinite(self.min_grade) and 95 <= self.min_grade <= 100
                and math.isfinite(self.max_seconds) and 0 < self.max_seconds <= 3600
                and math.isfinite(self.growth) and 1 <= self.growth <= 3,
                "Adaptive accuracy and resource budget")

def reference_grade(normalized_error: float) -> float:
    """100*(1-error), clamped to [0,100]; error is independently normalized
    against a meaningful physical reference scale, not against a test's tolerance.
    """
    require(math.isfinite(normalized_error) and normalized_error >= 0,"Invalid reference error")
    return max(0.,100.*(1.-normalized_error))

def adaptive_refine(solve: CandidateSolver, verify: Callable[[dict], float],
                    unknowns: Callable[[int], int], budget: AdaptiveDepthBudget,
                    physics_gate: Callable[[dict], bool] = lambda _: True) -> dict:
    """Convergence-driven progressive solver, with independent reference and
    conservation/physics gates. An explicit resource limit applies to every step;
    individual backends must also enforce their own execution time and memory.
    growth=1 permits integer increments, including all 95 default stages.
    """
    begun=time.monotonic();level=budget.initial_resolution;evidence=[];best=None;why="resolution_limit"
    while level<=budget.max_resolution:
        if len(evidence)>=budget.max_stages:
            why="stage_limit";break
        if time.monotonic()-begun>=budget.max_seconds:
            why="time_limit";break
        n=unknowns(level)
        require(type(n) is int and n>0,"Invalid work estimate")
        if n>budget.max_unknowns:
            why="unknowns_limit";break
        try:
            candidate=solve(level);error=float(verify(candidate));grade=reference_grade(error)
            gate=physics_gate(candidate)
            require(type(gate) is bool,"Physics gate must return a boolean")
            if time.monotonic()-begun>=budget.max_seconds:
                why="time_limit";evidence.append(dict(stage=len(evidence)+1,resolution=level,unknowns=n,status="time_limit"));break
            accepted=gate and grade>=budget.min_grade and error<=budget.tolerance
            evidence.append(dict(stage=len(evidence)+1,resolution=level,unknowns=n,error=error,
                grade=grade,physics_gate=gate,status="verified" if accepted else "above_tolerance_or_gate"))
            best=error if best is None else min(error,best)
            if accepted:
                return dict(status="verified_reference",resolution=level,grade=grade,reference_error=error,
                    evidence=evidence,result=candidate,qualification="not_qualified",stages_executed=len(evidence),stage_budget=budget.max_stages,stop_reason="independent_accuracy_and_physics_gates")
        except (ValueError,NumericalError,ArithmeticError) as exc:
            LOG.warning("Adaptive resolution %d rejected: %s",level,type(exc).__name__)
            evidence.append(dict(stage=len(evidence)+1,resolution=level,unknowns=n,status="rejected",reason=type(exc).__name__))
        if len(evidence)>=budget.max_stages:
            why="stage_limit";break
        if level==budget.max_resolution:break
        level=min(budget.max_resolution,max(level+1,math.ceil(level*budget.growth)))
    return dict(status="blocked_unverified",best_error=best,best_grade=reference_grade(best) if best is not None else None,
        stop_reason=why,evidence=evidence,result=None,qualification="not_qualified",stages_executed=len(evidence),stage_budget=budget.max_stages)
