"""Exception hierarchy.

All failures raised by this code base derive from :class:`CFDError`, so callers can catch domain errors
without catching programming errors. Subclasses that replace a former built-in exception also inherit that
built-in (e.g. ``ConfigurationError`` is a ``ValueError``) so existing callers keep working (Liskov).

CFDError
 +-- ConfigurationError (ValueError)      unknown geometry / variant / model, inconsistent parameters
 |    +-- NotApplicableError              equation is physically undefined for the requested geometry
 +-- InputDataError (ValueError)          unreadable / malformed Excel, CSV or JSON input
 +-- SolverError (RuntimeError)
 |    +-- SolverDivergenceError           non-finite state or blow-up during time stepping
 |    +-- ConvergenceError                iteration did not reach its tolerance
 +-- VerificationError                    a verification study could not be carried out
 +-- EvidenceIntegrityError               evidence missing, stale (code hash) or tampered
 +-- ExternalSourceError (OSError)        network / literature source failure
 +-- ReviewError                          admin review queue misuse (e.g. automated reviewer)
 +-- ReportError                          report / workbook / figure generation failure
"""

from __future__ import annotations


class CFDError(Exception):
    """Base class of every domain error raised by the CFD code base."""

    def __init__(self: CFDError, message: str = "", *, context: dict | None = None) -> None:
        super().__init__(message)
        self.context = dict(context or {})

    def __str__(self: CFDError) -> str:
        base = super().__str__()
        if not self.context:
            return base
        ctx = ", ".join(f"{k}={v!r}" for k, v in sorted(self.context.items()))
        return f"{base} [{ctx}]"


class ConfigurationError(CFDError, ValueError):
    """Invalid or inconsistent configuration (geometry, variant, parameters, model id)."""


class NotApplicableError(ConfigurationError):
    """The governing equation is not defined for the requested geometry/variant."""


class InputDataError(CFDError, ValueError):
    """Malformed or unreadable input data (Excel, CSV, JSON)."""


class SolverError(CFDError, RuntimeError):
    """A numerical solver failed."""


class SolverDivergenceError(SolverError):
    """The solution became non-finite or grew without bound."""


class ConvergenceError(SolverError):
    """An iterative method did not reach its tolerance within the iteration budget."""


class VerificationError(CFDError):
    """A verification study could not be completed."""


class EvidenceIntegrityError(CFDError):
    """Evidence is missing, stale (code-hash mismatch) or fails its integrity check."""


class ExternalSourceError(CFDError, OSError):
    """A literature/network source could not be reached or returned unusable data."""


class ReviewError(CFDError, ValueError):
    """Misuse of the admin review queue (unknown item, automated reviewer, invalid decision)."""


class ReportError(CFDError):
    """Report, workbook or figure generation failed."""


class ReviewerNotHumanError(ReviewError, PermissionError):
    """A review action was attempted without a named human administrator."""
