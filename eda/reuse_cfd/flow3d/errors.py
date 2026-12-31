"""Typed errors of the three-dimensional flow package (all are the platform's input or numerical errors)."""

from __future__ import annotations

from eda.reuse_cfd.cfd_core.errors import InputDataError


class Flow3DError(InputDataError):
    """The three-dimensional flow case cannot be prepared or solved."""


class GeometryError(Flow3DError):
    """The part cannot be read, is not closed, or a face does not exist."""


class MeshSizeError(Flow3DError):
    """The mesh would have too few or too many cells."""


class DivergedError(Flow3DError):
    """The solution became infinite; the message says what to change."""


class CancelledError(Exception):
    """Raised inside the solver when the user stops a run."""
