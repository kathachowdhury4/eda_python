"""Three-dimensional flow in and around real parts: geometry import with selectable faces, an automatic cut-cell mesh,
an incompressible flow solver with heat and turbulence, and the core / upgrade selector.

    from flow3d import FlowCase, shapes, simulate
    part = shapes.pipe(diameter=0.05, length=0.4)
    case = FlowCase.from_dict({"faces": {"inlet": {"type": "inlet", "speed": 0.1}, "outlet": {"type": "outlet"}}})
    result = simulate(part, case)
"""

from .case import FlowCase
from .errors import Flow3DError
from .geometry import Part
from .run import pipeline, simulate

__all__ = ["Flow3DError", "FlowCase", "Part", "pipeline", "simulate"]
