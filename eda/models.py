"""Import domain modules to register their distinct, explicitly scoped model kernels."""
from . import physics,circuits,digital,physical,geometry,fields,ml
from .spec import MODELS
from . import ai
from . import logic_advanced
from . import circuit_advanced
from . import multiphysics_advanced
from . import transport_advanced
from . import layout_advanced
from . import packaging_advanced
from . import optimization_advanced
from . import asic_fpga_advanced

from . import transport,nonlinear,field_extensions,verification_extensions,cad_extensions,ml_extensions,ai_extensions
from .spec import ALTERNATE_MODELS
from . import wave4_physics
from . import wave4_digital
from . import wave4_engineering
from . import wave5_layout
from . import wave5_logic
from . import wave5_physics
from . import wave5_ml
from . import wave5_extra
from . import wave6_algorithms
