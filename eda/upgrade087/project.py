from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from ..spec import require,clean
from ..architecture import OperationRegistry
from . import cad,coupled,dispersive,geometry,electronics,digital
OPS={}
for mod,names in [(cad,'describe boolean voxel_mesh'),(coupled,'solve'),(dispersive,'solve'),(geometry,'graded_tets quadratic_jacobians'),(electronics,'impedance passivity_projection rectangular_modes optical_cascade kerr_split_step fermi_half implant_profile covariance flicker_fit noise_integral thermal_shift'),(digital,'generated_clock crosstalk_windows recovery_removal gate_enable sva_eventually lbist scan_partition nvm_regions someip fault_tree_probability weibull_fit')]:
    for name in names.split():OPS[mod.__name__.split('.')[-1]+'.'+name]=getattr(mod,name)
REGISTRY=OperationRegistry(OPS)
@_eda_instrument("upgrade087.project.execute")
def execute(operation: 'str',parameters: 'dict[_EDAAny, _EDAAny]') -> '_EDAAny':
    require(type(operation) is str and operation in OPS and type(parameters) is dict,"U087 typed operation")
    return clean(dict(operation=operation,result=REGISTRY.execute(operation,parameters),scope="U087 bounded engineering, not industrial signoff"))
