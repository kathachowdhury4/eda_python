from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from ..spec import require,clean
from ..architecture import OperationRegistry
from ..upgrade091.fv3d import solve
from .geometry import model
from .brep import compare
from .coupled import solve_coupled
OPS={'field.spectral':solve,'geometry.material_csg':model,'geometry.brep_compare':compare,'field.electrothermal_nonlinear':solve_coupled}
REGISTRY=OperationRegistry(OPS)
@_eda_instrument("upgrade092.project.execute")
def execute(operation: '_EDAAny',parameters: 'dict[_EDAAny, _EDAAny]') -> '_EDAAny':
    require(operation in OPS and type(parameters) is dict and not any(k.startswith('_') for k in parameters),"U092 operation")
    p=dict(parameters)
    if operation=='geometry.brep_compare':require("step_directory" not in p,"File export is local CLI only")
    if operation=='field.spectral':p['preconditioner']='spectral'
    return clean(dict(operation=operation,result=REGISTRY.execute(operation,p),scope="3D numerical engineering capability; independent qualification remains separate"))
