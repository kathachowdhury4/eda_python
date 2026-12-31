"""Explicit runtime integration; operation only, no arbitrary dynamic imports."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from ..spec import require,clean
from ..architecture import OperationRegistry
from . import fem,tcad,fdtd,engineering,digital,geometry,scale,export,rf
OPS={}
for mod,names in [(fem,'scalar electrothermal transient adaptive_scalar'),(tcad,'solve bipolar'),(fdtd,'run'),(engineering,'timing_covariance aocv color_graph antenna_ratio sliding_density network_schedule tsc_gate com_pack march_c timing_deadlines fmeda uncertainty moisture_slab td_modes'),(digital,'atpg equivalence transition_check four_state pulse_checks cppr'),(geometry,'heal prism partition route'),(scale,'large_poisson'),(export,'vtk'),(rf,'adaptive_cavity')]:
    for name in names.split():
        key=f'{mod.__name__.split(".")[-1]}.{name}'
        OPS[key]=getattr(mod,name)
REGISTRY=OperationRegistry(OPS)
@_eda_instrument("upgrade086.project.execute")
def execute(operation: 'str',parameters: 'dict[_EDAAny, _EDAAny]') -> '_EDAAny':
    require(type(operation) is str and operation in OPS and type(parameters) is dict,"U086 typed dispatch")
    return clean(dict(operation=operation,result=REGISTRY.execute(operation,parameters),scope="U086 bounded engineering implementation, not foundry/industrial signoff"))
