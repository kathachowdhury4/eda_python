from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from ..spec import require,clean
from ..architecture import OperationRegistry
from .mesh import csg_mesh
from .fem import solve
OPS={'geometry.conformal_mesh':csg_mesh,'field.isoparametric':solve}
REGISTRY=OperationRegistry(OPS)
@_eda_instrument("upgrade093.project.execute")
def execute(operation: '_EDAAny',parameters: 'dict[_EDAAny, _EDAAny]') -> '_EDAAny':
    require(operation in OPS and type(parameters) is dict and not any(k.startswith('_') for k in parameters),"U093 operation")
    return clean(dict(operation=operation,result=REGISTRY.execute(operation,parameters),scope="Bounded industrial numerical engineering functionality; independent industrial qualification separate"))
