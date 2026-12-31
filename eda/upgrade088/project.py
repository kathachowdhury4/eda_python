from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from ..spec import require,clean
from ..architecture import OperationRegistry
from . import cadmesh,rf,physics,timing,interop,board,systems
OPS={}
for mod,names in [(cadmesh,'convex_tets'),(rf,'multimode radiated_power'),(physics,'high_field_mobility density_gradient ionization_fit electrothermal_device leakage_fit trap_recovery em_fit viscoplastic_cycle vibration_damage optical_bend'),(timing,'cdc_reconvergence exceptions latch_borrow delay_tail spatial_delay matched_timing balanced_clock_tree'),(interop,'lef_macros def_fixed hierarchy compare_netlists gf2_decompress arxml bom layer_map'),(board,'stackup coax_via differential_pair bend_strain drill_alignment density_fill'),(systems,'canfd_duration lin_schedule transport_segments static_bus_schedule packet_fault_replay safety_trace fmea memory_isolation')]:
    for name in names.split():OPS[mod.__name__.split('.')[-1]+'.'+name]=getattr(mod,name)
REGISTRY=OperationRegistry(OPS)
@_eda_instrument("upgrade088.project.execute")
def execute(operation: 'str',parameters: 'dict[_EDAAny, _EDAAny]') -> '_EDAAny':
    require(type(operation) is str and operation in OPS and type(parameters) is dict,"U088 typed operation")
    return clean(dict(operation=operation,result=REGISTRY.execute(operation,parameters),scope="U088 scoped engineering functions, not industrial signoff"))
