from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from ..spec import require,clean
from ..architecture import OperationRegistry
from . import external,measurements,evidence,process
OPS={
'external.xyce_rc':external.xyce_rc,
'external.xyce_electrothermal':external.xyce_electrothermal,
'external.formal_sat':external.formal_sat,
'external.bsim3_sweep':external.bsim3_sweep,
'external.bsim3_calibrate':external.bsim3_calibrate,
'process.layer_datatype':process.layer_datatype,
'process.corner_mapping':process.corner_mapping,
'process.model_card_intake':process.model_card_intake,
'process.parameter_audit':process.parameter_audit,
'measurements.touchstone':measurements.touchstone,
'measurements.s_compare':measurements.s_compare,
'measurements.compare_samples':measurements.compare_samples,
'measurements.dfm_compare':measurements.dfm_compare,
'measurements.gpu_status':measurements.gpu_status,
'measurements.bus_trace':measurements.bus_trace,
'measurements.accelerated_life':measurements.accelerated_life,
'measurements.photonic_spectrum':measurements.photonic_spectrum,
'measurements.process_device_curves':measurements.process_device_curves,
'evidence.intake_status':evidence.intake_status,
}
REGISTRY=OperationRegistry(OPS)
@_eda_instrument("upgrade090.project.execute")
def execute(operation: 'str',parameters: 'dict[_EDAAny, _EDAAny]') -> '_EDAAny':
    require(type(operation) is str and operation in OPS and type(parameters) is dict,"U090 operation")
    return clean(dict(operation=operation,result=REGISTRY.execute(operation,parameters),scope="Independent bounded reference and authorized evidence intake; no industrial certification"))
