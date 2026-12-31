"""Public typed dispatch, explicit allowlist and bounded output."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from ..spec import require,clean
from ..architecture import OperationRegistry
from . import rf,digital,interconnect,mesh,semiconductor,vehicle,control,thermal
GROUPS={
"RF network":(rf,["s_to_z","z_to_s","renormalize","chain_cascade","deembed","mixed_mode","passivity","rollett","group_delay","tdr"]),
"Digital verification":(digital,["gray_encode","gray_decode","secded_encode","secded_decode","crc8","min_cut_capacity","clock_uncertainty","fifo_depth","synchronizer_mtbf","assign_scan_chains"]),
"Interconnect and signoff":(interconnect,["dc_grid","ladder_elmore","coupled_cap_delay","decap_droop","black_lifetime_ratio","transmission_step","differential_skew","via_parallel","pdn_impedance","eye_jitter"]),
"3D geometry and fields":(mesh,["tetra_quality","barycentric","affine_gradient","tetra_flux","stress_transform","periodic_cell_tensor","von_mises","principal_stresses","mesh_boundary","plane_section"]),
"Semiconductor and photonics":(semiconductor,["depletion_junction","debye_length","semiconductor_diffusion","mos_body_effect","subthreshold_swing","fresnel_air","bragg_reflectance","ring_transfer","photodiode_noise","thermal_rc_foster"]),
"Automotive and embedded":(vehicle,["can_bit_budget","can_response","lin_checksum","battery_coulomb","battery_thevenin","thermal_derating","brake_distance","bicycle_yaw","motor_efficiency","watchdog_schedule"]),
"Controls and AMS":(control,["zoh","controllability","observability","lyapunov","lqr","kalman_scalar","pid_antiwindup","lead_lag_response","fir_response","quantization_snr"]),
"Thermal and structural reliability":(thermal,["thermal_network","radiation_equilibrium","parallel_thermal_resistance","thermal_mismatch","beam_buckling","modal_frequencies","fatigue_damage","weibull_failure","arrhenius_acceleration","warpage_curvature"]),
}
OPS={name:(domain,getattr(module,name)) for domain,(module,names) in GROUPS.items() for name in names}
REGISTRY=OperationRegistry({name:pair[1] for name,pair in OPS.items()})
@_eda_instrument("upgrade085.project.execute")
def execute(operation: 'str',parameters: 'dict[_EDAAny, _EDAAny]') -> 'dict[str, _EDAAny]':
    require(type(operation) is str and operation in OPS and type(parameters) is dict,"Unknown typed operation")
    return {"operation":operation,"domain":OPS[operation][0],"result":clean(REGISTRY.execute(operation,parameters)),"scope":"U085 bounded engineering capability; not industrial signoff"}
