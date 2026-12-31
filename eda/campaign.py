"""Curated parameter campaigns, with separate analytic checks and immutable traces.

Each selected family varies one explicitly chosen physical/control parameter in three
distinct synthetic regimes. No process calibration, no automatic arbitrary binding.
"""
from typing import Any as _EDAAny, Iterator as _EDAIterator
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
import math,json,pathlib,collections,hashlib
from .models import MODELS
from .catalog import DATA,hash_value,canonical
from .contracts import validate_record
from .spec import require
from . import __version__
# (parameter, oracle metric, expected formula using the full input). Positive nominal
# parameters only; profile bounds refer to the scoped research scenario, not foundry limits.
CASES={}
def add(fid: '_EDAAny',key: '_EDAAny',metric: '_EDAAny',formula: '_EDAAny',rtol: 'float'=1e-6,atol: 'float'=1e-15) -> None:
    CASES[fid]=(key,metric,formula,rtol,atol)
add("D01-F01","rho","midpoint_v",lambda p:(p["v0"]+p["v1"])/2+p["rho"]*p["length"]**2/(8*p["epsilon"]))
add("D01-F11","n","rate_m3_s",lambda p:(p["n"]*p["p"]-p["ni"]**2)/(p["tau_p"]*(p["n"]+p["n1"])+p["tau_n"]*(p["p"]+p["p1"])))
add("D01-F12","cn","rate_m3_s",lambda p:(p["cn"]*p["n"]+p["cp"]*p["p"])*(p["n"]*p["p"]-p["ni"]**2))
add("D01-F13","b","rate_m3_s",lambda p:p["b"]*(p["n"]*p["p"]-p["ni"]**2))
add("D01-F14","flux","surface_rate",lambda p:p["alpha"]*p["flux"])
add("D01-F19","n","mobility_m2_vs",lambda p:p["mu_min"]+(p["mu_max"]-p["mu_min"])/(1+(p["n"]/p["nref"])**p["alpha"]))
add("D01-F21","field","velocity_m_s",lambda p:p["mu"]*p["field"]/(1+(p["mu"]*p["field"]/p["vsat"])**p["beta"])**(1/p["beta"]))
add("D01-F24","dose","lifetime_s",lambda p:1/(1/p["tau0"]+p["damage_rate"]*p["dose"]),atol=1e-14)
add("D01-F25","alpha","current_a",lambda p:p["initial"]*math.exp(p["alpha"]*p["length"]),atol=1e-14)
add("D02-F01","d","sigma_m",lambda p:math.sqrt(2*p["d"]*p["t"]),atol=1e-14)
add("D02-F04","dose","peak_m3",lambda p:p["dose"]/(math.sqrt(2*math.pi)*p["sigma"]))
add("D02-F08","t","thickness_m",lambda p:(math.sqrt((p["a"]+2*p["x0"])**2+4*p["b"]*p["t"])-p["a"])/2,atol=1e-14)
add("D02-F18","growth","thickness_m",lambda p:p["cycles"]*p["growth"],atol=1e-15)
add("D02-F23","time","remaining_m",lambda p:max(0.,p["initial"]-p["k"]*p["pressure"]*p["speed"]*p["time"]),atol=1e-14)
add("D02-F24","velocity","thickness_m",lambda p:p["initial"]+p["velocity"]*p["time"],atol=1e-15)
add("D03-F01","isat","current_a",lambda p:p["isat"]*math.expm1(p["v"]/(p["n"]*8.617333262145e-5*p["temperature"])),atol=1e-20)
add("D03-F08","beta","drain_a",lambda p:p["beta"]*(p["vgs"]-p["vt"])**2/2*(1+p["lam"]*p["vds"]))
add("D03-F20","idss","drain_a",lambda p:p["idss"]*(1-p["vgs"]/p["vp"])**2)
add("D04-F06","v","final_v",lambda p:p["v"]+(p["x0"]-p["v"])*(1/(1+p["dt"]/(p["r"]*p["c"])))**p["steps"])
add("D04-F07","v","final_v",lambda p:p["v"]+(p["x0"]-p["v"])*((1-p["dt"]/(2*p["r"]*p["c"]))/(1+p["dt"]/(2*p["r"]*p["c"])))**p["steps"])
add("D04-F12","duration","final_v",lambda p:p["v"]+(p["x0"]-p["v"])*math.exp(-p["duration"]/(p["r"]*p["c"])))
add("D04-F18","time","variance_v2",lambda p:1.380649e-23*p["temperature"]/p["capacitance"]*(1-math.exp(-2*p["time"]/(p["resistance"]*p["capacitance"]))),atol=1e-22)
add("D11-F02","period","slack_ns",lambda p:p["period"]-p["arrival"]-p["setup"]-p["uncertainty"])
add("D11-F03","arrival","slack_ns",lambda p:p["arrival"]-p["hold"]-p["uncertainty"])
add("D11-F07","input_slew","slew",lambda p:math.sqrt(p["input_slew"]**2+p["rc_slew"]**2))
add("D12-F01","v","power_w",lambda p:p["alpha"]*p["c"]*p["v"]**2*p["f"])
add("D12-F02","duration","power_w",lambda p:p["peak_current"]*p["duration"]*p["voltage"]*p["rate"]/2)
add("D12-F11","v","energy_j",lambda p:p["c"]*p["v"]**2*p["cycles"]+p["leak"]*p["cycles"]/p["f"],atol=1e-15)
add("D12-F17","current","required_cap_f",lambda p:p["current"]*p["duration"]/p["max_droop"])
add("D13-F01","width","resistance_ohm",lambda p:p["sheet"]*p["length"]/p["width"])
add("D13-F02","radius","resistance_ohm",lambda p:p["rho"]*p["length"]/(math.pi*p["radius"]**2))
add("D13-F03","gap","capacitance_f",lambda p:8.8541878128e-12*p["er"]*p["area"]/p["gap"],atol=1e-20)
add("D13-F09","f","depth_m",lambda p:math.sqrt(p["rho"]/(math.pi*p["mu"]*p["f"])),atol=1e-14)
add("D13-F11","c_mutual","victim_step_v",lambda p:p["aggressor_step"]*p["c_mutual"]/(p["c_mutual"]+p["c_ground"]))
add("D13-F13","load","reflection",lambda p:(p["load"]-p["z0"])/(p["load"]+p["z0"]))
add("D15-F01","width","hot_face_input_w",lambda p:p["width"]*p["depth"]*(p["hot"]-p["cold"])/sum(x["thickness"]/x["conductivity"] for x in p["layers"]),rtol=1e-7)
add("D15-F03","width","hot_face_input_w",lambda p:p["width"]*p["depth"]*(p["hot"]-p["cold"])*p["factors"][2]/sum(x["thickness"]/x["conductivity"] for x in p["layers"]),rtol=1e-7)
add("D15-F04","power","temperature_k",lambda p:p["ambient"]+p["power"]*p["r"]*(1-math.exp(-p["time"]/(p["r"]*p["c"]))))
add("D15-F05","h","resistance_k_w",lambda p:1/(p["h"]*p["area"]))
add("D15-F06","h","heat_w",lambda p:p["h"]*p["area"]*(p["surface"]-p["ambient"]))
add("D15-F07","area","heat_w",lambda p:5.670374419e-8*p["emissivity"]*p["area"]*(p["surface"]**4-p["ambient"]**4))
add("D15-F13","power","junction_k",lambda p:p["ambient"]+p["power"]*p["theta"])
add("D15-F14","delta_t","mean_stress_x_pa",lambda p:-p["young"]*p["alpha"]*p["delta_t"]/(1-2*p["poisson"]),rtol=1e-7)
add("D17-F02","current","current_density_a_m2",lambda p:p["current"]/p["area"])
add("D17-F03","time","delta_v",lambda p:p["coefficient"]*p["time"]**p["exponent"])
add("D17-F05","time","failed_fraction",lambda p:1-math.exp(-(p["time"]/p["eta"])**p["beta"]))
add("D17-F06","t","survival",lambda p:math.exp(-(p["t"]/p["scale"])**p["shape"]))
add("D17-F09","strain_amplitude","cycles",lambda p:.5*(p["strain_amplitude"]/p["ductility"])**(1/p["exponent"]))
add("D17-F13","density","yield_fraction",lambda p:math.exp(-p["density"]*p["area"]))
add("D17-F15","density","yield_fraction",lambda p:(1+p["density"]*p["area"]/p["alpha"])**(-p["alpha"]))
add("D17-F16","width","sigma",lambda p:p["a"]/math.sqrt(p["width"]*p["length"]))
add("D18-F07","width","volume_m3",lambda p:p["width"]*p["depth"]*sum(l["thickness"] for l in p["layers"]),atol=1e-16)
add("D18-F08","width","volume_m3",lambda p:p["width"]*p["depth"]*sum(l["thickness"] for l in p["layers"]),atol=1e-16)
add("D18-F13","thickness","strain",lambda p:p["thickness"]/(2*p["radius"]))
add("D18-F20","length","resistance_ohm",lambda p:p["resistivity"]*p["length"]/(p["width"]*p["thickness"]))
add("D18-F21","length","resistance_ohm",lambda p:p["resistivity"]*p["length"]/(math.pi*p["radius"]**2))
add("D18-F23","tolerance","yield_fraction",lambda p:1-math.exp(-p["tolerance"]**2/(2*p["sigma"]**2)))

# Expanded independently specified analytic fixtures, varying admissible dimensional parameters.
add("D01-F04","time","temperature_k",lambda p:p["lattice"]+(p["initial"]-p["lattice"])*math.exp(-p["time"]/p["tau"]))
add("D01-F05","time","velocity_m_s",lambda p:p["velocity"]*math.exp(-p["time"]/p["tau"]))
add("D01-F08","length","ground_ev",lambda p:(math.pi*1.054571817e-34)**2/(2*p["mass_ratio"]*9.1093837139e-31*p["length"]**2*1.602176634e-19),rtol=.001)
add("D01-F10","left_gamma","transmission",lambda p:4*p["left_gamma"]*p["right_gamma"]/(p["left_gamma"]+p["right_gamma"])**2)
add("D01-F20","bulk","mobility_m2_vs",lambda p:1/(1/p["bulk"]+1/p["acoustic"]+1/p["roughness"]))
add("D02-F05","dose","dose_m2",lambda p:p["dose"])
add("D02-F06","energy","target_energy_ev",lambda p:4*p["mass_ion"]*p["mass_target"]*p["energy"]/(p["mass_ion"]+p["mass_target"])**2)
add("D02-F15","time","thickness_m",lambda p:p["rate"]*p["time"]*math.cos(math.radians(p["angle_deg"])),atol=1e-16)
add("D02-F16","time","thickness_m",lambda p:p["normal_rate"]*p["time"]*math.cos(math.radians(p["angle_deg"]))**p["exponent"],atol=1e-16)
add("D03-F25","g","current_a",lambda p:p["g"]*(p["vp"]-p["vn"])+p["c"]*p["dvdt"])
add("D04-F14","resistance","first_harmonic",lambda p:1/math.sqrt(1+(p["resistance"]*p["capacitance"]*p["omega"])**2))
add("D11-F11","charge","capacitance_f",lambda p:p["charge"]/p["voltage_change"],atol=1e-18)
add("D12-F03","i0","power_w",lambda p:p["i0"]*p["vdd"],atol=1e-16)
add("D12-F08","duration","power_w",lambda p:sum(a==0 and b==1 for a,b in zip(p["trace"],p["trace"][1:]))*p["capacitance"]*p["voltage"]**2/p["duration"])
add("D13-F10","tau","real",lambda p:p["eps_infinity"]+(p["eps_static"]-p["eps_infinity"])/(1+(p["tau"]*p["omega"])**2))
add("D14-F05","length","capacitance_f",lambda p:p["epsilon"]*p["area"]/p["length"],atol=1e-16)
add("D14-F11","distance","green",lambda p:math.exp(-p["k"]*p["distance"])/(2*p["epsilon"]*p["k"]))
add("D14-F14","frequency","resistance_ohm",lambda p:math.sqrt(math.pi*p["frequency"]*p["mu"]/p["conductivity"]))
add("D14-F19","length","coupled_power",lambda p:math.sin(p["kappa"]*p["length"])**2)
add("D15-F10","length","pressure_drop_pa",lambda p:8*p["viscosity"]*p["length"]*p["flow"]/(math.pi*p["radius"]**4))
add("D15-F12","thickness","resistance_k_w",lambda p:(p["thickness"]/p["k"]+p["contact_r_area"])/p["area"])
add("D15-F16","time","stress_pa",lambda p:p["young"]*p["strain"]*math.exp(-p["young"]*p["time"]/p["viscosity"]))
add("D15-F17","time","creep_strain",lambda p:p["a"]*p["stress"]**p["n"]*p["time"])
add("D15-F15","delta_t","stress_x_pa",lambda p:-p["young"][0]*p["alpha"][0]*p["delta_t"]/(1-2*p["poisson"][0]))
add("D15-F18","curvature","edge_deflection_m",lambda p:p["curvature"]*p["length"]**2/8)
# Checkpoint 006: additional physical laws, closed-form digital/ML reference cases.
add("D01-F03","velocity","current_density_a_m2",lambda p:1.602176634e-19*p["velocity"]*p["left"])
add("D01-F15","a","generation_m3_s",lambda p:p["a"]*math.exp(-p["b"]/p["field"])*p["particle_flux"])
add("D01-F16","a","rate",lambda p:p["a"]*p["field"]**p["power"]*math.exp(-p["b"]/p["field"]))
add("D01-F22","nd","ionized_m3",lambda p:p["nd"]/(1+p["degeneracy"]))
add("D01-F23","coefficient","delta_gap_ev",lambda p:p["coefficient"]*math.log(p["doping"]/p["reference_density"]))
add("D02-F11","time","active_m3",lambda p:p["total"]*p["equilibrium_fraction"]*(1-math.exp(-p["rate"]*p["time"])))
add("D02-F12","time","active_m3",lambda p:p["initial"]/(1+2*p["rate"]*p["initial"]*p["time"]))
add("D02-F13","total_atoms","c1",lambda p:p["total_atoms"]/(p["volume1"]+p["partition"]*p["volume2"]))
add("D02-F17","time","thickness_m",lambda p:p["bulk_concentration"]*p["time"]*p["volume_per_molecule"]/(1/p["k_surface"]+1/p["k_mass"]))
add("D02-F19","rate","remaining_m",lambda p:max(0.,p["initial"]-p["rate"]*p["time"]),atol=1e-16)
add("D02-F20","lateral_rate","undercut_m",lambda p:p["lateral_rate"]*p["time"],atol=1e-16)
add("D02-F21","ion_flux","depth_m",lambda p:(p["chemical_rate"]+p["ion_flux"]*p["yield_atoms"]*p["atomic_volume"])*p["time"],atol=1e-16)
add("D02-F22","velocity","interface_m",lambda p:p["initial"]+p["velocity"]*p["time"])
add("D02-F25","sigma","yield_fraction",lambda p:.5*(math.erf((p["upper"]-p["mean"])/(math.sqrt(2)*p["sigma"]))-math.erf((p["lower"]-p["mean"])/(math.sqrt(2)*p["sigma"]))))
add("D03-F03","vbe","collector_a",lambda p:p["alpha_f"]*p["ies"]*math.expm1(p["vbe"]/(8.617333262145e-5*p["temperature"])),atol=1e-20)
add("D04-F09","v","final_v",lambda p:p["v"]*(1-math.exp(-p["duration"]/(p["r"]*p["c"]))),rtol=1e-5)
add("D04-F17","temperature","variance_v2",lambda p:4*1.380649e-23*p["temperature"]*p["resistance"]*(p["f_high"]-p["f_low"]),atol=1e-20)
add("D04-F19","amplitude","fundamental",lambda p:p["linear"]*p["amplitude"]+.75*p["cubic"]*p["amplitude"]**3)
add("D06-F05","hop_ns","latency_ns",lambda p:min(abs(p["src"]-p["dst"]),p["nodes"]-abs(p["src"]-p["dst"]))*p["hop_ns"])
add("D06-F14","bandwidth","attainable_ops",lambda p:min(p["peak_ops"],p["bandwidth"]*p["intensity"]))
add("D07-F19","area","cost",lambda p:sum(v*w for v,w in zip([p["area"],p["delay"],p["wirelength"],p["power"]],p["weights"])))
add("D09-F09","gamma","smooth_wirelength",lambda p:4*p["gamma"]*math.log(2))
add("D09-F10","gamma","smooth_wirelength",lambda p:2*math.tanh(1/p["gamma"]))
add("D10-F18","span","root_to_leaf_length",lambda p:p["span"]/2)
add("D11-F04","release","recovery_slack",lambda p:p["next_clock"]-p["release"]-p["recovery"])
add("D11-F05","multiplier","uncertainty_ns",lambda p:p["deterministic"]+p["multiplier"]*math.sqrt(sum(x*x for x in p["sigmas"])))
add("D11-F06","parent_period","period_ns",lambda p:p["parent_period"]*p["divide"]/p["multiply"])
add("D12-F04","area","power_w",lambda p:p["a"]*p["field"]**2*math.exp(-p["b"]/p["field"])*p["area"]*p["voltage"],atol=1e-16)
add("D12-F06","v","power_w",lambda p:sum(a==0 and b==1 for a,b in zip(p["bits"],p["bits"][1:]))/(len(p["bits"])-1)*p["c"]*p["v"]**2*p["f"],atol=1e-15)
add("D12-F12","frequency","saved_w",lambda p:(p["capacitance"]*(1-p["active_fraction"])-p["overhead_cap"])*p["voltage"]**2*p["frequency"])
add("D12-F13","active_w","average_w",lambda p:p["active_w"]*p["active_fraction"]+p["sleep_w"]*(1-p["active_fraction"])+p["transition_j"]*p["transitions_per_s"])
add("D13-F04","area","capacitance_f",lambda p:p["epsilon"]*p["area"]/p["gap"]+p["perimeter"]*p["edge_per_m"],atol=1e-20)
add("D13-F14","sigma","ber",lambda p:.5*math.erfc((p["high"]-p["low"])/(2*math.sqrt(2)*p["sigma"])),atol=1e-20)
add("D14-F06","a","cutoff_hz",lambda p:299792458/(2*math.sqrt(p["er"]))*math.sqrt((p["m"]/p["a"])**2+(p["n"]/p["b"])**2))
add("D14-F07","a","frequency_hz",lambda p:299792458/(2*math.sqrt(p["er"]))*math.sqrt((p["m"]/p["a"])**2+(p["n"]/p["b"])**2+(p["p"]/p["d"])**2))
add("D14-F08","attenuation","transmission",lambda p:math.exp(-p["attenuation"]*p["thickness"]))
add("D14-F13","voltage","capacitance_f",lambda p:8.8541878128e-12*p["er"]*p["width"]*p["depth"]/p["height"],atol=1e-19)
add("D14-F15","tau","real_epsilon",lambda p:p["einf"]+(p["es"]-p["einf"])/(1+(2*math.pi*p["f"]*p["tau"])**2))
add("D14-F16","wp","real_epsilon",lambda p:p["einf"]-p["wp"]**2/p["omega"]**2)
add("D15-F08","area","heat_w",lambda p:p["area"]*(p["wall_temperature"]-p["fluid_temperature"])/(p["thickness"]/p["k"]+1/p["h"]))
add("D17-F01","j","lifetime_ratio",lambda p:(p["jref"]/p["j"])**p["n"])
add("D17-F04","time","degradation",lambda p:p["coefficient"]*p["field_ratio"]**p["field_exp"]*p["time"]**p["time_exp"])
add("D17-F07","t","survival",lambda p:.5*math.erfc(math.log(p["t"]/p["median"])/(math.sqrt(2)*p["sigma"])))
add("D17-F08","t","lifetime_ratio",lambda p:math.exp(p["ea"]/8.617333262145e-5*(1/p["t"]-1/p["tref"])))
add("D17-F14","density","yield_fraction",lambda p:((1-math.exp(-p["area"]*p["density"]))/(p["area"]*p["density"]))**2)
add("D17-F20","sigma","cp",lambda p:(p["upper"]-p["lower"])/(6*p["sigma"]))
add("D18-F15","length","volume_m3",lambda p:math.pi*((p["drill"]/2+p["plating"])**2-(p["drill"]/2)**2)*p["length"],atol=1e-18)
add("D18-F19","angle","x",lambda p:p["point"][0]*math.cos(math.radians(p["angle"]))+p["translation"][0])
add("D18-F22","radius","total_contact_m2",lambda p:p["rows"]*p["cols"]*math.pi*p["radius"]**2,atol=1e-18)
add("D19-F08","learning_rate","train_rmse",lambda p:(1-p["learning_rate"])**p["trees"])
add("D19-F19","sigma","expected_improvement",lambda p:p["sigma"]/math.sqrt(2*math.pi))
from .campaign008 import register_scalar,STRUCTURED
register_scalar(add)
from .campaign009 import register_scalar as register_scalar009, scaled_fixture_register
register_scalar009(add)
def case009(fid: '_EDAAny',pid: '_EDAAny',fn: '_EDAAny',rtol: '_EDAAny',atol: '_EDAAny') -> None:
    # Preserve all earlier checked bindings and avoid colliding with scalar reference regimes.
    if (fid,pid) not in STRUCTURED and not (fid in CASES and pid in ("P02","P03","P04","P07","P10")):
        STRUCTURED[(fid,pid)]=(fn,rtol,atol)
scaled_fixture_register(case009)
from .campaign009_extra import register as register_extra009
register_extra009(case009)
from .campaign010 import register as register010
from .campaign010_exclusions import EXCLUDED010
def case010(fid: '_EDAAny',pid: '_EDAAny',fn: '_EDAAny',rtol: '_EDAAny',atol: '_EDAAny') -> None:
    if (fid,pid) not in STRUCTURED and (fid,pid) not in EXCLUDED010:
        STRUCTURED[(fid,pid)]=(fn,rtol,atol)
register010(case010,CASES,STRUCTURED,MODELS)
from .campaign010_finite import register as register_finite010
STRUCTURED_SLOTS={}
def finite_case010(fid: '_EDAAny',pid: '_EDAAny',fn: '_EDAAny',rtol: '_EDAAny',atol: '_EDAAny',slots: '_EDAAny'=None) -> None:
    if (fid,pid) not in STRUCTURED and (fid,pid) not in EXCLUDED010:
        STRUCTURED[(fid,pid)]=(fn,rtol,atol)
        if slots is not None:STRUCTURED_SLOTS[(fid,pid)]=frozenset(slots)
register_finite010(finite_case010)
from .campaign010_continuous import register as register_continuous010
register_continuous010(case010,CASES,STRUCTURED)
from .campaign010_integrated import register as register_integrated010
register_integrated010(case010)
from .campaign012 import register as register012
from .campaign012_exclusions import EXCLUDED012
def case012(fid: '_EDAAny',pid: '_EDAAny',fn: '_EDAAny',rtol: '_EDAAny',atol: '_EDAAny') -> None:
    if (fid,pid) not in STRUCTURED and (fid,pid) not in EXCLUDED012:
        STRUCTURED[(fid,pid)]=(fn,rtol,atol)
register012(case012,CASES,STRUCTURED,MODELS)
from .campaign012_logic import register as register_logic012
register_logic012(case012)
from .campaign013 import register as register_reconciled013
from .reconcile015_slots import ALLOWED as ALLOWED_RECONCILED015
def case_reconciled015(fid: '_EDAAny',pid: '_EDAAny',fn: '_EDAAny',rtol: '_EDAAny',atol: '_EDAAny') -> None:
    key=(fid,pid)
    if key in ALLOWED_RECONCILED015 and key not in STRUCTURED and not (fid in CASES and pid in ("P02","P03","P04","P07","P10")):
        STRUCTURED[key]=(fn,rtol,atol)
        STRUCTURED_SLOTS[key]=frozenset(ALLOWED_RECONCILED015[key])
register_reconciled013(case_reconciled015)
from .original_profiles020 import RECIPES as PROFILE_RECIPES020
from .original020_slots import ALLOWED as PROFILE_SLOTS020
for key,slots020 in PROFILE_SLOTS020.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES020[key]
    STRUCTURED_SLOTS[key]=frozenset(slots020)
from .original_profiles021 import RECIPES as PROFILE_RECIPES021
from .original021_slots import ALLOWED as PROFILE_SLOTS021
for key,slots021 in PROFILE_SLOTS021.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES021[key]
    STRUCTURED_SLOTS[key]=frozenset(slots021)
from .original_profiles022 import RECIPES as PROFILE_RECIPES022
from .original022_slots import ALLOWED as PROFILE_SLOTS022
for key,slots022 in PROFILE_SLOTS022.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES022[key]
    STRUCTURED_SLOTS[key]=frozenset(slots022)
from .original_profiles024 import RECIPES as PROFILE_RECIPES024
from .original024_slots import ALLOWED as PROFILE_SLOTS024
for key,slots024 in PROFILE_SLOTS024.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES024[key]
    STRUCTURED_SLOTS[key]=frozenset(slots024)
from .original_profiles025 import RECIPES as PROFILE_RECIPES025
from .original025_slots import ALLOWED as PROFILE_SLOTS025
for key,slots025 in PROFILE_SLOTS025.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES025[key]
    STRUCTURED_SLOTS[key]=frozenset(slots025)
from .original_profiles026 import RECIPES as PROFILE_RECIPES026
from .original026_slots import ALLOWED as PROFILE_SLOTS026
for key,slots026 in PROFILE_SLOTS026.items():
    assert key not in STRUCTURED
    STRUCTURED[key]=PROFILE_RECIPES026[key]
    STRUCTURED_SLOTS[key]=frozenset(slots026)
def structured_eligible(fid: '_EDAAny',pid: '_EDAAny',slot: '_EDAAny') -> '_EDAAny':
    return (fid,pid) in STRUCTURED and ((fid,pid) not in STRUCTURED_SLOTS or slot in STRUCTURED_SLOTS[(fid,pid)])
# Deliberate separated research regimes (not random duplicate variants). Near-nominal
# sensitivity excludes exactly 1.0; P02/P03 exercise lower and upper research regimes.
RANGES={"P02":(.25,.50),"P03":(1.50,2.00),"P04":(.90,1.10),"P10":(.60,.85),"P07":(.93,1.07)}
def multiplier(pid: '_EDAAny',slot: '_EDAAny') -> '_EDAAny':
    require(pid in RANGES and 1<=slot<=20,"Profile or slot")
    lo,hi=RANGES[pid]
    if pid=="P07":
        import random
        return lo+(hi-lo)*(slot-1+random.Random(20261229+slot).random())/20
    return lo+(hi-lo)*(slot-1)/19
@_eda_instrument("campaign.run_case")
def run_case(r: '_EDAAny') -> 'dict[str, _EDAAny]':
    from .reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
    validate_record(r)
    fid=r["family_id"];pid=r["profile_id"];slot=r["configuration_slot"];m=MODELS[fid]
    if structured_eligible(fid,pid,slot):
        factory,rtol,atol=STRUCTURED[(fid,pid)];overrides,expected=factory(m,slot)
        p=m.parameters(overrides);out=m.run(p)
        actual={k:out["metrics"].get(k) for k in expected}
        ok=all(math.isclose(actual[k],e,rel_tol=rtol,abs_tol=atol) if type(e) is float and type(actual[k]) in (int,float) else actual[k]==e for k,e in expected.items())
        checks={k:grade_check(actual[k],e,math.isclose(actual[k],e,rel_tol=rtol,abs_tol=atol) if type(e) is float and type(actual[k]) in (int,float) else actual[k]==e) for k,e in expected.items()}
        key="structured_fixture";metric=list(expected)
    else:
        key,metric,oracle,rtol,atol=CASES[fid];old=m.defaults[key];require(type(old)is float and old>0,"Curated positive parameter")
        new=old*multiplier(pid,slot);p=m.parameters({key:new});out=m.run(p)
        expected=float(oracle(p));actual=out["metrics"][metric];require(math.isfinite(expected) and isinstance(actual,(int,float)) and math.isfinite(actual),"Finite numeric verification")
        ok=math.isclose(actual,expected,rel_tol=rtol,abs_tol=atol)
        checks={metric:grade_check(actual,expected,ok)}
    ok=ok and all(c["passed"] for c in checks.values())
    return {"allocation_id":r["model_allocation_id"],"family_id":fid,"profile_id":pid,"slot":slot,"test_plan":r["configuration_test_plan_id"],"design_id":r["design_id"],"parameter":key,"parameters":p,"parameter_hash":hash_value(p),"metric":metric,"expected":expected,"actual":actual,"rtol":rtol,"atol":atol,"passed":ok,"grade":grade_checks(checks),"minimum_grade_required":MIN_REFERENCE_GRADE,"validation_kind":"synthetic_formula_check","source":"Explicit analytic or constructed reference fixture, not external calibration","scope":m.scope,"solver_revision":__version__,"output_hash":hash_value(out),"qualification":"not_qualified"}

def records() -> '_EDAIterator[_EDAAny]':
    with (DATA/"model_configuration_design_trace.jsonl").open() as f:
        for line in f:
            r=json.loads(line)
            if r["profile_id"]=="P01" and r["configuration_slot"]==1:continue
            if (r["family_id"] in CASES and r["profile_id"] in RANGES) or structured_eligible(r["family_id"],r["profile_id"],r["configuration_slot"]):yield r
@_eda_instrument("campaign.execute")
def execute(path: '_EDAAny') -> 'dict[str, _EDAAny]':
    path=pathlib.Path(path);path.parent.mkdir(parents=True,exist_ok=True);counts=collections.Counter();params=set();family_count=collections.Counter()
    with path.open("w",encoding="utf8") as f:
        for r in records():
            try:
                row=run_case(r);key=(row["family_id"],row["parameter_hash"]);require(key not in params,"Duplicate configuration");params.add(key);counts["passed" if row["passed"] else "failed"]+=1
            except Exception as e:
                row={"allocation_id":r["model_allocation_id"],"family_id":r["family_id"],"passed":False,"error":type(e).__name__+": "+_eda_handled_error(e)};counts["failed"]+=1
            family_count[row["family_id"]]+=1;f.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
    return {"selected_families":len(set(CASES)|{f for f,p in STRUCTURED}),"cases":sum(counts.values()),"passed":counts["passed"],"failed":counts["failed"],"distinct_parameters":len(params),"profiles":RANGES,"execution_per_family":dict(family_count),"evidence_sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"qualification":"synthetic reference only"}
def install(service: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Re-run the controlled campaign; bind only distinct passing cases. Transactional.
    Existing user bindings are preserved; revision-specific mismatches stop the import.
    """
    from .service import now,audit
    rows=[]
    for r in records():
        row=run_case(r);require(row["passed"],"Campaign oracle mismatch: "+row["allocation_id"]);rows.append(row)
    with service.catalog.conn() as db:
        db.execute("BEGIN IMMEDIATE");inserted=0
        for row in rows:
            aid=row["allocation_id"];p=row["parameters"];fid=row["family_id"];ph=row["parameter_hash"];old=db.execute("SELECT id,param_hash,solver_revision FROM bindings WHERE id=? OR (family=? AND param_hash=?)",(aid,fid,ph)).fetchall()
            if old:
                require(len(old)==1 and old[0]["id"]==aid and old[0]["param_hash"]==ph and old[0]["solver_revision"]==__version__,"Binding conflict: "+aid);continue
            reason=f"Curated synthetic {row['profile_id']} regime varying {row['parameter']}; formula checked, no process calibration."
            db.execute("INSERT INTO bindings VALUES(?,?,?,?,?,?,?,?)",(aid,fid,canonical(p),ph,__version__,reason,row["output_hash"],now()));audit(db,"campaign_configuration_bound",aid,dict(parameter_hash=ph,output_hash=row["output_hash"],qualification="not_qualified"));inserted+=1
    return {"checked":len(rows),"inserted":inserted,"already_bound":len(rows)-inserted,"qualification":"not_qualified"}
if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument("--output",type=pathlib.Path,required=True);a=ap.parse_args();s=execute(a.output);print(json.dumps(s,indent=2));raise SystemExit(bool(s["failed"]))
