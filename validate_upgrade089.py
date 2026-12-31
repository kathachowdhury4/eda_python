"""Write evidence-gated scoped progress, retaining external and industrial limits."""
import csv,json,sys
from pathlib import Path
from collections import Counter
MAP={
'081-10':('timing.hierarchy_abstract','test_timing','Exhaustive explicit DAG boundary delays, not extracted hierarchical STA'),
'082-08':('timing.lvf_table','test_timing','Typed axis/mean/sigma interpolation; no full Liberty LVF syntax'),
'082-09':('timing.timing_paths','test_timing','Enumerated path maxima vs graph bounds, no PBA slew recalculation'),
'083-07':('timing.legalize','test_timing','Optimal single-site assignment with criticality weights; no multi-height cells/sizing signoff'),
'083-08':('timing.power_grid','test_timing','Rectangular resistor-grid topology and KCL; no extracted routing'),
'083-10':('timing.eco_route','test_timing','Explicit changed nets with other routes held fixed; grid A*, no incremental signoff'),
'084-02':('physical.pattern_spacing','test_physical','Caller pattern tags and rectangle distances; no process deck'),
'084-08':('physical.capacitance_matrix','test_physical','Assembly from supplied mutual capacitances; not geometric field extraction'),
'084-09':('physical.substrate_network','test_physical','Explicit 3D resistor edges, not full foundry substrate extraction'),
'085-03':('physical.nqs_charge','test_physical','First-order delayed single charge, not full NQS compact model'),
'085-07':('physical.noise_correlation','test_physical','Hermitian covariance check, no measured RF noise correlation'),
'085-10':('physical.provenance','test_physical','Hash and declared-license policy gate; no legal verification'),
'089-01':('ams.branch_contributions','test_ams','Restricted current statements with safe arithmetic; no full Verilog-A parser'),
'089-02':('ams.event_rc','test_ams','Exact piecewise continuous RC and threshold events; no AMS language scheduler'),
'089-03':('ams.branch_contributions','test_ams','Branch potential difference and conservative current sum for explicit voltages'),
'089-04':('ams.event_rc','test_ams','Analytical RC crossing localization; no general discontinuities'),
'089-06':('ams.charge_switch','test_ams','Conservative ideal capacitor redistribution; no transistor switching model'),
'089-07':('ams.sampled_clock','test_ams','Given jitter and aperture flags; no probability metastability model'),
'089-08':('ams.rollback_coupling','test_ams','Implicit linear-state step doubling with rollback; no FMU distributed rollback'),
'090-01':('digital.parameters','test_digital','Explicit typed parameters arithmetic and generated names; not SV package parser'),
'090-08':('digital.memory_soundness','test_digital','Interval abstraction soundness for explicit events; no symbolic memory solver'),
'091-02':('digital.at_speed','test_digital','Exhaustive two-pattern single slow transition faults; small gate netlists'),
'091-04':('digital.path_delay','test_digital','Two-vector path sensitization; reconvergent hazard timing not modeled'),
'091-09':('digital.boundary_scan','test_digital','Explicit chain connectivity and BSDL length fragment; no complete BSDL'),
'091-10':('digital.tester_vectors','test_digital','Typed CSV vectors only; no ATE correlation'),
'092-05':('system.thermal_relief','test_system','Raster thermal relief mask; not fabrication geometry signoff'),
'092-07':('qualification.odb_features','test_qualification','Restricted ODB++ line features; not a full manufacturing job roundtrip'),
'093-03':('solver3d.absorbing_guide','test_3d','Scalar guided modal PML propagation and reflection convergence; not vector 3D PML'),
'093-09':('qualification.photonic_connectivity','test_qualification','Connectivity of supplied GDS-extracted Manhattan polygons; not mode-aware optical extraction'),
'095-02':('system.bind_ports','test_system','Typed software component port/interface binding; not full ARXML semantics'),
'095-03':('system.rte_schedule','test_system','Explicit event scheduling; no generated production RTE C code'),
'095-06':('system.uds_session','test_system','Read-only abstract diagnostic sessions/timeouts; not vehicle interoperability'),
'095-08':('system.service_discovery','test_system','Typed offer TTL/version matching; no wire protocol implementation'),
'095-09':('system.virtual_ecu','test_system','Typed virtual state updates on runnable schedule; no compiled ECU binary'),
'096-02':('system.hazard_register','test_system','Explicit assumptions/mitigations and review ordering; not ASIL determination'),
'096-03':('system.independence','test_system','Declared dependency closure; no certified ASIL decomposition'),
'096-09':('system.safety_manual','test_system','Generated manual with tool limitations; not ISO 26262 certified'),
'097-08':('system.packet_cosim','test_system','Packet discrete-event link serialization, not distributed co-simulation transport'),
'098-05':('physical.hot_carrier_fit','test_physical','Synthetic log-linear HCI fit, no measured stress calibration'),
'098-07':('solver3d.cohesive_law','test_3d','Constitutive interface softening and energy check; no spatial crack propagation'),
'100-03':('qualification.dimensions','test_qualification','SI exponent equation checker; not an audit of every family equation'),
'100-05':('qualification.boundary_audit','test_3d','Explicit tetra boundary coverage and initial state audit; not all families'),
'100-06':('qualification.corner_audit','test_qualification','Caller corner uncertainty audit; not actual coverage of every model'),
}
def build(out):
    from eda.upgrade089.project import OPS
    log=Path('reports/upgrade089/regression.log').read_text()
    if not log.rstrip().endswith('OK'):raise RuntimeError('Regression not passing')
    r=json.loads(Path('../../outputs/eda088/EDA_U088_Gap_Register.json').read_text())
    for x in r:
        k=x['id'].removeprefix('N085-')
        if k in MAP:
            op,test,scope=MAP[k];assert op in OPS and x['status']=='Open'
            mod,fn=op.split('.');x.update(status='Scoped progress verified',code=f'eda/upgrade089/{mod}.py::{fn}',evidence=f'{test}; {scope}',grade=None)
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    (out/'EDA_U089_Gap_Register.json').write_text(json.dumps(r,indent=2))
    with (out/'EDA_U089_Gap_Register.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]));w.writeheader();w.writerows(r)
    print(Counter(x['status'] for x in r))
if __name__=='__main__':build(sys.argv[1])
