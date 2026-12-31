"""Evidence-gated U088 gap register; scoped progress is not industrial closure."""
import csv,json,sys
from pathlib import Path
MAP={
'081-02':('timing.cdc_reconvergence','test_timing','Explicit DAG/domain inputs; no extracted CDC tool netlist'),
'081-03':('timing.exceptions','test_timing','Explicit async groups, no complete SDC interpreter'),
'081-04':('timing.exceptions','test_timing','Explicit endpoint pairs; no full exception provenance chain'),
'081-05':('timing.exceptions','test_timing','Explicit multicycle derivation; no SDC parser'),
'081-09':('timing.latch_borrow','test_timing','Single latch window; no full latch STA'),
'082-05':('timing.delay_tail','test_timing','Empirical sample quantile; no LVF path distribution'),
'082-06':('timing.spatial_delay','test_timing','Linear explicit spatial derates, not extracted signoff'),
'082-10':('timing.matched_timing','test_timing','Caller matched comparison; no independent routed reference'),
'083-01':('interop.lef_macros','test_interop','Subset macro/OBS roundtrip only'),
'083-02':('interop.def_fixed','test_interop','Fixed instance/orientation syntax subset; no full pin grammar'),
'083-06':('timing.balanced_clock_tree','test_timing','Geometric balanced tree; no Liberty/routing signoff'),
'083-09':('board.density_fill','test_board','Raster greedy fill; no process deck or mask geometry'),
'084-06':('interop.compare_netlists','test_interop','Canonical explicit flattened netlists; no layout extraction'),
'085-02':('physics.leakage_fit','test_device_calibration','Fit to supplied data; test synthetic, no foundry measurements'),
'085-04':('physics.electrothermal_device','test_device_calibration','Lumped analytic feedback, no distributed TCAD'),
'085-06':('physics.ionization_fit','test_device_calibration','Impact ionization law fit, no breakdown I-V coupling'),
'085-09':('physics.trap_recovery','test_device_calibration','Recovery law, not calibrated stress data'),
'086-01':('rf.multimode','test_multimode','Propagating modal ports in uniform rectangular guide, not open radiation/PML'),
'086-08':('rf.radiated_power','test_radiated_power','Prescribed point-current dipole power benchmark, no solved antenna currents'),
'086-09':('rf.multimode','test_multimode','Uniform guide multimode transmission; no arbitrary transition'),
'089-09':('interop.hierarchy','test_interop','Typed explicit hierarchy only; no analog event/netlist elaboration'),
'090-02':('interop.hierarchy','test_interop','Explicit hierarchical instance expansion; no SV generate compiler'),
'091-06':('interop.gf2_decompress','test_interop','GF(2) given matrix application; no compression synthesis'),
'092-01':('board.stackup','test_board','Layer/material data model; no interactive editor'),
'092-02':('board.differential_pair','test_board','Given paths constraint checking, not router'),
'092-04':('board.coax_via','test_board','Coaxial approximation, not extracted full-wave transition'),
'092-06':('board.bend_strain','test_board','Pure bending approximation, no nonlinear laminate analysis'),
'092-08':('board.drill_alignment','test_board','Explicit coordinates checking; no Gerber import'),
'092-09':('interop.bom','test_interop','Provided manufacturer/revision data, no external lifecycle lookup'),
'093-05':('physics.optical_bend','test_optical_bend','Paraxial bend propagation power conservation; no measured bend loss'),
'094-03':('physics.high_field_mobility','test_device_calibration','Saturation law tested, no process calibration'),
'094-06':('physics.density_gradient','test_device_calibration','3D discrete correction, no self-consistent device solve'),
'094-07':('physics.ionization_fit','test_device_calibration','Regression on synthetic coefficient data; no avalanche transport'),
'095-01':('interop.arxml','test_interop','XML structural roundtrip; no full AUTOSAR schema version validation'),
'096-01':('systems.safety_trace','test_systems','Explicit requirement-test ID trace, no external safety audit'),
'096-04':('systems.fmea','test_systems','Provided failure/effect links and RPN, no ISO assessment'),
'096-08':('systems.memory_isolation','test_systems','Static memory overlap; no execution scheduling isolation'),
'097-01':('systems.canfd_duration','test_systems','Bit-budget approximation, no arbitration waveform'),
'097-02':('systems.lin_schedule','test_systems','Explicit jitter schedule only'),
'097-05':('systems.transport_segments','test_systems','Basic fragmentation/reassembly, no complete J1939 state machine'),
'097-06':('systems.static_bus_schedule','test_systems','Static slots, no full FlexRay protocol'),
'097-09':('systems.packet_fault_replay','test_systems','Deterministic packet faults; no physical network integration'),
'098-01':('physics.em_fit','test_device_calibration','Synthetic Black-law fitting; no actual stress test'),
'098-02':('physics.viscoplastic_cycle','test_reliability','1D constitutive cycle, no spatial solder joint life'),
'098-04':('physics.trap_recovery','test_device_calibration','Empirical law, no process calibration'),
'098-08':('physics.vibration_damage','test_reliability','Narrowband PSD, no measured broadband fatigue'),
}
def build(out):
    log=Path('reports/upgrade088/regression_final.log').read_text()
    if not log.rstrip().endswith('OK'):raise RuntimeError('Regression evidence not passing')
    from eda.upgrade088.project import OPS
    rows=json.loads(Path('reports/upgrade087/gap_register.json').read_text())
    for row in rows:
        key=row['id'].removeprefix('N085-')
        if key not in MAP:continue
        op,test,scope=MAP[key]
        assert op in OPS and row['status']=='Open'
        mod,func=op.split('.')
        row.update(status='Scoped progress verified',code=f'eda/upgrade088/{mod}.py::{func}',evidence=f'{test}; {scope}',grade=None)
    from collections import Counter
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with (out/'EDA_U088_Gap_Register.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (out/'EDA_U088_Gap_Register.json').write_text(json.dumps(rows,indent=2))
    print(Counter(r['status'] for r in rows))
if __name__=='__main__':build(sys.argv[1])
