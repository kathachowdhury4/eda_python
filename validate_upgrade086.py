"""Produce traceability for remaining 200 requirements; scoped vs complete gates."""
import json
from pathlib import Path
from eda.upgrade085.open_requirements import open_rows

# Only map demonstrated subfunctions. None of these bounded kernels establishes
# the entire corresponding original industrial requirement by itself.
MAP={
'082-01':('engineering.aocv','test_variation','Rectangular table interpolation; no signoff library'),
'082-02':('engineering.timing_covariance','test_variation','Covariance-aware timing; no calibrated POCV arcs'),
'082-03':('digital.cppr','test_variation','Explicit common prefix, not full routed STA'),
'082-07':('engineering.timing_covariance','test_variation','Gaussian covariance yield'),
'081-08':('digital.pulse_checks','test_formal_and_atpg','Explicit edge checks, no library arc extraction'),
'083-03':('geometry.route','test_physical_checks','Occupied grid A*; no congestion optimizer'),
'083-04':('geometry.route','test_physical_checks','Grid occupancy routing, not foundry spacing'),
'083-05':('geometry.route','test_physical_checks','Layer transition costs; no enclosure deck'),
'084-03':('engineering.color_graph','test_physical_checks','Exact bipartite coloring; no multi-pattern deck'),
'084-04':('engineering.antenna_ratio','test_physical_checks','Cumulative area/limit screen'),
'084-05':('engineering.sliding_density','test_physical_checks','Raster window density rule'),
'086-04':('rf.adaptive_cavity','test_adaptive_maxwell','Actual Nedelec refinement driven by manufactured field reference'),
'087-04':('geometry.heal','test_geometry','Surface vertex cleanup, not complete B-rep recovery'),
'087-07':('geometry.prism','test_geometry','Planar boundary layer prisms'),
'087-08':('geometry.heal','test_geometry','Duplicate/degenerate cleanup and nonmanifold diagnostics'),
'087-10':('fem.adaptive_scalar','test_3d_adaptive_transfer','Imported tetra refinement; no curved CAD convergence'),
'088-01':('fem.electrothermal','test_3d_joule_thermoelastic','Coupled DC electrothermal, not monolithic RF Maxwell'),
'088-02':('fem.electrothermal','test_3d_joule_thermoelastic','One-way thermoelastic with inversion check; no displacement feedback'),
'088-03':('fem.transient','test_transient_constant_and_restart','Adaptive thermal time stepping; fixed source'),
'088-04':('fem.adaptive_scalar','test_3d_adaptive_transfer','Nodal field transfer; no general moving interface'),
'088-05':('scale.large_poisson','test_million_dof','1M structured Poisson reaction DOFs, not arbitrary multiphysics scaling'),
'088-06':('geometry.partition','test_geometry','Partition plus shared node halo map; no distributed exchange'),
'088-07':('fem.transient','test_transient_constant_and_restart','Restart state bound to configuration; tolerance-based agreement'),
'088-09':('fem.scalar','test_3d_manufactured_convergence','Manufactured mesh convergence; not industrial certification'),
'090-03':('digital.four_state','test_formal_and_atpg','Four-state gate logic, not event queue'),
'090-05':('digital.transition_check','test_formal_and_atpg','Explicit FSM product reachability; not SAT backend'),
'090-06':('digital.transition_check','test_formal_and_atpg','Finite-state exact reachability with witness'),
'090-07':('digital.transition_check','test_formal_and_atpg','Mealy state equivalence, no retiming parser'),
'090-09':('digital.four_state','test_formal_and_atpg','X/Z gate truth propagation'),
'091-03':('digital.atpg','test_formal_and_atpg','Exhaustive small combinational stuck-at ATPG'),
'091-05':('digital.atpg','test_formal_and_atpg','Fault accounting and exclusions'),
'091-08':('engineering.march_c','test_vehicle_network','March memory test with stuck-at injection'),
'092-03':('geometry.route','test_physical_checks','Grid route kernel; not differential routing'),
'093-01':('fdtd.run','test_yee_frequency_and_energy','Periodic staggered 3D vector Yee solver; no general boundary'),
'093-04':('engineering.td_modes','test_optics_modes','Scalar weak-guidance cross-section modes'),
'094-01':('tcad.solve','test_tcad_equilibrium_and_conservation','3D one-carrier Gummel Poisson/drift diffusion'),
'094-02':('tcad.solve','test_tcad_equilibrium_and_conservation','SG flux continuity and contact current conservation'),
'094-05':('tcad.bipolar','test_bipolar_srh_auger','Coupled 3D SRH and Auger recombination in normalized units'),
'094-09':('tcad.solve','test_tcad_equilibrium_and_conservation','Damped Gummel iteration; no Newton continuation'),
'095-04':('engineering.timing_deadlines','test_vehicle_network','Rate-monotonic response time with constrained deadlines'),
'095-05':('engineering.com_pack','test_vehicle_network','Little-endian PDU bit packing and overlap checks'),
'096-05':('engineering.fmeda','test_reliability','Failure rates and diagnostic coverage; not assessed FMEDA'),
'096-07':('engineering.march_c','test_vehicle_network','Bounded memory fault injection'),
'097-03':('engineering.tsc_gate','test_vehicle_network','Periodic gate timing; no full TSN protocol'),
'097-07':('engineering.network_schedule','test_vehicle_network','FIFO queue with deterministic packet drops'),
'098-06':('engineering.moisture_slab','test_reliability','Analytical Fick slab uptake, no coupled stress'),
'098-09':('engineering.uncertainty','test_reliability','Linear covariance propagation'),
}
def run(tests_ok,audit_path):
    rows=open_rows();audit=json.loads(Path(audit_path).read_text()) if Path(audit_path).exists() else None
    for r in rows:
        key=r['id'].removeprefix('N085-')
        if key in MAP:
            op,test,limit=MAP[key];r.update(status='Scoped progress verified' if tests_ok else 'Implementation unverified',code='eda/upgrade086/'+op.replace('.','.py::',1),evidence=test+'; '+limit)
        if key in ('100-01','100-02','100-07','100-09') and audit and audit.get('families')==400:
            r.update(status='Scoped progress verified',code='eda/upgrade082/qualification.py',evidence='Fresh historical ledger re-audit; not fresh solver executions or original-profile certification')
    dest=Path('reports/upgrade086');dest.mkdir(parents=True,exist_ok=True)
    counts={s:sum(r['status']==s for r in rows) for s in sorted({r['status'] for r in rows})}
    (dest/'gap_register.json').write_text(json.dumps(rows,indent=2))
    import csv
    with (dest/'gap_register.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=['id','domain','operation','requirement','priority','status','code','evidence'],extrasaction='ignore');w.writeheader();w.writerows(rows)
    summary=dict(counts=counts,tests_ok=tests_ok,fresh_audit=audit is not None,industrial_gaps_fully_closed=0,scope='Mapped sub-capabilities are verified only to declared scope; original industrial acceptance criteria remain open')
    (dest/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--tests-passed',action='store_true');p.add_argument('--audit',default='reports/upgrade086/4m_audit.json');a=p.parse_args();run(a.tests_passed,a.audit)
