"""100 capability targets × 10 distinct acceptance obligations, traceable to broad public product scopes.
Unverified obligations are not asserted vendor-specific features or proven missing.
"""
import json,csv,collections
from pathlib import Path
R=Path("reports");scope=json.loads((R/"competitor_scope023.json").read_text())
axes=[
("Algorithm","Implement the computational or design kernel for {c}; demonstrate {f}."),
("Input contract","Enforce typed units, required parameters, valid domain and topology for {f}."),
("Independent benchmark","Compare {f} with an independent analytical, published, or authorized golden reference; numeric grade ≥95 and strict exact/zero checks."),
("Failure containment","Reject malformed, contradictory or out-of-domain inputs for {f}; no partial result may be marked successful."),
("Convergence / refinement","Demonstrate sensitivity to discretization, tolerance, search resolution or workload size for {f}; show stabilization or flag nonconvergence."),
("Invariants","Verify applicable physical conservation, electrical connectivity, logical equivalence or data-integrity invariants for {f}."),
("Variant coverage","Exercise a materially different valid configuration of {f}; retain unique input and output evidence."),
("Project workflow","Integrate {c} into reproducible project setup, execution and results retrieval with explicit scope."),
("Export and provenance","Export useful result artifacts for {c}; reopen/verify schema or hashes and preserve parameter provenance."),
("Scale qualification","Measure wall time, resource consumption and accuracy at realistic larger {f} sizes; disclose hardware and limits.")
]
# Explicitly bounded closures, each supported by currently executed named tests.
closed={}
def mark(cap,indices,src,test):
 for i in indices:closed[(cap,i)]=(src,test)
mark("Cylinder solid",[0,1,2,3,4,5,6,7,8],"eda/cylindrical_mesh.py; eda/engineering_project.py","test_cylindrical_mesh023: test_geometry, test_bad, test_independent_multiphysics, test_step_demo; test_engineering_project023: test_geometry_gate, test_end_to_end")
mark("Annular via solid",[0,1,2,3,4,5,6,7,8],"eda/cylindrical_mesh.py; eda/engineering_project.py","test_cylindrical_mesh023: test_geometry, test_bad, test_independent_multiphysics, test_step_demo; test_engineering_project023: test_end_to_end")
mark("STEP geometry exchange",[0,2,5,6,8],"eda/cylindrical_mesh.py","test_cylindrical_mesh023: test_step_demo; test_engineering_project023: test_end_to_end (OCC cylinder/annulus volume and hash)")
mark("Multi-material conformity",[0,1,2,5,6],"eda/cylindrical_mesh.py; eda/mesh_import.py","test_cylindrical_mesh023: test_geometry, test_multilayer (axial slabs)")
mark("DC current conduction",[0,2,5,6,7],"eda/simulation_project.py; eda/cylindrical_mesh.py","test_cylindrical_mesh023: test_independent_multiphysics, test_multilayer, test_step_demo")
mark("Steady conduction",[0,2,5,6,7],"eda/simulation_project.py; eda/cylindrical_mesh.py","test_cylindrical_mesh023: test_independent_multiphysics, test_step_demo")
mark("Thermal radiation",[0,1,2,3,5,6,7,8],"eda/radiation_thermal_project.py; eda/engineering_project.py","test_radiation_thermal024: test_independent_slab_reference, test_zero_and_convection, test_invalid, test_project_export (gray ambient radiation only)")
mark("Multi-electrode capacitance",[0,1,2,3,5,6,7,8],"eda/electrostatic_project.py; eda/engineering_project.py","test_electrostatic_project023: test_plate_and_series, test_annular_capacitor, test_three_electrodes, test_zero_and_reject; test_engineering_project023: test_end_to_end")
mark("Dielectric multilayer capacitance",[0,1,2,3,5,6],"eda/electrostatic_project.py","test_electrostatic_project023: test_plate_and_series, test_zero_and_reject")
mark("Finite-strain hyperelasticity",[0,1,2,3,5,6,7,8],"eda/nonlinear_structural_project.py","test_nonlinear_structural022: 7 focused tests (committed checkpoint 022); test_coupled_nonlinear023: test_export")
mark("Thermoelastic coupling",[0,1,2,3,5,7,8],"eda/coupled_nonlinear_project.py; eda/nonlinear_structural_project.py","test_coupled_nonlinear023: test_confined_thermal_closed_form, test_export, test_invalid_temperature")
mark("Transient structural dynamics",[0,1,2,3,5,6],"eda/structural_dynamics_project.py","test_structural_dynamics023: test_axial_frequency_independent, test_damped_and_forced, test_free_vibration_energy, test_zero_and_invalid")
mark("Unified engineering project",[0,1,2,3,5,7,8],"eda/engineering_project.py","test_engineering_project023: test_geometry_gate, test_end_to_end (annular electrostatic workflow)")
mark("Artifact provenance",[0,5,8],"eda/engineering_project.py; eda/coupled_nonlinear_project.py","test_engineering_project023: test_end_to_end; test_coupled_nonlinear023: test_export")
mark("Conical taper",[0,1,2,3,4,5,6,7,8],"eda/frustum_mesh.py; eda/engineering_project.py","test_frustum_mesh024: test_affine_field, test_invalid_and_step, test_volume_and_refinement (solid/annular linear taper)")
mark("Full-wave Maxwell",[0,1,2,3,5,6,7,8],"eda/maxwell_cavity_project.py; eda/engineering_project.py","test_maxwell_cavity024: test_reference_and_nullspace, test_dielectric_scaling, test_reject_and_export (closed lossless PEC eigenmode only; driven/open/lossy not implemented)")
mark("Thermal contact",[0,1,2,3,4,5,6,7,8],"eda/thermal_contact_project.py; eda/engineering_project.py","test_thermal_contact024: test_series_resistance, test_three_layers_and_refinement, test_zero_invalid_and_export (matching planar stacked layers)")
external={"Exact compact release","Foundry deck versioning","Hardware correlation","Design rule checks","Package assembly DRC"}
rows=[]
for dnum,d in enumerate(scope["domains"],1):
 for cnum,(cap,fixture) in enumerate(d["items"],1):
  for anum,(axis,template) in enumerate(axes,1):
   gid=f"G{dnum:02d}-{cnum:02d}-{anum:02d}";ev=closed.get((cap,anum-1))
   status="Closed scoped" if ev else "External dependency" if cap in external and anum in (1,3,5,6,7,10) else "Open / verify existing"
   priority="P0" if dnum<=5 and anum in (1,2,3,4,6) else "P1" if dnum<=5 or dnum in (6,8,9) and anum<=4 else "P2"
   baseline="Bounded implementation verified by named tests" if ev else "Authorized release deck or independent physical reference required" if status=="External dependency" else "Candidate acceptance gap; not yet verified in this checkpoint"
   rows.append([gid,d["name"],cap,axis,priority,template.format(c=cap,f=fixture),d["vendor"],status,baseline,ev[0] if ev else d["module"],ev[1] if ev else "", "Scoped numerical verification only" if ev else "Require code and recorded passing evidence before closure"])
assert len(rows)==1000 and len({x[0] for x in rows})==1000 and len({(x[2],x[3]) for x in rows})==1000
# Prioritize 3D first, then other competitor scope; within groups critical first.
priority_rank={"P0":0,"P1":1,"P2":2}
rows.sort(key=lambda x:(int(x[0][1:3])>5,priority_rank[x[4]],x[0]))
header=["Gap ID","Domain","Capability target","Acceptance area","Priority","Closure requirement","Public source key","Status","Finding","Implementation path","Executed evidence","Qualification / next action"]
out={"headers":header,"rows":rows,"sources":[[k,v] for k,v in scope["sources"].items()],"counts":dict(collections.Counter(x[7] for x in rows))}
(R/"competitor_gap_register024.json").write_text(json.dumps(out,indent=2))
with (R/"competitor_gap_register024.csv").open("w",newline="") as f:
 w=csv.writer(f);w.writerow(header);w.writerows(rows)
print(out["counts"])
