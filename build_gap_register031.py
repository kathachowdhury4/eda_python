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
mark("Elastoplasticity",[0,1,2,3,5,6,7,8],"eda/elastoplastic_project.py; eda/engineering_project.py","test_elastoplastic025: test_consistent_tangent, test_cyclic_reference, test_invalid_and_export (small strain J2 isotropic hardening/displacement control only)")
mark("Modal analysis",[0,1,2,3,4,5,6,7,8],"eda/modal_project.py; eda/structural_operators.py; eda/engineering_project.py","test_modal025: test_reference_and_refinement, test_density_scaling, test_bad_and_export (clamped linear solid)")
mark("Orthogonal boolean fusion",[0,1,2,3,4,5,6,7,8],"eda/orthogonal_mesh.py; eda/orthogonal_reference.py; eda/engineering_project.py","test_orthogonal_project025: test_union_and_variants, test_project_and_independent_fields, test_bad_overlap")
mark("Layered solid stack",[0,1,2,3,4,5,6],"eda/orthogonal_mesh.py; eda/orthogonal_reference.py","test_orthogonal_project025: test_union_and_variants, test_bad_overlap (offset/layered union with exact per-material volume)")
mark("Frictionless contact",[0,1,2,3,4,5,6,7,8],"eda/frictionless_contact_project.py; eda/engineering_project.py","test_frictionless_contact025: test_closed_and_open, test_zero_gap_and_refinement, test_bad_and_export (rigid planar stop only)")
mark("Curved fillet",[0,1,2,3,4,5,6,7,8],"eda/rounded_rectangle_mesh.py; eda/engineering_project.py","test_rounded_rectangle025: test_independent_volume_and_refinement, test_affine_field, test_bad_and_export (vertical-edge fillet extrusion)")
mark("Magnetostatic extraction",[0,1,2,3,5,6,7,8],"eda/magnetostatic_project.py; eda/engineering_project.py","test_magnetostatic025: test_series_and_energy, test_scaling_and_zero, test_invalid_and_export (current-free linear circuit with imposed MMF; no general coil source)")
mark("Conjugate cooling",[0,1,2,3,4,5,6,7,8],"eda/conjugate_cooling_project.py; eda/engineering_project.py","test_conjugate026: test_reference, test_conjugate_and_refine, test_invalid, test_export (prescribed plug velocity; low Peclet)")
mark("Incompressible Navier-Stokes",[0,1,2,3,4,5,6,7,8],"eda/duct_flow_project.py; eda/engineering_project.py","test_duct_flow026: test_fourier_reference_refinement, test_linear_and_zero, test_invalid_and_export (fully developed laminar rectangular duct; no general pressure-velocity coupling)")
mark("Native layout extrusion",[0,1,2,3,4,5,6,7,8],"eda/polygon_extrusion_mesh.py; eda/engineering_project.py","test_polygon_extrusion026: polygon with holes, exact area/volume, material conformity, refinement, 3D Joule power, STEP/Gmsh and manifest (planar extrusion only)")
mark("Waveguide ports",[0,1,2,3,4,5,6,7,8],"eda/waveguide_project.py; eda/engineering_project.py","test_waveguide026: rectangular TE10 FEM cutoff, refinement, mode assurance, variant, invalid and export (single-mode rectangular guides only)")
mark("S-parameter extraction",[0,1,2,3,5,6,7,8],"eda/waveguide_project.py; eda/engineering_project.py","test_waveguide026: same-section lossless dielectric-layer ABCD, independent single-layer reflection formula, reciprocity and passivity; no general 3D ports")
mark("Full-wave Maxwell",[0,1,2,3,4,5,6,7,8],"eda/maxwell_cavity_project.py; eda/maxwell_driven_project.py; eda/engineering_project.py","test_maxwell_cavity024; test_maxwell_driven026: PEC eigenmode and lossy driven current, independent modal projection, refinement, power balance; no open radiation or PML")
mark("Eddy current",[0,1,2,3,4,5,6,7,8],"eda/eddy_current_project.py; eda/engineering_project.py","test_eddy_current026: single homogeneous slab scalar MQS harmonic diffusion, analytic complex reaction and power, skin-depth frequency sweep/refinement, input rejection and export; no general coils/exterior")
mark('Second-order tetrahedra',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/quadratic_thermal_project.py; eda/engineering_project.py','test_quadratic_thermal027: shared midpoint, exact quadratic slab, affine zero, reject and export (straight-sided scalar P2 only)')
mark('Hexahedral mesh',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/advanced_mesh_project.py; eda/engineering_project.py','test_advanced_mesh027: test_brick_multilayer_and_refinement, test_exports (structured Q1 thermal bricks; positive Gauss Jacobians)')
mark('Anisotropic materials',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/advanced_mesh_project.py; eda/engineering_project.py','test_advanced_mesh027: test_tensor_affine_variants, test_exports (homogeneous SPD thermal tensor; off-diagonal flux)')
mark('Local adaptive refinement',[0, 1, 2, 3, 4, 6, 7, 8],'eda/advanced_mesh_project.py; eda/engineering_project.py','test_advanced_mesh027: test_adaptive_patch, test_exports (affine patch and conforming refinement; not general error convergence)')
mark('Conjugate cooling',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/conjugate_cooling_project.py; eda/pressure_cooling_project.py; eda/engineering_project.py','test_conjugate026; test_pressure_cooling027: flow reference, zero flow, velocity scaling, invalid and export (fully developed laminar layer, low Peclet)')
mark('Imported tetrahedral mesh',[0, 1, 2, 3, 5, 6, 7, 8],'eda/mesh_import.py; eda/simulation_project.py','test_project_import020: l_section_exact, gmsh_roundtrip, bad_mesh, overlap_conflict, bad_gmsh; test_transient_project021: imported_mesh')
mark('Automatic curved mesh',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/cylindrical_mesh.py; eda/frustum_mesh.py; eda/rounded_rectangle_mesh.py','test_cylindrical_mesh023; test_frustum_mesh024; test_rounded_rectangle025 (native cylinder, annulus, taper, vertical fillet only)')
mark('Transient thermal',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/transient_project.py','test_transient_project021: closed_form_and_refinement, pulsed_load, zero_load, heterogeneous_mixed_boundaries, fail_closed, export (transient thermal slab)')
mark('Temperature-dependent Joule heat',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/transient_project.py','test_transient_project021: closed_form_and_refinement, pulsed_load, zero_load, fail_closed, export (temperature-dependent resistivity; adiabatic reference)')
mark('Convection boundary',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/simulation_project.py','test_qualification027: test_robin_series_analytic; test_simulation_project019: test_heterogeneous_mixed_boundaries (planar Robin series)')
mark('DC current conduction',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/simulation_project.py; eda/cylindrical_mesh.py','test_qualification027: test_dc_scaling_and_refinement; test_simulation_project019: test_invalid, test_files_and_hashes; test_cylindrical_mesh023: test_independent_multiphysics')
mark('Steady conduction',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/simulation_project.py; eda/advanced_mesh_project.py; eda/quadratic_thermal_project.py','test_advanced_mesh027: brick multilayer and refinement; test_quadratic_thermal027: exact quadratic and refinement; test_simulation_project019: invalid and files_and_hashes')
mark('Linear elastic solid',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/simulation_project.py','test_qualification027: test_linear_mechanics_scaling; test_simulation_project019: test_analytic_mechanical, test_invalid, test_files_and_hashes (uniaxial small strain; stress/displacement reference)')
mark('Multi-material conformity',[3, 7, 8],'eda/orthogonal_mesh.py; eda/quadratic_thermal_project.py; eda/engineering_project.py','test_orthogonal_project025: test_bad_overlap, test_project_and_independent_fields; test_quadratic_thermal027: test_shared_midpoint, test_export')
mark('Layered solid stack',[7, 8],'eda/orthogonal_mesh.py; eda/engineering_project.py','test_orthogonal_project025: test_project_and_independent_fields (layered union integrated workflow and verified outputs)')
mark('Prism boundary layers',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/mesh_material029.py; eda/engineering_project.py','test_mesh_material029: test_prism_exact_and_refinement; test_exports (graded structured linear wedges, thermal only; independent series flux and volume)')
mark('Temperature-dependent material cards',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/mesh_material029.py; eda/engineering_project.py','test_mesh_material029: test_card_integral_inverse_and_thermal; test_exports (one homogeneous piecewise-linear positive conductivity, exact Kirchhoff transform)')
mark('Mesh partitioning',[0, 1, 2, 3, 5, 6, 7, 8],'eda/mesh_material029.py; eda/engineering_project.py','test_mesh_material029: test_partition_independent_and_halo; test_exports (balanced geometric bisection, independent face oracle; halo plan only, no MPI)')
mark('BRep assembly',[0, 1, 2, 3, 5, 6, 7, 8],'eda/brep_assembly029.py','test_brep029: test_assembly_pose_and_step; test_duplicate_heal_conflict_and_overlap (rigid box/cylinder, exact STEP solids and placement)')
mark('STEP geometry exchange',[1, 3, 7],'eda/brep_assembly029.py; eda/cylindrical_mesh.py','test_brep029: assembly input and overlap gate, exact self-export STEP roundtrip; not arbitrary STEP importer')
mark('CAD healing',[0, 1, 2, 3, 5, 7, 8],'eda/brep_assembly029.py','test_brep029: test_duplicate_heal_conflict_and_overlap (coincident same-material solid deduplication only; no surface gap repair)')
mark('RTL elaboration',[0, 1, 2, 3, 5, 7, 8],'eda/digital_project029.py','test_digital029: test_hierarchy_truth_synthesis_counterexample; test_scan_and_project_export (explicit structural JSON combinational modules, not parameterized HDL)')
mark('Logic synthesis',[0, 1, 2, 5, 7, 8],'eda/digital_project029.py; eda/logic_advanced.py','test_digital029: test_hierarchy_truth_synthesis_counterexample; test_scan_and_project_export (common subexpression sharing; exhaustive truth table; no cell mapping)')
mark('Formal equivalence',[0, 1, 2, 5, 6, 7, 8],'eda/digital_project029.py','test_digital029: test_hierarchy_truth_synthesis_counterexample; test_scan_and_project_export (exhaustive combinational equivalence and counterexample replay)')
mark('Static timing',[0, 1, 2, 6, 7, 8],'eda/digital_project029.py','test_digital029: test_sta_and_timing_event_oracle; test_scan_and_project_export (combinational DAG earliest/latest two corners; setup/hold arithmetic, no library signoff)')
mark('DFT scan insertion',[0, 1, 2, 5, 7, 8],'eda/digital_project029.py; eda/logic_advanced.py','test_digital029: test_scan_and_project_export (explicit chain allocation and shift replay; not scan mux synthesis)')
mark('Gate-level simulation',[0, 1, 2, 3, 5, 6, 7, 8],'eda/digital_project029.py','test_digital029: test_sta_and_timing_event_oracle; test_scan_and_project_export (four-state integer tick inertial model, pulse cancellation)')
mark('DC operating point',[0, 1, 2, 3, 5, 6, 7, 8],'eda/spice_project029.py; eda/circuit_advanced.py','test_spice029: test_dc_ac_and_inductor; test_bad_and_nonlinear_reference; test_noise_and_export (linear RLCVI DC and existing independent Shockley diode fixture)')
mark('Transient circuit',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/spice_project029.py','test_spice029: test_transient_refine_and_rl; test_noise_and_export; test_bad_and_nonlinear_reference (linear RLC backward Euler, zero storage; RC/RL analytical refinement, not general nonlinear DAE)')
mark('AC small-signal',[0, 1, 2, 3, 5, 6, 7, 8],'eda/spice_project029.py','test_spice029: test_dc_ac_and_inductor; test_noise_and_export; test_bad_and_nonlinear_reference (linear circuit complex impedance; frequency variants; no arbitrary nonlinear linearization)')
mark('Noise analysis',[0, 1, 2, 3, 5, 6, 7, 8],'eda/spice_project029.py','test_spice029: test_noise_and_export; test_bad_and_nonlinear_reference (independent resistor Johnson noise and RC transfer; no transistor noise)')
mark('Die placement',[0, 1, 2, 3, 5, 7, 8],'eda/package_layout030.py','test_package030: test_placement_and_keepout; test_export (deterministic rectangular multi-die placement, keepouts and clearance)')
mark('Interposer floorplan',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_placement_and_keepout; test_route_independent_optimum_and_connectivity; test_export (shared outline and discrete routing capacity; no physical pin escape extraction)')
mark('Hybrid bonding',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_array_reference_and_variant; test_export (equal-circle registration and pitch gates, ideal contact geometry)')
mark('TSV array',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_array_reference_and_variant; test_export (parallel cylindrical array density, resistance/conductance; no mutual coupling)')
mark('Redistribution layer routing',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_route_independent_optimum_and_connectivity; test_export (multilayer grid shortest path and site spacing; no process DRC)')
mark('Microbump arrays',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_array_reference_and_variant; test_export (ideal cylindrical bump pitch, contact overlap and electrical continuity model)')
mark('Organic substrate',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_route_independent_optimum_and_connectivity; test_export (discrete layer/via topology and simple RC approximation, no full laminate model)')
mark('Package assembly connectivity',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_route_independent_optimum_and_connectivity; test_export (component extraction against declared terminal nets, no device recognition)')
mark('Global placement',[0, 1, 2, 3, 5, 7, 8],'eda/physical_signoff030.py; eda/physical.py; eda/layout_advanced.py','test_physical030: test_placement_clock_reference; test_project_export (weighted spring placement and row legalization)')
mark('Clock-tree synthesis',[0, 1, 2, 3, 5, 6, 7, 8],'eda/physical_signoff030.py; eda/layout_advanced.py','test_physical030: test_placement_clock_reference; test_project_export (ideal balanced H-tree, uniform delays; no cell library)')
mark('Detailed routing',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py; eda/physical_signoff030.py','test_package030: test_route_independent_optimum_and_connectivity; test_physical030: test_project_export (discrete grid/vias, simple site spacing)')
mark('Power grid analysis',[0, 1, 2, 3, 5, 6, 7, 8],'eda/physical_signoff030.py','test_physical030: test_pdn_reference_power_and_limits; test_project_export (DC IR drop and current density, KCL/power balance)')
mark('Layout versus schematic',[0, 1, 2, 3, 5, 6, 7, 8],'eda/physical_signoff030.py','test_physical030: test_lvs_erc_faults; test_project_export (terminal connectivity partition matching, split/merged nets; no transistor extraction)')
mark('Electrical rule checking',[0, 1, 2, 3, 5, 6, 7, 8],'eda/physical_signoff030.py','test_physical030: test_lvs_erc_faults; test_project_export (single-driver, domains and unconnected checks)')
mark('Parasitic extraction',[0, 1, 2, 3, 5, 6, 7, 8],'eda/package_layout030.py','test_package030: test_route_independent_optimum_and_connectivity; test_export (conductor resistance and parallel plate ground C; no mutual coupling)')
mark('Electromigration',[0, 1, 2, 3, 5, 6, 7, 8],'eda/physical_signoff030.py','test_physical030: test_pdn_reference_power_and_limits; test_project_export (user-supplied current density thresholds; no calibrated lifetime)')
mark('Power integrity',[0, 1, 2, 3, 5, 6, 7, 8],'eda/physical_signoff030.py','test_physical030: test_pdn_reference_power_and_limits; test_project_export (DC droop and current balance; dynamic impedance unverified)')
mark('Signal integrity',[0, 1, 2, 3, 5, 6, 7, 8],'eda/rf_analysis030.py','test_rf030: test_eye_reference_and_exports (single-pole RC waveform and sampled eye opening; no crosstalk/jitter/BER)')
mark('Absorbing boundaries',[0, 1, 2, 3, 4, 6, 7, 8],'eda/field_models030.py','test_fields030: test_coax_reference_and_wave_absorption; test_exports (1D scalar Mur wave boundary; no vector PML)')
mark('RLGC extraction',[0, 1, 2, 3, 5, 6, 7, 8],'eda/field_models030.py','test_fields030: test_coax_reference_and_wave_absorption; test_exports (high-frequency TEM coax skin effect and dielectric loss)')
mark('Harmonic balance',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/rf_analysis030.py','test_rf030: test_hb_linear_and_manufactured_nonlinear; test_eye_reference_and_exports (single-node cubic passive harmonic balance, manufactured Fourier reference)')
mark('RF load pull',[0, 1, 2, 5, 6, 7, 8],'eda/rf_analysis030.py','test_rf030: test_load_pull_and_variation; test_eye_reference_and_exports (resistive load sweep, linear maximum power fixture; no complex nonlinear transistor model)')
mark('Monte Carlo variation',[0, 1, 2, 3, 5, 6, 7, 8],'eda/rf_analysis030.py','test_rf030: test_load_pull_and_variation; test_eye_reference_and_exports (seeded correlated Gaussian passive series resistance, moments and correlation)')
mark('Logic synthesis',[3, 6],'eda/fpga_dft030.py; eda/digital_project029.py','test_fpga030: test_mapping_truth_and_variants; test_scan_mux_and_export (K-LUT mapping, exact equivalence and K range, no vendor device)')
mark('DFT scan insertion',[3, 6],'eda/fpga_dft030.py; eda/digital_project029.py','test_fpga030: test_scan_mux_and_export; test_digital029: test_scan_and_project_export (explicit register bank D mux and functional/reset/shift; no library cells)')
mark('Frictional contact',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/reliability030.py','test_reliability030: test_friction_hysteresis; test_feedback_and_exports (1 DOF Coulomb spring-slider, monotone path subdivision and energy; no 3D contact)')
mark('Fatigue and creep',[0, 1, 2, 5, 6, 7, 8],'eda/reliability030.py','test_reliability030: test_damage_and_lefm_scaling; test_feedback_and_exports (Miner and Norton supplied material coefficients; no calibrated model)')
mark('Fracture mechanics',[0, 1, 2, 3, 6, 7, 8],'eda/reliability030.py','test_reliability030: test_damage_and_lefm_scaling; test_feedback_and_exports (analytic LEFM energy and stress intensity; no numerical crack mesh convergence)')
mark('Circuit-field co-simulation',[0, 1, 2, 3, 4, 5, 6, 7, 8],'eda/reliability030.py','test_reliability030: test_feedback_and_exports (lumped electrothermal resistor feedback, analytic fixed point, not distributed multi-field coupling)')
mark('Turbulent cooling',[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],'eda/cooling_channel031.py','test_cooling031.test_channel_exact_and_refine; test_boiling_balance_and_exports; test_scale031.test_scoped_large_workloads (1D prescribed eddy viscosity planar momentum/heat; not turbulence closure solver)')
mark('Two-phase cooling',[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],'eda/cooling_channel031.py','test_cooling031.test_boiling_balance_and_exports; test_boiling_balance_and_exports; test_scale031.test_scoped_large_workloads (1D saturated homogeneous equilibrium, no slip or pressure drop)')
mark('Fan-out wafer package',[0, 1, 2, 3, 5, 6, 7, 8],'eda/integration031.py; eda/package_layout030.py','test_integration031.test_fanout_reference (two independent optimal planar redistribution paths; endpoint variant and manifest; no process deck)')
mark('Die-to-die channel',[0, 1, 2, 3, 5, 6, 7, 8, 9],'eda/integration031.py','test_integration031.test_matched_link_and_skew; test_mixed_signal_and_export; test_scale031.test_scoped_large_workloads (uncoupled matched two-line delay, loss and skew, no BER/crosstalk)')
mark('Mixed signal co-simulation',[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],'eda/integration031.py','test_integration031.test_mixed_signal_and_export; test_scale031.test_scoped_large_workloads (ZOH RC and sampled Schmitt logic, no general SPICE/HDL synchronization)')
mark('Interactive 3D editor',[0, 1, 2, 3, 5, 6, 7, 8],'eda/project_clients031.py; eda/web.py','test_project_clients031.test_parametric_geometry_run_and_preview; test_engineering_project023.test_geometry_gate; test_end_to_end (server-backed SI dimension editing, no freeform CAD)')
mark('Results visualization',[0, 1, 2, 3, 5, 6, 7, 8],'eda/viewer.py; eda/project_clients031.py','test_wave4.test_viewer_payload; test_linked_viewer_endpoint; test_project_clients031.test_parametric_geometry_run_and_preview; reports/viewer_canvas_test.json (field display, section/orbit and previews, no general plotting certification)')
mark('Simulation batch scheduler',[0, 1, 2, 3, 5, 6, 7, 8],'eda/workflow031.py','test_workflow031.test_atomic_provenance_and_batch (two threads, exact success/fail and cooperative pre-start cancellation; no cluster scheduler)')
mark('Design optimization',[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],'eda/workflow031.py','test_workflow031.test_optimizer_and_surrogate; test_scale031.test_scoped_large_workloads (finite resistance grid and Pareto, 100k candidates)')
mark('AI surrogate',[0, 1, 2, 3, 5, 7, 8, 9],'eda/workflow031.py','test_workflow031.test_optimizer_and_surrogate; test_scale031.test_scoped_large_workloads (degree-limited polynomial fits, independent holdout and inference domain)')
mark('Artifact provenance',[1, 2, 3, 6, 7],'eda/workflow031.py','test_workflow031.test_atomic_provenance_and_batch; test_cooling031.test_boiling_balance_and_exports; test_project_clients031.test_shared_api_and_desktop (SHA256 hashes, mismatch, atomic runs)')
mark('Model library admission',[0, 1, 2, 3, 5, 7, 8],'eda/workflow031.py','test_workflow031.test_reference_admission (immutable version, supplied scalar reference ≥95, fails closed; no formal certification)')
mark('Distributed solver scaling',[0, 1, 2, 3, 4, 5, 6, 7, 8, 9],'eda/decomposition031.py','test_decomposition031.test_halo_and_reference; test_scale_refinement (shared-memory domain-decomposed CG explicit slab halo, four workers, 262144 DOFs, not multi-node)')
mark('API and desktop interoperability',[0, 1, 2, 3, 5, 6, 7, 8],'eda/project_clients031.py; eda/web.py; eda/desktop.py','test_project_clients031.test_shared_api_and_desktop (API vs desktop adapter exact result, token and hash; desktop GUI launch not automated)')
mark('Unified engineering project',[6],'eda/workflow031.py; eda/project_clients031.py','test_project_clients031.test_shared_api_and_desktop; test_parametric_geometry_run_and_preview; diverse local requests with common provenance')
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
(R/"competitor_gap_register031.json").write_text(json.dumps(out,indent=2))
with (R/"competitor_gap_register031.csv").open("w",newline="") as f:
 w=csv.writer(f);w.writerow(header);w.writerows(rows)
print(out["counts"])
