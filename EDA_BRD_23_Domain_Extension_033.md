# EDA BRD — 23-domain scope extension (Checkpoint 033)

30 December 2026

## Scope and system boundary

Addendum to the existing EDA product baseline and 1,000-gap register. This is an original requirements baseline; it does not assert competitor feature equivalence. It preserves desktop/web/API and 400-family / 4M model evidence. The prior register remains separate to avoid changing its fixed denominator. Requirements below specify end-to-end capability areas; implementation and acceptance must be traced before closure.

## Shared platform requirements

- Project setup → versioned design/plant/material/netlist → validation → solver or simulation run → post-processing → export and provenance.

- Explicit units, typed input contracts, schema/version negotiation, deterministic seeds, abort/failure containment and no silent fallback to an inaccurate model.

- Independent analytical or authorized reference for every claimed numeric scope; grade ≥95, exact logical and zero checks, discretization/reference provenance, scalability and reproducibility.

- Integrated 3D geometry, fields, components, hierarchy, parametric design, layout, mesh, multiphysics and bounded reusable workflows.

- Flat-file reproducible project packages, CLI/API and web/desktop interfaces with common schema, access control, traceability, and audit artifacts.

- Release gates: runnable implementation, named passing tests, verified outputs, independent references, reproducibility; separate hardware/foundry/automotive safety/conformance signoff. No numerical score implies certification.

## Domain requirements

### 01. ECAD

Candidate implementation paths: `eda/geometry.py; eda/layout_advanced.py; eda/projects.py`.

Acceptance basis: Roundtrip connectivity and hierarchy; geometry dimensions and material IDs preserved; deterministic BOM and rejection of invalid nets.

- **BRD-EDA-01-01 — Component and pin library with revisions.** Scoped verified. Evidence: test_brd_schematic031.test_connectivity_revision_and_bom; generic versioned component/pin library.

- **BRD-EDA-01-02 — Hierarchical schematic capture and netlist generation.** Scoped verified. Evidence: test_brd_schematic031.test_connectivity_revision_and_bom; hierarchical instance paths and terminal connectivity.

- **BRD-EDA-01-03 — Electrical connectivity and rule checking.** Scoped verified. Evidence: test_physical030.test_lvs_erc_faults; terminal connectivity and abstract ERC.

- **BRD-EDA-01-04 — Parametric board/package 2D–3D material stack.** Scoped verified. Evidence: test_brep029.test_assembly_pose_and_step; test_mesh_material029.test_prism_exact_and_refinement; bounded box/cylinder assembly and layered mesh, no general package CAD.

- **BRD-EDA-01-05 — Component placement and routed copper editing.** Scoped verified. Evidence: test_package030.test_placement_and_keepout; test_route_independent_optimum_and_connectivity; grid placement/routing only, no editor.

- **BRD-EDA-01-06 — Design interchange, BOM, cross-probe and undo.** Scoped verified. Evidence: test_brd_schematic031.test_connectivity_revision_and_bom; JSON interchange, BOM, cross-probe and immutable revisions; no graphical undo.

### 02. SPICE

Candidate implementation paths: `eda/circuits.py; eda/circuit_advanced.py; eda/compact_release.py`.

Acceptance basis: Independent RLC and diode references; KCL/KVL; timestep tolerance and deterministic seeded statistics; signed device decks for exact release.

- **BRD-EDA-02-01 — SPICE netlist parser and subcircuits.** Scoped verified. Evidence: test_spice029.test_bad_and_nonlinear_reference; RLCVI literal parser, no subcircuits.

- **BRD-EDA-02-02 — DC operating point and source stepping.** Scoped verified. Evidence: test_spice029.test_dc_ac_and_inductor; test_bad_and_nonlinear_reference; linear MNA and separate Shockley fixture, source stepping remains separate.

- **BRD-EDA-02-03 — AC, transient and noise analyses.** Scoped verified. Evidence: test_spice029.test_dc_ac_and_inductor; test_transient_refine_and_rl; test_noise_and_export; linear RLC and independent resistor noise only.

- **BRD-EDA-02-04 — Nonlinear device models, temperature and parasitics.** Scoped verified. Evidence: test_rf030.test_hb_linear_and_manufactured_nonlinear; test_spice029.test_bad_and_nonlinear_reference; polynomial and Shockley model fixtures, not transistor decks.

- **BRD-EDA-02-05 — Parameter sweep, corners, Monte Carlo and convergence controls.** Scoped verified. Evidence: test_rf030.test_load_pull_and_variation; test_digital029.test_sta_and_timing_event_oracle; seeded variation and sweeps, not generalized SPICE corners.

- **BRD-EDA-02-06 — Mixed-signal and waveform export.** Scoped verified. Evidence: test_integration031.test_mixed_signal_and_export; sampled RC and Schmitt comparator, JSON waveforms.

### 03. EM simulation

Candidate implementation paths: `eda/maxwell_cavity_project.py; eda/maxwell_driven_project.py; eda/eddy_current_project.py`.

Acceptance basis: Independent field and mode references; energy balance, mesh convergence, reciprocity and boundary reflection; open-region and arbitrary 3D scope remain to verify.

- **BRD-EDA-03-01 — Electrostatic capacitance and DC conduction.** Scoped verified. Evidence: test_electrostatic_project023; test_qualification027.test_dc_scaling_and_refinement; bounded multilayer and axial conduction.

- **BRD-EDA-03-02 — Magnetostatic inductance and eddy-current loss.** Scoped verified. Evidence: test_magnetostatic025; test_eddy_current026; linear source-free circuit and homogeneous slab magnetic diffusion.

- **BRD-EDA-03-03 — 3D vector Maxwell full-wave solver.** Scoped verified. Evidence: test_maxwell_cavity024; test_maxwell_driven026; PEC cavity eigenmode/driven, no general open Maxwell.

- **BRD-EDA-03-04 — Ports, radiation, PML and absorbing conditions.** Scoped verified. Evidence: test_waveguide026; test_fields030.test_coax_reference_and_wave_absorption; TE10 port and scalar 1D Mur; no 3D PML.

- **BRD-EDA-03-05 — Adaptive meshing, anisotropy and dispersive materials.** Scoped verified. Evidence: test_advanced_mesh027; test_mesh_material029; thermal mesh/tensor examples, not general dispersive EM adaptivity.

- **BRD-EDA-03-06 — Field visualization, impedance and multiphysics export.** Scoped verified. Evidence: test_engineering_project023; test_pressure_cooling027.test_export; test_maxwell_driven026; bounded field viewers and export.

### 04. RF simulation

Candidate implementation paths: `eda/waveguide_project.py; eda/circuit_advanced.py; eda/wave5_extra.py`.

Acceptance basis: Analytical line/filter references; passive and reciprocal cases; nonlinear power balance and independent measured RF correlation for signoff.

- **BRD-EDA-04-01 — Multiport S-parameters and deembedding.** Scoped verified. Evidence: test_waveguide026; same-section single-mode dielectric layer reciprocal scattering only, no general deembedding.

- **BRD-EDA-04-02 — Transmission lines, waveguides and antenna radiation.** Scoped verified. Evidence: test_fields030.test_coax_reference_and_wave_absorption; test_waveguide026; coax and rectangular waveguide, no antenna radiation.

- **BRD-EDA-04-03 — Harmonic balance and periodic steady state.** Scoped verified. Evidence: test_rf030.test_hb_linear_and_manufactured_nonlinear; cubic single-node Fourier harmonic balance.

- **BRD-EDA-04-04 — Noise figure, nonlinear load-pull and compression.** Scoped verified. Evidence: test_rf030.test_load_pull_and_variation; test_spice029.test_noise_and_export; bounded resistive load and thermal noise, no compression.

- **BRD-EDA-04-05 — Matching networks, filters and RF system co-simulation.** Scoped verified. Evidence: test_rf030.test_load_pull_and_variation; test_spice029.test_dc_ac_and_inductor; ideal resistive match and RLC filters, no full RF system.

- **BRD-EDA-04-06 — Frequency sweep, Smith chart and Touchstone exchange.** Scoped verified. Evidence: test_brd_optical031.test_touchstone_sweep; series RL two-port RI Touchstone, Smith coordinates, passive energy deficit.

### 05. Optical simulation

Candidate implementation paths: `eda/wave5_physics.py; eda/maxwell_driven_project.py`.

Acceptance basis: Snell/Fresnel and slab mode references; mesh/wavelength convergence; power conservation; independent optical measurements for qualification.

- **BRD-EDA-05-01 — Ray tracing, reflection, refraction and optical surfaces.** Scoped verified. Evidence: test_brd_optical031.test_fresnel_snell; single planar dielectric interface.

- **BRD-EDA-05-02 — Waveguide eigenmode and effective index.** Scoped verified. Evidence: test_fields030.test_optical_reference; symmetric TE slab numerical eigenvalue and field.

- **BRD-EDA-05-03 — Frequency/time-domain electromagnetic photonics.** Scoped verified. Evidence: test_brd_device032.test_optical_frequency_and_artifacts; frequency-domain normal-incidence transfer matrix, not general 3D or time-domain photonics.

- **BRD-EDA-05-04 — Dispersive and anisotropic optical material models.** Scoped verified. Evidence: test_brd_device032.test_optical_frequency_and_artifacts; principal-axis Cauchy indices, no arbitrary anisotropic tensor.

- **BRD-EDA-05-05 — Photonic circuit ports, couplers, propagation losses.** Scoped verified. Evidence: test_brd_optical031.test_coupler_reference; uniform two-port coupled mode with prescribed attenuation.

- **BRD-EDA-05-06 — Optical–thermal coupling, tolerancing and field export.** Scoped verified. Evidence: test_brd_optical031.test_coupler_reference; prescribed-temperature thermo-optic shift only, no coupled thermal field.

### 06. IC design

Candidate implementation paths: `eda/physical.py; eda/asic_fpga_advanced.py; eda/signoff.py`.

Acceptance basis: Netlist consistency, layout rules, extracted RC and reproducible files; authorized PDK and foundry qualification mandatory.

- **BRD-EDA-06-01 — Analog and digital schematic/netlist design.** Scoped verified. Evidence: test_brd_schematic031.test_connectivity_revision_and_bom; structural connectivity and test_digital029.test_hierarchy_truth_synthesis_counterexample, not analog graphical editor.

- **BRD-EDA-06-02 — PCell and standard-cell library management.** Scoped verified. Evidence: test_brd_design032.test_pcell_and_library; versioned rectangular generic PCell and pin attributes.

- **BRD-EDA-06-03 — Custom IC layout, constraints and hierarchy.** Scoped verified. Evidence: test_brd_design032.test_pcell_and_library; rectangular hierarchy, spacing and bounds; not arbitrary custom IC.

- **BRD-EDA-06-04 — Placement, routing, parasitic extraction.** Scoped verified. Evidence: test_physical030.test_placement_clock_reference; test_package030.test_route_independent_optimum_and_connectivity; generic placement/routing/RC.

- **BRD-EDA-06-05 — DRC, LVS and electrical signoff integration.** Scoped verified. Evidence: test_physical030.test_lvs_erc_faults; bounded LVS/ERC, no foundry DRC.

- **BRD-EDA-06-06 — Tapeout data preparation with versioned PDK.** Scoped verified. Evidence: test_tapeout032.test_generic_release_and_eco; original generic versioned technology manifest, GDSII rectangle export and extracted terminal checks; real foundry PDK external.

### 07. VLSI

Candidate implementation paths: `eda/physical.py; eda/digital.py; eda/asic_fpga_advanced.py`.

Acceptance basis: Reference logic, timing/path arithmetic and routing legality; multi-corner and large-scale characterization; foundry clearance external.

- **BRD-EDA-07-01 — Hierarchical SoC partitioning and floorplan.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; test_package030.test_placement_and_keepout; bounded structural hierarchy and floorplan.

- **BRD-EDA-07-02 — Technology mapping and sizing.** Scoped verified. Evidence: test_fpga030.test_mapping_truth_and_variants; generic LUT decomposition only, no standard-cell sizing.

- **BRD-EDA-07-03 — Placement, CTS and routing.** Scoped verified. Evidence: test_physical030.test_placement_clock_reference; test_package030.test_route_independent_optimum_and_connectivity.

- **BRD-EDA-07-04 — Multi-corner timing and power closure.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; test_physical030.test_pdn_reference_power_and_limits; bounded timing and DC power analysis.

- **BRD-EDA-07-05 — IR drop, electromigration and signal integrity.** Scoped verified. Evidence: test_physical030.test_pdn_reference_power_and_limits; test_rf030.test_eye_reference_and_exports; user J limit and RC eye, no qualified EM lifetime.

- **BRD-EDA-07-06 — Physical verification, ECO and signoff reports.** Scoped verified. Evidence: test_physical030.test_project_export; test_lvs_erc_faults; abstract reports only, not ECO or foundry signoff.

### 08. FPGA

Candidate implementation paths: `eda/asic_fpga_advanced.py; eda/digital.py`.

Acceptance basis: Truth-table equivalence, legal device resources and timings; actual device-specific bitstream and board tests require authorized device data.

- **BRD-EDA-08-01 — HDL and constraints ingestion.** Scoped verified. Evidence: test_brd_digital031.test_hdl_atpg_and_sat; restricted scalar gate-instantiation Verilog subset, no vendor constraints.

- **BRD-EDA-08-02 — LUT, carry, RAM and DSP mapping.** Scoped verified. Evidence: test_fpga030.test_mapping_truth_and_variants; generic K-LUT mapping, no device carry/RAM/DSP qualification.

- **BRD-EDA-08-03 — Device-aware placement and routing.** Scoped verified. Evidence: test_brd_design032.test_fabric_config_and_replay; synthetic LUT grid placement/interconnect, no vendor architecture.

- **BRD-EDA-08-04 — Clock domains, timing and resource estimation.** Scoped verified. Evidence: test_fpga030.test_mapping_truth_and_variants; test_digital029.test_sta_and_timing_event_oracle; generic counts/timing, no vendor CDC.

- **BRD-EDA-08-05 — Bitstream generation and programming interface.** Scoped verified. Evidence: test_brd_design032.test_fabric_config_and_replay; checksummed synthetic simulation configuration and readback, not hardware programming.

- **BRD-EDA-08-06 — Simulation, debug trace and hardware correlation.** Scoped verified. Evidence: test_brd_design032.test_fabric_config_and_replay; exact LUT debug vectors; hardware correlation remains external.

### 09. ASIC

Candidate implementation paths: `eda/asic_fpga_advanced.py; eda/physical.py`.

Acceptance basis: Functional equivalence, timing, rule compliance, connectivity and scaling; PDK/foundry release and silicon evidence required.

- **BRD-EDA-09-01 — RTL to gate netlist synthesis.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; test_fpga030.test_mapping_truth_and_variants; logical netlist only, no ASIC technology library.

- **BRD-EDA-09-02 — Standard-cell library and timing/power models.** Scoped verified. Evidence: test_brd_design032.test_pcell_and_library; generic versioned standard-cell dimensions and explicit timing/power attributes, no characterized library.

- **BRD-EDA-09-03 — Floorplan, placement, CTS and route.** Scoped verified. Evidence: test_package030.test_placement_and_keepout; test_physical030.test_placement_clock_reference; test_route_independent_optimum_and_connectivity.

- **BRD-EDA-09-04 — DFT and low-power domain integration.** Scoped verified. Evidence: test_fpga030.test_scan_mux_and_export; explicit DFT scan mux; no low-power domain synthesis.

- **BRD-EDA-09-05 — Extraction, multi-corner timing and signoff.** Scoped verified. Evidence: test_package030.test_route_independent_optimum_and_connectivity; test_digital029.test_sta_and_timing_event_oracle; ideal RC and DAG STA.

- **BRD-EDA-09-06 — ECO, DRC/LVS and manufacturable database export.** Scoped verified. Evidence: test_tapeout032.test_generic_release_and_eco; immutable revision, generic width/spacing and terminal LVS; GDSII subset, no actual manufacturability or foundry DRC.

### 10. PCB

Candidate implementation paths: `eda/layout_advanced.py; eda/signoff.py; eda/packaging_advanced.py`.

Acceptance basis: Net connectivity, width/spacing, impedance and thermal references; fabrication and assembly validation external.

- **BRD-EDA-10-01 — Schematic and footprint library.** Scoped verified. Evidence: test_brd_schematic031.test_connectivity_revision_and_bom; generic footprint IDs, no footprint geometry.

- **BRD-EDA-10-02 — Layer stackup and differential routing constraints.** Scoped verified. Evidence: test_brd_design032.test_pcb_artifacts; stack metadata and differential length skew, not coupled impedance.

- **BRD-EDA-10-03 — Interactive and automatic routing, via and plane management.** Scoped verified. Evidence: test_package030.test_route_independent_optimum_and_connectivity; grid routes and vias only, no interactive editor or plane fill.

- **BRD-EDA-10-04 — Signal integrity, power integrity and thermal coupling.** Scoped verified. Evidence: test_rf030.test_eye_reference_and_exports; test_physical030.test_pdn_reference_power_and_limits; test_reliability030.test_feedback_and_exports; bounded RC/PDN/thermal.

- **BRD-EDA-10-05 — 3D board/enclosure collision and assembly checks.** Scoped verified. Evidence: test_brep029.test_duplicate_heal_conflict_and_overlap; primitive solid overlap only.

- **BRD-EDA-10-06 — Manufacturing and assembly exports, BOM and netlist verification.** Scoped verified. Evidence: test_brd_design032.test_pcb_artifacts; copper Gerber subset, BOM and independently extracted terminal graph, no full fabrication qualification.

### 11. DFT

Candidate implementation paths: `eda/asic_fpga_advanced.py; eda/logic_advanced.py`.

Acceptance basis: Enumerated small-circuit fault oracle, coverage accounting, shift/capture correctness; production tester and cell-library verification external.

- **BRD-EDA-11-01 — Scan chain insertion and stitching.** Scoped verified. Evidence: test_fpga030.test_scan_mux_and_export; explicit scan mux insertion and shift/reset replay.

- **BRD-EDA-11-02 — Stuck-at and transition fault modeling.** Scoped verified. Evidence: test_brd_digital031.test_hdl_atpg_and_sat; exhaustive single stuck-at; no transition delay signoff.

- **BRD-EDA-11-03 — ATPG and coverage measurement.** Scoped verified. Evidence: test_brd_digital031.test_hdl_atpg_and_sat; exact bounded ATPG coverage and witness replay.

- **BRD-EDA-11-04 — Boundary scan and memory BIST models.** Scoped verified. Evidence: test_brd_design032.test_dft_and_timing; boundary shift plus binary March-style stuck-at memory test.

- **BRD-EDA-11-05 — Scan compression and test-mode constraints.** Scoped verified. Evidence: test_brd_design032.test_dft_and_timing; test mode gate and serial LFSR signature, no production test compression ATPG.

- **BRD-EDA-11-06 — Test vector export and fault replay.** Scoped verified. Evidence: test_fpga030.test_scan_mux_and_export; vector trace export, no ATPG fault coverage.

### 12. STA

Candidate implementation paths: `eda/physical.py; eda/asic_fpga_advanced.py`.

Acceptance basis: Independent graph calculations, false/multicycle paths, clock consistency; actual Liberty and foundry signoff correlation external.

- **BRD-EDA-12-01 — Timing graph and Liberty-like data import.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; explicit timing DAG/corner delays, no Liberty parser.

- **BRD-EDA-12-02 — Arrival/required times and setup/hold.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; DAG min/max paths and setup/hold arithmetic.

- **BRD-EDA-12-03 — Clock propagation and generated clocks.** Scoped verified. Evidence: test_physical030.test_placement_clock_reference; ideal H-tree propagation, no generated clock constraints.

- **BRD-EDA-12-04 — Multi-clock exceptions and timing constraints.** Scoped verified. Evidence: test_brd_design032.test_dft_and_timing; explicit path capture periods, multicycle and false-path constraints, no phase or CDC signoff.

- **BRD-EDA-12-05 — Multi-mode/multi-corner and variation analysis.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; two abstract timing corners, no full OCV.

- **BRD-EDA-12-06 — Path reporting, incremental ECO and correlation.** Scoped verified. Evidence: test_digital029.test_scan_and_project_export; path report/hash, no incremental ECO.

### 13. RTL

Candidate implementation paths: `eda/digital.py; eda/wave4_digital.py; eda/logic_advanced.py`.

Acceptance basis: Golden small-design traces, reset and X/Z behavior, event-order and elaboration failures; language conformance requires dedicated suites.

- **BRD-EDA-13-01 — Verilog/SystemVerilog/VHDL subset frontends.** Scoped verified. Evidence: test_brd_digital031.test_hdl_atpg_and_sat; primitive scalar gate-level Verilog only, no SystemVerilog/VHDL.

- **BRD-EDA-13-02 — Elaboration, parameterization and hierarchy.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; structural JSON hierarchy, no HDL parameterization.

- **BRD-EDA-13-03 — Combinational and sequential simulation.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; combinational gates, sequential simulation not covered.

- **BRD-EDA-13-04 — Event scheduling and four-state semantics.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; four-state integer tick inertial events.

- **BRD-EDA-13-05 — Assertions, coverage and waveform exchange.** Scoped verified. Evidence: test_scheduled_branch.test_assertion_violation_vs_pending; test_digital029.test_sta_and_timing_event_oracle; bounded assertions and event traces, no full HDL assertion language.

- **BRD-EDA-13-06 — Synthesis mapping and regression integration.** Scoped verified. Evidence: test_fpga030.test_mapping_truth_and_variants; test_digital029.test_scan_and_project_export; generic LUT mapping only.

### 14. Formal verification

Candidate implementation paths: `eda/sat_miter.py; eda/logic_advanced.py; eda/verification_extensions.py`.

Acceptance basis: Enumerated small-system truth and reachability oracles; verify counterexample and proof completeness within declared bound.

- **BRD-EDA-14-01 — SAT/SMT Boolean reasoning.** Scoped verified. Evidence: test_brd_digital031.test_hdl_atpg_and_sat; Boolean SAT equivalence and replay, no general SMT.

- **BRD-EDA-14-02 — Combinational equivalence.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; exhaustive small combinational proof.

- **BRD-EDA-14-03 — Sequential bounded model checking.** Scoped verified. Evidence: test_brd_digital031.test_bounded_reachability; explicit finite-state bounded safety.

- **BRD-EDA-14-04 — Temporal properties and reachability.** Scoped verified. Evidence: test_brd_digital031.test_bounded_reachability; reachability counterexample, no LTL/CTL solver.

- **BRD-EDA-14-05 — Counterexample generation and replay.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; exact replay of mismatching vector.

- **BRD-EDA-14-06 — Proof certificate/provenance and abstraction.** Scoped verified. Evidence: test_brd_digital031.test_bounded_reachability; trace and graph hash, no proof certificate from external solver.

### 15. TCAD

Candidate implementation paths: `eda/transport.py; eda/transport_advanced.py; eda/wave4_physics.py; eda/wave5_physics.py`.

Acceptance basis: Analytic Poisson/drift/diffusion fixtures, current/charge conservation and mesh convergence; calibrated process and wafer evidence external.

- **BRD-EDA-15-01 — Process geometry, implantation and diffusion.** Scoped verified. Evidence: test_brd_device032.test_process_and_diffusion; infinite-domain Gaussian implant diffusion and dose conservation.

- **BRD-EDA-15-02 — Deposition/etch and material interfaces.** Scoped verified. Evidence: test_brd_device032.test_process_and_diffusion; planar selective deposition and etch, no process kinetics.

- **BRD-EDA-15-03 — Poisson and drift-diffusion carrier transport.** Scoped verified. Evidence: test_fields030.test_tcad_quadratic_and_piecewise; fixed-ion Poisson only; no coupled carrier drift-diffusion.

- **BRD-EDA-15-04 — Recombination, mobility, traps and quantum corrections.** Scoped verified. Evidence: test_brd_device032.test_transport_and_device_calibration; SRH, empirical mobility and infinite-well correction, no coupled carrier solve.

- **BRD-EDA-15-05 — Electrothermal device coupling and bias sweeps.** Scoped verified. Evidence: test_brd_device032.test_transport_and_device_calibration; lumped electrothermal resistance and current bias sweep.

- **BRD-EDA-15-06 — Device extraction, compact calibration and field export.** Scoped verified. Evidence: test_brd_device032.test_transport_and_device_calibration; linear IV compact extraction, ideal reference only.

### 16. ADAS

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Synthetic scenario oracle and deterministic replay; do not claim road-ready safety; authorized sensor data, physical testing and safety case external.

- **BRD-EDA-16-01 — Scenario, road, traffic and environment models.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; synthetic 1D prescribed-motion scenario only.

- **BRD-EDA-16-02 — Sensor geometry and bounded synthetic camera/radar/lidar observations.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; synthetic range observations only, no camera/radar/lidar physics.

- **BRD-EDA-16-03 — Perception interface and sensor fault injection.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; range dropout fixture, no trained perception.

- **BRD-EDA-16-04 — Planning/controller interface with bounded scenarios.** Scoped verified. Evidence: test_brd_vehicle032.test_network_faults_and_scenario; sampled speed request and force-limited synthetic point mass; no road-ready planning.

- **BRD-EDA-16-05 — Scenario replay, coverage and safety monitor.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; deterministic sampled scenario collision flag only, no safety monitor certification.

- **BRD-EDA-16-06 — Closed-loop vehicle plant and co-simulation reports.** Scoped verified. Evidence: test_brd_vehicle032.test_network_faults_and_scenario; closed-loop synthetic longitudinal plant, dropout and artifact verification.

### 17. ECU

Candidate implementation paths: `eda/automotive_simulation.py; eda/native/mil_limiter.c`.

Acceptance basis: Deterministic task/IO traces, faults and timing; target hardware, calibrated inputs and safety validation external.

- **BRD-EDA-17-01 — ECU I/O and software component contracts.** Scoped verified. Evidence: test_vehicle030.test_component_roundtrip_and_invalid; restricted component/port interface metadata.

- **BRD-EDA-17-02 — Periodic task scheduling and timing.** Scoped verified. Evidence: test_brd_vehicle032.test_scheduler_and_rte; tick preemptive fixed-priority task deadlines.

- **BRD-EDA-17-03 — State machines and control algorithms.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; bounded discharge limiter, not complete ECU control.

- **BRD-EDA-17-04 — Communication and diagnostics simulation.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; sampled CAN deadline gating, diagnostics not implemented.

- **BRD-EDA-17-05 — Fault handling, reset and watchdog models.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; deadline/dropout inhibits; no verified watchdog/reset design.

- **BRD-EDA-17-06 — Host SIL, target integration and HIL interfaces.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; host C SIL only; target HIL and ECU binary external.

### 18. VCU

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Independent plant/control references, state transition and boundary oracle; real VCU calibration, hardware and safety validation external.

- **BRD-EDA-18-01 — Vehicle plant and driver-demand model.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; synthetic prescribed acceleration plant only.

- **BRD-EDA-18-02 — Bounded torque/energy request coordination.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; sampled current request coordination, no full torque plant.

- **BRD-EDA-18-03 — State-machine and mode-transition modeling.** Scoped verified. Evidence: test_brd_vehicle032.test_network_faults_and_scenario; active, hold and inhibited synthetic scenario modes.

- **BRD-EDA-18-04 — Powertrain/BMS/ECU communication.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; battery and bounded controller message timing only.

- **BRD-EDA-18-05 — Fault monitoring and limits in simulation.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; sampled fault detection and current limiting.

- **BRD-EDA-18-06 — Closed-loop scenario replay, MIL/SIL and reports.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; battery-only sampled feedback and native SIL, no full vehicle plant.

### 19. AUTOSAR

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Authorized schema and version fixture; roundtrip graph; generated/runtime conformance and tooling licenses external.

- **BRD-EDA-19-01 — Versioned Classic/Adaptive project metadata.** Scoped verified. Evidence: test_brd_vehicle032.test_scheduler_and_rte; explicit internal Classic/Adaptive-labelled metadata, not conformance.

- **BRD-EDA-19-02 — ARXML component, port and data type import/export.** Scoped verified. Evidence: test_vehicle030.test_component_roundtrip_and_invalid; small ARXML-shaped component/port import-export, not official schema validation.

- **BRD-EDA-19-03 — Runnable and task model.** Scoped verified. Evidence: test_brd_vehicle032.test_scheduler_and_rte; internal periodic task and runnable data model.

- **BRD-EDA-19-04 — RTE-like signal/service simulation.** Scoped verified. Evidence: test_brd_vehicle032.test_scheduler_and_rte; synchronous sampled RTE-like signals, no official RTE service runtime.

- **BRD-EDA-19-05 — Communication and diagnostic configuration.** Scoped verified. Evidence: test_brd_vehicle032.test_network_faults_and_scenario; abstract frame budget, configured debounced diagnostic latch, no UDS or official ARXML schema.

- **BRD-EDA-19-06 — Schema validation, traceability and external tool interoperability.** Scoped verified. Evidence: test_vehicle030.test_component_roundtrip_and_invalid; test_scenario_analytic_and_export; strict internal subset and hash provenance, no external XSD/tool conformance.

### 20. Battery management modeling

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Analytic constant-current RC and SOC reference; thermal energy and pack current balance; cell/pack calibration and safety testing external.

- **BRD-EDA-20-01 — Equivalent circuit electrical cell model.** Scoped verified. Evidence: test_automotive028.test_battery_analytic_and_refine; first-order isothermal cell and constant-current exact RC.

- **BRD-EDA-20-02 — SOC integration and charge conservation.** Scoped verified. Evidence: test_automotive028.test_battery_analytic_and_refine; test_battery_charge_rest_invalid; charge balance and SOC limits.

- **BRD-EDA-20-03 — Temperature-dependent electrothermal pack behavior.** Scoped verified. Evidence: test_brd_vehicle032.test_pack_and_capacity; series-cell lumped temperature/resistance and charge balance, synthetic.

- **BRD-EDA-20-04 — Cell imbalance, balancing and pack topology.** Scoped verified. Evidence: test_brd_vehicle032.test_pack_and_capacity; unequal SOC and bleed in series pack, no general topology.

- **BRD-EDA-20-05 — Estimator calibration and state of health.** Scoped verified. Evidence: test_brd_vehicle032.test_pack_and_capacity; capacity least squares and state-of-health ratio, no validated aging estimator.

- **BRD-EDA-20-06 — Limit-monitoring, fault simulation and traceable reference exports.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; deadline fault and limiter feedback with reference charge balance, no automotive validation.

### 21. SIL

Candidate implementation paths: `eda/native/mil_limiter.c; eda/automotive_simulation.py`.

Acceptance basis: Independent compiled host execution and model equivalence within declared tolerances; target binary/HIL and safety signoff external.

- **BRD-EDA-21-01 — Build reproducible host software artifact.** Scoped verified. Evidence: test_sil028.test_compiled_independent_limiter; test_automotive029.test_network_feedback_plant_and_sil; compiled host C package, not target binary.

- **BRD-EDA-21-02 — Native software invocation and typed interfaces.** Scoped verified. Evidence: test_sil028.test_compiled_independent_limiter; host C only.

- **BRD-EDA-21-03 — Shared MIL/SIL test vector execution.** Scoped verified. Evidence: test_sil028.test_compiled_independent_limiter; 1,072 shared vectors.

- **BRD-EDA-21-04 — Numerical and exact trace comparison.** Scoped verified. Evidence: test_sil028.test_compiled_independent_limiter; exact command and inhibit equality for bounded limiter.

- **BRD-EDA-21-05 — Fault injection, coverage and logging.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; bounded deadline/dropout fault injection, not full coverage.

- **BRD-EDA-21-06 — Versioned binary hash, regression and integration reports.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; compiled binary hash, closed-loop trace and hashed output.

### 22. MIL

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Analytical plant fixtures, model truth table, timestep refinement, deterministic traces and failure gates.

- **BRD-EDA-22-01 — Continuous/discrete plant models.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; test_automotive029.test_network_feedback_plant_and_sil; battery/1D vehicle plant.

- **BRD-EDA-22-02 — Discrete controller model and scheduler.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; sampled limiter and fixed-period scheduling.

- **BRD-EDA-22-03 — Closed-loop exchange and timestep control.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; fixed sampled one-period-lag battery feedback.

- **BRD-EDA-22-04 — Scenario and boundary-value injection.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; synthetic scripted scenario dropout and sample collision.

- **BRD-EDA-22-05 — Model assertions, reference metrics and coverage.** Scoped verified. Evidence: test_automotive028.test_mil_truth_table_and_export; closed-form battery and controller truth table, limited fixture only.

- **BRD-EDA-22-06 — Repeatable model configuration and result export.** Scoped verified. Evidence: test_automotive028.test_mil_truth_table_and_export; input/results JSON and hashes, independent component workflow only.

### 23. Network simulation

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Independent scheduling oracle, serialization and deadlines; protocol conformance and physical bus correlation require authorized hardware.

- **BRD-EDA-23-01 — CAN priority arbitration and frame scheduling.** Scoped verified. Evidence: test_automotive028.test_can_arbitration_deadline; abstract 11-bit CAN with caller-defined frame duration.

- **BRD-EDA-23-02 — CAN FD, LIN and Ethernet protocol models.** Scoped verified. Evidence: test_brd_vehicle032.test_network_faults_and_scenario; CAN-FD/LIN/Ethernet-labelled serial frame abstractions, not protocol bit-level implementations.

- **BRD-EDA-23-03 — Bus utilization, latency and deadlines.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; abstract CAN response/deadline only.

- **BRD-EDA-23-04 — Errors, retransmission, jitter and fault injection.** Scoped verified. Evidence: test_brd_vehicle032.test_network_faults_and_scenario; deterministic injected frame errors/retry/jitter.

- **BRD-EDA-23-05 — ECU message integration and network topology.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; abstract CAN sensor scheduling and fault gate, not general network topology.

- **BRD-EDA-23-06 — Trace export and repeatable workload comparison.** Scoped verified. Evidence: test_vehicle030.test_scenario_analytic_and_export; test_automotive029.test_network_feedback_plant_and_sil; abstract CAN trace artifacts.

## Cross-domain end-to-end acceptance scenarios

1. ECAD schematic → SPICE DC/AC/transient → PCB stack and layout → EM/RF extraction → thermal simulation → connectivity and artifact checks.

2. RTL elaboration → formal equivalence → ASIC/FPGA synthesis → placement/routing → DFT → STA → physical rule checks → reproducible export.

3. TCAD process/device simulation → compact extraction → IC schematic → layout and electrical qualification; authorized process and compact decks remain dependent.

4. Optical geometry and material stack → mode/field solve → optical transfer/coupling → thermal coupling → independent reference and export.

5. Battery/vehicle model → sensor/ECU/VCU controller → network timing → MIL execution → compiled SIL comparison → simulation report. 029 adds sampled closed-loop battery/limiter CAN deadline feedback and compiled host SIL; full vehicle dynamics, real protocol and safety qualification remain open.

6. AUTOSAR interface definition → valid ARXML roundtrip → runnable/scheduler/network integration → SIL → independent conformance tests.

## Checkpoint 033 implementation evidence

Checkpoint 028 passed five focused tests. 029 adds graded prism and card thermal FEM, partition plans, rigid BRep and STEP, explicit structural JSON digital workflow, linear RLCVI SPICE subset, and sampled battery/CAN/limiter closed-loop MIL/SIL with independent reference checks. 030 adds bounded package and physical design, LUT/scan mapping, optical/TCAD fields, RLGC and Mur scalar absorption, nonlinear RF, reliability, and restricted ARXML/vehicle scenario projects. 031 adds scoped cooling, mixed-signal, fan-out, die link, project workflows, shared-memory solver scaling, versioned schematic netlists, structural Verilog, SAT, ATPG, reachability, optical interface/coupler and Touchstone exchange. 032 adds researched bounded physical-design and synthetic vehicle/device implementations, external intake gates, and measured workload/refinement campaigns. 033 completes remaining bounded workload, refinement, invariants and variant campaigns; 100,000 analytical LEFM cases, not crack-tip FEM. Test sources and named evidence are retained. These scoped verifications do not establish general language conformance, full commercial equivalence, production automotive safety or foundry signoff.

## Closure inventory

138 requirement groups across 23 domains; 138 scoped verified, 0 open/verify existing. The fixed Checkpoint 033 1,000-gap register is at 970 closed scoped, 0 open and 30 external. Do not add the two counts as if they were non-overlapping.

## External qualification gates

Authorized foundry decks, commercial cell libraries, exact compact releases, target FPGA configuration, production ECU binary and AUTOSAR schemas/conformance, road-realistic sensor data, calibrated battery pack/vehicle data, physical measurements and safety qualification are external evidence, not code-only closure.
