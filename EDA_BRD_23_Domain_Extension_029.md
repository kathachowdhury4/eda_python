# EDA BRD — 23-domain scope extension (Checkpoint 029)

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

- **BRD-EDA-01-01 — Component and pin library with revisions.** Open / verify existing.

- **BRD-EDA-01-02 — Hierarchical schematic capture and netlist generation.** Open / verify existing.

- **BRD-EDA-01-03 — Electrical connectivity and rule checking.** Open / verify existing.

- **BRD-EDA-01-04 — Parametric board/package 2D–3D material stack.** Open / verify existing.

- **BRD-EDA-01-05 — Component placement and routed copper editing.** Open / verify existing.

- **BRD-EDA-01-06 — Design interchange, BOM, cross-probe and undo.** Open / verify existing.

### 02. SPICE

Candidate implementation paths: `eda/circuits.py; eda/circuit_advanced.py; eda/compact_release.py`.

Acceptance basis: Independent RLC and diode references; KCL/KVL; timestep tolerance and deterministic seeded statistics; signed device decks for exact release.

- **BRD-EDA-02-01 — SPICE netlist parser and subcircuits.** Scoped verified. Evidence: test_spice029.test_bad_and_nonlinear_reference; RLCVI literal parser, no subcircuits.

- **BRD-EDA-02-02 — DC operating point and source stepping.** Scoped verified. Evidence: test_spice029.test_dc_ac_and_inductor; test_bad_and_nonlinear_reference; linear MNA and separate Shockley fixture, source stepping remains separate.

- **BRD-EDA-02-03 — AC, transient and noise analyses.** Scoped verified. Evidence: test_spice029.test_dc_ac_and_inductor; test_transient_refine_and_rl; test_noise_and_export; linear RLC and independent resistor noise only.

- **BRD-EDA-02-04 — Nonlinear device models, temperature and parasitics.** Open / verify existing.

- **BRD-EDA-02-05 — Parameter sweep, corners, Monte Carlo and convergence controls.** Open / verify existing.

- **BRD-EDA-02-06 — Mixed-signal and waveform export.** Open / verify existing.

### 03. EM simulation

Candidate implementation paths: `eda/maxwell_cavity_project.py; eda/maxwell_driven_project.py; eda/eddy_current_project.py`.

Acceptance basis: Independent field and mode references; energy balance, mesh convergence, reciprocity and boundary reflection; open-region and arbitrary 3D scope remain to verify.

- **BRD-EDA-03-01 — Electrostatic capacitance and DC conduction.** Open / verify existing.

- **BRD-EDA-03-02 — Magnetostatic inductance and eddy-current loss.** Open / verify existing.

- **BRD-EDA-03-03 — 3D vector Maxwell full-wave solver.** Open / verify existing.

- **BRD-EDA-03-04 — Ports, radiation, PML and absorbing conditions.** Open / verify existing.

- **BRD-EDA-03-05 — Adaptive meshing, anisotropy and dispersive materials.** Open / verify existing.

- **BRD-EDA-03-06 — Field visualization, impedance and multiphysics export.** Open / verify existing.

### 04. RF simulation

Candidate implementation paths: `eda/waveguide_project.py; eda/circuit_advanced.py; eda/wave5_extra.py`.

Acceptance basis: Analytical line/filter references; passive and reciprocal cases; nonlinear power balance and independent measured RF correlation for signoff.

- **BRD-EDA-04-01 — Multiport S-parameters and deembedding.** Open / verify existing.

- **BRD-EDA-04-02 — Transmission lines, waveguides and antenna radiation.** Open / verify existing.

- **BRD-EDA-04-03 — Harmonic balance and periodic steady state.** Open / verify existing.

- **BRD-EDA-04-04 — Noise figure, nonlinear load-pull and compression.** Open / verify existing.

- **BRD-EDA-04-05 — Matching networks, filters and RF system co-simulation.** Open / verify existing.

- **BRD-EDA-04-06 — Frequency sweep, Smith chart and Touchstone exchange.** Open / verify existing.

### 05. Optical simulation

Candidate implementation paths: `eda/wave5_physics.py; eda/maxwell_driven_project.py`.

Acceptance basis: Snell/Fresnel and slab mode references; mesh/wavelength convergence; power conservation; independent optical measurements for qualification.

- **BRD-EDA-05-01 — Ray tracing, reflection, refraction and optical surfaces.** Open / verify existing.

- **BRD-EDA-05-02 — Waveguide eigenmode and effective index.** Open / verify existing.

- **BRD-EDA-05-03 — Frequency/time-domain electromagnetic photonics.** Open / verify existing.

- **BRD-EDA-05-04 — Dispersive and anisotropic optical material models.** Open / verify existing.

- **BRD-EDA-05-05 — Photonic circuit ports, couplers, propagation losses.** Open / verify existing.

- **BRD-EDA-05-06 — Optical–thermal coupling, tolerancing and field export.** Open / verify existing.

### 06. IC design

Candidate implementation paths: `eda/physical.py; eda/asic_fpga_advanced.py; eda/signoff.py`.

Acceptance basis: Netlist consistency, layout rules, extracted RC and reproducible files; authorized PDK and foundry qualification mandatory.

- **BRD-EDA-06-01 — Analog and digital schematic/netlist design.** Open / verify existing.

- **BRD-EDA-06-02 — PCell and standard-cell library management.** Open / verify existing.

- **BRD-EDA-06-03 — Custom IC layout, constraints and hierarchy.** Open / verify existing.

- **BRD-EDA-06-04 — Placement, routing, parasitic extraction.** Open / verify existing.

- **BRD-EDA-06-05 — DRC, LVS and electrical signoff integration.** Open / verify existing.

- **BRD-EDA-06-06 — Tapeout data preparation with versioned PDK.** Open / verify existing.

### 07. VLSI

Candidate implementation paths: `eda/physical.py; eda/digital.py; eda/asic_fpga_advanced.py`.

Acceptance basis: Reference logic, timing/path arithmetic and routing legality; multi-corner and large-scale characterization; foundry clearance external.

- **BRD-EDA-07-01 — Hierarchical SoC partitioning and floorplan.** Open / verify existing.

- **BRD-EDA-07-02 — Technology mapping and sizing.** Open / verify existing.

- **BRD-EDA-07-03 — Placement, CTS and routing.** Open / verify existing.

- **BRD-EDA-07-04 — Multi-corner timing and power closure.** Open / verify existing.

- **BRD-EDA-07-05 — IR drop, electromigration and signal integrity.** Open / verify existing.

- **BRD-EDA-07-06 — Physical verification, ECO and signoff reports.** Open / verify existing.

### 08. FPGA

Candidate implementation paths: `eda/asic_fpga_advanced.py; eda/digital.py`.

Acceptance basis: Truth-table equivalence, legal device resources and timings; actual device-specific bitstream and board tests require authorized device data.

- **BRD-EDA-08-01 — HDL and constraints ingestion.** Open / verify existing.

- **BRD-EDA-08-02 — LUT, carry, RAM and DSP mapping.** Open / verify existing.

- **BRD-EDA-08-03 — Device-aware placement and routing.** Open / verify existing.

- **BRD-EDA-08-04 — Clock domains, timing and resource estimation.** Open / verify existing.

- **BRD-EDA-08-05 — Bitstream generation and programming interface.** Open / verify existing.

- **BRD-EDA-08-06 — Simulation, debug trace and hardware correlation.** Open / verify existing.

### 09. ASIC

Candidate implementation paths: `eda/asic_fpga_advanced.py; eda/physical.py`.

Acceptance basis: Functional equivalence, timing, rule compliance, connectivity and scaling; PDK/foundry release and silicon evidence required.

- **BRD-EDA-09-01 — RTL to gate netlist synthesis.** Open / verify existing.

- **BRD-EDA-09-02 — Standard-cell library and timing/power models.** Open / verify existing.

- **BRD-EDA-09-03 — Floorplan, placement, CTS and route.** Open / verify existing.

- **BRD-EDA-09-04 — DFT and low-power domain integration.** Open / verify existing.

- **BRD-EDA-09-05 — Extraction, multi-corner timing and signoff.** Open / verify existing.

- **BRD-EDA-09-06 — ECO, DRC/LVS and manufacturable database export.** Open / verify existing.

### 10. PCB

Candidate implementation paths: `eda/layout_advanced.py; eda/signoff.py; eda/packaging_advanced.py`.

Acceptance basis: Net connectivity, width/spacing, impedance and thermal references; fabrication and assembly validation external.

- **BRD-EDA-10-01 — Schematic and footprint library.** Open / verify existing.

- **BRD-EDA-10-02 — Layer stackup and differential routing constraints.** Open / verify existing.

- **BRD-EDA-10-03 — Interactive and automatic routing, via and plane management.** Open / verify existing.

- **BRD-EDA-10-04 — Signal integrity, power integrity and thermal coupling.** Open / verify existing.

- **BRD-EDA-10-05 — 3D board/enclosure collision and assembly checks.** Open / verify existing.

- **BRD-EDA-10-06 — Manufacturing and assembly exports, BOM and netlist verification.** Open / verify existing.

### 11. DFT

Candidate implementation paths: `eda/asic_fpga_advanced.py; eda/logic_advanced.py`.

Acceptance basis: Enumerated small-circuit fault oracle, coverage accounting, shift/capture correctness; production tester and cell-library verification external.

- **BRD-EDA-11-01 — Scan chain insertion and stitching.** Open / verify existing.

- **BRD-EDA-11-02 — Stuck-at and transition fault modeling.** Open / verify existing.

- **BRD-EDA-11-03 — ATPG and coverage measurement.** Open / verify existing.

- **BRD-EDA-11-04 — Boundary scan and memory BIST models.** Open / verify existing.

- **BRD-EDA-11-05 — Scan compression and test-mode constraints.** Open / verify existing.

- **BRD-EDA-11-06 — Test vector export and fault replay.** Open / verify existing.

### 12. STA

Candidate implementation paths: `eda/physical.py; eda/asic_fpga_advanced.py`.

Acceptance basis: Independent graph calculations, false/multicycle paths, clock consistency; actual Liberty and foundry signoff correlation external.

- **BRD-EDA-12-01 — Timing graph and Liberty-like data import.** Open / verify existing.

- **BRD-EDA-12-02 — Arrival/required times and setup/hold.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; DAG min/max paths and setup/hold arithmetic.

- **BRD-EDA-12-03 — Clock propagation and generated clocks.** Open / verify existing.

- **BRD-EDA-12-04 — Multi-clock exceptions and timing constraints.** Open / verify existing.

- **BRD-EDA-12-05 — Multi-mode/multi-corner and variation analysis.** Open / verify existing.

- **BRD-EDA-12-06 — Path reporting, incremental ECO and correlation.** Scoped verified. Evidence: test_digital029.test_scan_and_project_export; path report/hash, no incremental ECO.

### 13. RTL

Candidate implementation paths: `eda/digital.py; eda/wave4_digital.py; eda/logic_advanced.py`.

Acceptance basis: Golden small-design traces, reset and X/Z behavior, event-order and elaboration failures; language conformance requires dedicated suites.

- **BRD-EDA-13-01 — Verilog/SystemVerilog/VHDL subset frontends.** Open / verify existing.

- **BRD-EDA-13-02 — Elaboration, parameterization and hierarchy.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; structural JSON hierarchy, no HDL parameterization.

- **BRD-EDA-13-03 — Combinational and sequential simulation.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; combinational gates, sequential simulation not covered.

- **BRD-EDA-13-04 — Event scheduling and four-state semantics.** Scoped verified. Evidence: test_digital029.test_sta_and_timing_event_oracle; four-state integer tick inertial events.

- **BRD-EDA-13-05 — Assertions, coverage and waveform exchange.** Open / verify existing.

- **BRD-EDA-13-06 — Synthesis mapping and regression integration.** Open / verify existing.

### 14. Formal verification

Candidate implementation paths: `eda/sat_miter.py; eda/logic_advanced.py; eda/verification_extensions.py`.

Acceptance basis: Enumerated small-system truth and reachability oracles; verify counterexample and proof completeness within declared bound.

- **BRD-EDA-14-01 — SAT/SMT Boolean reasoning.** Open / verify existing.

- **BRD-EDA-14-02 — Combinational equivalence.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; exhaustive small combinational proof.

- **BRD-EDA-14-03 — Sequential bounded model checking.** Open / verify existing.

- **BRD-EDA-14-04 — Temporal properties and reachability.** Open / verify existing.

- **BRD-EDA-14-05 — Counterexample generation and replay.** Scoped verified. Evidence: test_digital029.test_hierarchy_truth_synthesis_counterexample; exact replay of mismatching vector.

- **BRD-EDA-14-06 — Proof certificate/provenance and abstraction.** Open / verify existing.

### 15. TCAD

Candidate implementation paths: `eda/transport.py; eda/transport_advanced.py; eda/wave4_physics.py; eda/wave5_physics.py`.

Acceptance basis: Analytic Poisson/drift/diffusion fixtures, current/charge conservation and mesh convergence; calibrated process and wafer evidence external.

- **BRD-EDA-15-01 — Process geometry, implantation and diffusion.** Open / verify existing.

- **BRD-EDA-15-02 — Deposition/etch and material interfaces.** Open / verify existing.

- **BRD-EDA-15-03 — Poisson and drift-diffusion carrier transport.** Open / verify existing.

- **BRD-EDA-15-04 — Recombination, mobility, traps and quantum corrections.** Open / verify existing.

- **BRD-EDA-15-05 — Electrothermal device coupling and bias sweeps.** Open / verify existing.

- **BRD-EDA-15-06 — Device extraction, compact calibration and field export.** Open / verify existing.

### 16. ADAS

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Synthetic scenario oracle and deterministic replay; do not claim road-ready safety; authorized sensor data, physical testing and safety case external.

- **BRD-EDA-16-01 — Scenario, road, traffic and environment models.** Open / verify existing.

- **BRD-EDA-16-02 — Sensor geometry and bounded synthetic camera/radar/lidar observations.** Open / verify existing.

- **BRD-EDA-16-03 — Perception interface and sensor fault injection.** Open / verify existing.

- **BRD-EDA-16-04 — Planning/controller interface with bounded scenarios.** Open / verify existing.

- **BRD-EDA-16-05 — Scenario replay, coverage and safety monitor.** Open / verify existing.

- **BRD-EDA-16-06 — Closed-loop vehicle plant and co-simulation reports.** Open / verify existing.

### 17. ECU

Candidate implementation paths: `eda/automotive_simulation.py; eda/native/mil_limiter.c`.

Acceptance basis: Deterministic task/IO traces, faults and timing; target hardware, calibrated inputs and safety validation external.

- **BRD-EDA-17-01 — ECU I/O and software component contracts.** Open / verify existing.

- **BRD-EDA-17-02 — Periodic task scheduling and timing.** Open / verify existing.

- **BRD-EDA-17-03 — State machines and control algorithms.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; bounded discharge limiter, not complete ECU control.

- **BRD-EDA-17-04 — Communication and diagnostics simulation.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; sampled CAN deadline gating, diagnostics not implemented.

- **BRD-EDA-17-05 — Fault handling, reset and watchdog models.** Open / verify existing.

- **BRD-EDA-17-06 — Host SIL, target integration and HIL interfaces.** Open / verify existing.

### 18. VCU

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Independent plant/control references, state transition and boundary oracle; real VCU calibration, hardware and safety validation external.

- **BRD-EDA-18-01 — Vehicle plant and driver-demand model.** Open / verify existing.

- **BRD-EDA-18-02 — Bounded torque/energy request coordination.** Open / verify existing.

- **BRD-EDA-18-03 — State-machine and mode-transition modeling.** Open / verify existing.

- **BRD-EDA-18-04 — Powertrain/BMS/ECU communication.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; battery and bounded controller message timing only.

- **BRD-EDA-18-05 — Fault monitoring and limits in simulation.** Open / verify existing.

- **BRD-EDA-18-06 — Closed-loop scenario replay, MIL/SIL and reports.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; battery-only sampled feedback and native SIL, no full vehicle plant.

### 19. AUTOSAR

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Authorized schema and version fixture; roundtrip graph; generated/runtime conformance and tooling licenses external.

- **BRD-EDA-19-01 — Versioned Classic/Adaptive project metadata.** Open / verify existing.

- **BRD-EDA-19-02 — ARXML component, port and data type import/export.** Open / verify existing.

- **BRD-EDA-19-03 — Runnable and task model.** Open / verify existing.

- **BRD-EDA-19-04 — RTE-like signal/service simulation.** Open / verify existing.

- **BRD-EDA-19-05 — Communication and diagnostic configuration.** Open / verify existing.

- **BRD-EDA-19-06 — Schema validation, traceability and external tool interoperability.** Open / verify existing.

### 20. Battery management modeling

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Analytic constant-current RC and SOC reference; thermal energy and pack current balance; cell/pack calibration and safety testing external.

- **BRD-EDA-20-01 — Equivalent circuit electrical cell model.** Scoped verified. Evidence: test_automotive028.test_battery_analytic_and_refine; first-order isothermal cell and constant-current exact RC.

- **BRD-EDA-20-02 — SOC integration and charge conservation.** Scoped verified. Evidence: test_automotive028.test_battery_analytic_and_refine; test_battery_charge_rest_invalid; charge balance and SOC limits.

- **BRD-EDA-20-03 — Temperature-dependent electrothermal pack behavior.** Open / verify existing.

- **BRD-EDA-20-04 — Cell imbalance, balancing and pack topology.** Open / verify existing.

- **BRD-EDA-20-05 — Estimator calibration and state of health.** Open / verify existing.

- **BRD-EDA-20-06 — Limit-monitoring, fault simulation and traceable reference exports.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; deadline fault and limiter feedback with reference charge balance, no automotive validation.

### 21. SIL

Candidate implementation paths: `eda/native/mil_limiter.c; eda/automotive_simulation.py`.

Acceptance basis: Independent compiled host execution and model equivalence within declared tolerances; target binary/HIL and safety signoff external.

- **BRD-EDA-21-01 — Build reproducible host software artifact.** Open / verify existing.

- **BRD-EDA-21-02 — Native software invocation and typed interfaces.** Scoped verified. Evidence: test_sil028.test_compiled_independent_limiter; host C only.

- **BRD-EDA-21-03 — Shared MIL/SIL test vector execution.** Scoped verified. Evidence: test_sil028.test_compiled_independent_limiter; 1,072 shared vectors.

- **BRD-EDA-21-04 — Numerical and exact trace comparison.** Scoped verified. Evidence: test_sil028.test_compiled_independent_limiter; exact command and inhibit equality for bounded limiter.

- **BRD-EDA-21-05 — Fault injection, coverage and logging.** Open / verify existing.

- **BRD-EDA-21-06 — Versioned binary hash, regression and integration reports.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; compiled binary hash, closed-loop trace and hashed output.

### 22. MIL

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Analytical plant fixtures, model truth table, timestep refinement, deterministic traces and failure gates.

- **BRD-EDA-22-01 — Continuous/discrete plant models.** Open / verify existing.

- **BRD-EDA-22-02 — Discrete controller model and scheduler.** Open / verify existing.

- **BRD-EDA-22-03 — Closed-loop exchange and timestep control.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; fixed sampled one-period-lag battery feedback.

- **BRD-EDA-22-04 — Scenario and boundary-value injection.** Open / verify existing.

- **BRD-EDA-22-05 — Model assertions, reference metrics and coverage.** Scoped verified. Evidence: test_automotive028.test_mil_truth_table_and_export; closed-form battery and controller truth table, limited fixture only.

- **BRD-EDA-22-06 — Repeatable model configuration and result export.** Scoped verified. Evidence: test_automotive028.test_mil_truth_table_and_export; input/results JSON and hashes, independent component workflow only.

### 23. Network simulation

Candidate implementation paths: `eda/automotive_simulation.py`.

Acceptance basis: Independent scheduling oracle, serialization and deadlines; protocol conformance and physical bus correlation require authorized hardware.

- **BRD-EDA-23-01 — CAN priority arbitration and frame scheduling.** Scoped verified. Evidence: test_automotive028.test_can_arbitration_deadline; abstract 11-bit CAN with caller-defined frame duration.

- **BRD-EDA-23-02 — CAN FD, LIN and Ethernet protocol models.** Open / verify existing.

- **BRD-EDA-23-03 — Bus utilization, latency and deadlines.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; abstract CAN response/deadline only.

- **BRD-EDA-23-04 — Errors, retransmission, jitter and fault injection.** Open / verify existing.

- **BRD-EDA-23-05 — ECU message integration and network topology.** Scoped verified. Evidence: test_automotive029.test_network_feedback_plant_and_sil; abstract CAN sensor scheduling and fault gate, not general network topology.

- **BRD-EDA-23-06 — Trace export and repeatable workload comparison.** Open / verify existing.

## Cross-domain end-to-end acceptance scenarios

1. ECAD schematic → SPICE DC/AC/transient → PCB stack and layout → EM/RF extraction → thermal simulation → connectivity and artifact checks.

2. RTL elaboration → formal equivalence → ASIC/FPGA synthesis → placement/routing → DFT → STA → physical rule checks → reproducible export.

3. TCAD process/device simulation → compact extraction → IC schematic → layout and electrical qualification; authorized process and compact decks remain dependent.

4. Optical geometry and material stack → mode/field solve → optical transfer/coupling → thermal coupling → independent reference and export.

5. Battery/vehicle model → sensor/ECU/VCU controller → network timing → MIL execution → compiled SIL comparison → simulation report. 029 adds sampled closed-loop battery/limiter CAN deadline feedback and compiled host SIL; full vehicle dynamics, real protocol and safety qualification remain open.

6. AUTOSAR interface definition → valid ARXML roundtrip → runnable/scheduler/network integration → SIL → independent conformance tests.

## Checkpoint 029 implementation evidence

Checkpoint 028 passed five focused tests. 029 adds graded prism and card thermal FEM, partition plans, rigid BRep and STEP, explicit structural JSON digital workflow, linear RLCVI SPICE subset, and sampled battery/CAN/limiter closed-loop MIL/SIL with independent reference checks. Test sources and named evidence are retained. These scoped verifications do not establish general language conformance, full commercial equivalence, production automotive safety or foundry signoff.

## Closure inventory

138 requirement groups across 23 domains; 27 scoped verified, 111 open/verify existing. The fixed Checkpoint 029 1,000-gap register is at 448 closed scoped, 522 open and 30 external. Do not add the two counts as if they were non-overlapping.

## External qualification gates

Authorized foundry decks, commercial cell libraries, exact compact releases, target FPGA configuration, production ECU binary and AUTOSAR schemas/conformance, road-realistic sensor data, calibrated battery pack/vehicle data, physical measurements and safety qualification are external evidence, not code-only closure.
