# EDA model upgrader — checkpoint 035 (30 December 2026)

## Deliverable status
This is an **incremental source overlay** for EDA source checkpoint 033, not a replacement full distribution. It contains 24 separately implemented EDA candidate kernels, independent references, the 400-family registry, 14 locally executable OR methods, seven mathematical probes, and a separate volumetric 3D electrostatic solver. Extract into the root of the previously delivered 033 source tree, overwriting the workflow file. No model kernel calls its original solver; the original runs only for comparison. The 14-method OR code is actually included, ported from the user's CFD source; NetworkX-dependent functions were replaced by SciPy alternatives. Source hashes are recorded.

## Reproduce
```sh
python -m unittest discover -s tests -p test_upgrade035.py -v
python build_upgrade035.py
```
Use the existing project Python environment and requirements (including mpmath). Workflow request examples:
```json
{"kind":"model_upgrade","project":{"query":"Maxwell"}}
{"kind":"model_upgrade","project":{"family_id":"D04-F07","parameters":{"dt":0.005,"steps":3}}}
```
The 3D volumetric extension uses project keys `extension: electrostatic_volume_3d` and `parameters` containing width, depth, height, er, voltage, and a rectangular 3D charge_density array. Existing sealed workflow output is used. The family catalog distinguishes candidate availability from adoption; runtime comparison evaluates an independent reference and applicable physical probes. Core remains default when no demonstrated improvement; candidates cannot pass based on OR score alone.

## Evidence
- 400 distinct family IDs, 24 independently coded candidates and 376 pending (358 runnable core families + 18 exact-core-blocked families).
- 48 nominal/stress comparisons; all 48 candidate cases pass the bounded 95-grade/reference and physics gates; minimum case grade 99.9934786475. Every implemented family demonstrated improvement on at least one of the stress cases. OR comparison ran in 10 cases where both options were eligible and improvement was present.
- Eight focused unit test methods passed, including 48 parameterized solver subcases, seven mathematical principle probes, 3D convergence, integration and input rejection.
- 3D Poisson arbitrary volumetric charge: 8, 16, 32 interior-grid manufactured-solution convergence, 3.8841%, 0.9624%, 0.24045% relative error. At 32: 34,816 sampled potential nodes, 99.75955 grade, discrete residual 3.81e-14 relative. Rectangular uniform isotropic dielectric only; insulated lateral boundaries, fixed voltage z electrodes.
- The original 4-million-model evidence and prior BRD/gap status are unchanged; the 4M campaign was not repeated for these upgrades. Full new-checkpoint regression is not certified by this focused test record. Neither 400-family closure nor an industry qualification claim is made.
- Grade = 100 * max(0, 1 - relative L2 error). Measures agreed mathematical references on explicit test cases, not certification, industrial process calibration, or full output verification. Applicability guards limit each solver. The 3D volumetric extension is not counted as a 25th direct core upgrade.

## Implementation
- eda/upgrade035/kernels.py: 24 EDA-specific numerical methods, including 4th-order Padé, refined BDF2, implicit Radau, exact matrix state transition, stable difference and tail integration, thermal and Maxwell propagation.
- reference.py: independent high-precision analytical and linear-system references.
- registry.py: family selector, input contracts, output comparison, physical gates, eligibility, core fallback, local OR ranking, workflow integration.
- maths.py: executable scaling, affine superposition, monotone inverse, graph conservation, periodic topology, classical bounded basin search (not quantum), OR consensus.
- or14.py / ormethods.py: local OR14 methods (LPP, NLPP, goal, mixed integer, dynamic, Markov, Monte Carlo, game, queue, assignment, inventory, graph, network, Pareto topology).
- poisson3d.py: volumetric 3D electrostatic Poisson solver using mixed cosine/sine transforms and independent real-space residual.
- reports/upgrade035: family register (CSV and JSON), comparison results, summary, 3D convergence, mathematical rules, and OR provenance.
