# EDA 400-family / 4-million-model checkpoint 020

## Verified configuration catalogue
- Allocation: 400 × 10,000 = 4,000,000 configuration slots, not 4 million independent equations.
- Distinct reference-validated configurations: **3,703,221 (92.580525%)**.
- This checkpoint: 49,475 new extension configurations, all passed strict tolerances and 95 minimum grade where numeric; 160 newly bound original profile configurations, each checked against complete family extension evidence, independently checked and re-executed directly from its generated module.
- Total new 49,635; numeric graded 3,237,463; strict zero or exact 465,758; minimum numeric grade 97.6518725691/100.
- Source registration preserves original immutable BRD allocation identifiers. New original profile sources are delivered as a 160-module overlay, not a replacement for unrelated original modules.
- Original new cases: RC transient workload scale (four solver families); periodic 1D FDTD grid scale; tetrahedral geometry scale; geometric point-healing cluster scale and numerical merge controls. Two initial FDTD reference comparisons used unnecessary exact integer equality against floating-point results; rerun used the established floating metric tolerance and all 160 passed. No prior failed comparison is counted.
- New campaign evidence raw rows are immutable, hashes and uniqueness verified. Original candidate evidence and generated module re-execution evidence are separately provided.
- Remaining 296,779: 94,684 executable extension slots; 22,095 original slots requiring family/profile-specific valid references; 180,000 slots in 18 blocked exact-model families. 382 implemented families have independent scoped reference evidence.

## 3D engineering
Added parametric axis-aligned multi-box union, conforming tetrahedral meshing, exact per-material STEP solid export and CAD/mesh volume roundtrip. Added import of Gmsh 2.2 ASCII physical-tagged linear tetrahedra/triangles or embedded SI JSON, explicit coordinate scale, materials, named surface groups, closed two-manifold exterior and face connectivity checks, sliver quality rejection, provenance. The integrated steady DC/Joule heat/thermal/one-way small-strain mechanical solver supports imported nonrectangular solids; writes actual nodal/cell fields, offline viewer, VTU and hashes.

L-prism independent benchmark (3 mm² cross section, 2 mm length):
- 585 nodes, 2304 positive tetrahedra, minimum mean-ratio 0.75595263.
- Volume 6 mm³; 0.1 V axial applied voltage, 0.3 W dissipated power; peak 301.25 K; 20 nm axial displacement; 1 MPa von Mises stress.
- Six analytical comparisons (volume, electrical potential, power, temperature rise, displacement, von Mises), all above 99.99/100. Mechanical displacement and stress references use zero thermal expansion and zero Poisson ratio so the exact axial solution applies; this is an illustrative manufactured benchmark, not measured package data.
- Seven new import/CAD tests plus prior seven project tests passed. Physically tagged mesh import, CAD export/reimport, invalid mesh rejection, material-overlap rejection, unsupported analytic-reference rejection and VTK/HTML output exercised.

## Limits
Not industrial/foundry-qualified. Gmsh import does not check every possible arbitrary mesh self-intersection; only one face-connected conforming solid, linear tetra, no automatic arbitrary curved CAD meshing, nonlinear material/contact or full Maxwell/CFD coupling in this workflow. 18 families remain blocked pending genuine exact release equations and independent reference decks. Prior independent solver capabilities remain available, not all integrated. Scoped reference agreement is not a whole-platform maturity grade.

Full software regression: Ran 642 tests in 136.669s; all passed with checkpoint-013 evidence supplied.
