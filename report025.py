import csv,json,re
from pathlib import Path
R=Path('reports');s=json.loads((R/'family_grid_4m_validation_025.json').read_text());q=json.loads((R/'grade95_cumulative025.json').read_text());g=json.loads((R/'competitor_gap_register025.json').read_text())
old=list(csv.DictReader((R/'grade95_family_matrix024.csv').open()))
for r in old:
    h=q['by_family'].get(r['family_id'])
    if h:
        r.update(validated_at_95_or_exact=h['passed95'],remaining=10000-h['passed95'],numeric_reference_count=h['graded'],exact_or_zero_reference_count=h['exact_or_zero'],minimum_numeric_grade=h['minimum_grade'])
assert sum(int(r['validated_at_95_or_exact']) for r in old)==s['combined_distinct_validated']
with (R/'grade95_family_matrix025.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(old[0]));w.writeheader();w.writerows(old)
log=(R/'regression025.log').read_text()
m=re.search(r'Ran (\d+) tests in ([\d.]+)s',log);assert m and log.rstrip().endswith('OK'),log[-500:]
focus=(R/'focused025.log').read_text();fm=re.search(r'Ran (\d+) tests in ([\d.]+)s',focus);assert fm and focus.rstrip().endswith('OK'),focus[-500:]
total=s['combined_distinct_validated'];blocked=s['extension_blocked']+3600;unbound=s['original_remaining']-3600;new=s['new_original_distinct_validated']+s['new_extension_distinct_validated']
report=f"""# EDA checkpoint 025 — 3D solver coding and numerical validation

## Cumulative validation
- {total:,}/4,000,000 distinct reference-accepted allocations ({total/40000:.4f}%). New accepted: {new:,} ({s['new_extension_distinct_validated']:,} extension; {s['new_original_distinct_validated']:,} original profile). New extension failures: {s['new_extension_failures']:,}.
- {q['graded']:,} numeric references; {q['zero_or_exact']:,} exact or zero references. Minimum numerical-reference grade {q['minimum_numeric_grade']:.10f}/100, with separate tolerance gates.
- {s['combined_remaining']:,} outstanding = {s['extension_recipe_unvalidated']:,} executable extension slots + {unbound:,} unbound original configurations + {blocked:,} exact named compact-release allocations requiring authorized model decks and independent reference data.
- 382 families have exact numerical reference evidence; 18 research compact families separately have 180,000 reduced-equation passes, excluded from the exact ledger. Mathematical agreement is not manufacturing signoff.

## New implementations
- Frequency-domain elastic harmonic response with Rayleigh damping, complex displacement and power balance (analytical clamped axial bar).
- 3D small-strain J2 elastoplasticity with isotropic hardening and cyclic prescribed displacements, consistent Mandel tangent and independent confined axial stress and plastic-strain checks.
- Sparse generalized structural eigenmodes, consistent mass, mass orthogonality, axial-bar mode assurance and refinement.
- Exact orthogonal box union / offset stack using volume oracle independent of meshing, material partition, Gmsh and STEP, six L-prism field benchmarks.
- 3D frictionless unilateral rigid-plane contact, active set, gap and reaction complementarity, independent axial stop response, open and closed and zero-gap variants.
- Rounded rectangle CAD extrusion with vertical-edge fillets, conforming tetrahedra, exact STEP and chord convergence.
- Current-free linear magnetostatics with prescribed MMF ports and equivalent inductance, energy/flux balance and series-layer reference. No arbitrary coils, losses, saturation or open exterior.
All are bounded engineering workflows, not full industrial qualification; they extend the previous CAD/thermal/EM/structural platform.

## Verification
- Earlier full checkpoint regression: {m.group(1)} tests passed in {m.group(2)} s, zero failures, no reported skips. That run began before the last five new solver/geometry modules.
- Final combined focused checkpoint suite: {fm.group(1)} tests passed in {fm.group(2)} s. This covers all seven new modules with final unified routing; not an additional full regression.
- Fourteen original-profile groups, {s['new_original_distinct_validated']} distinct cases independently checked and replayed; diode prior data verified using its archived SHA and matching input hashes.
- Competitor register: {g['counts']['Closed scoped']} closed scoped, {g['counts']['Open / verify existing']} open or verify existing, {g['counts']['External dependency']} externally dependent. 100 capability targets × 10 acceptance obligations, not 1,000 literal vendor claims or parity certification.

## Qualification boundaries
Not finished: full competitor equivalence, 1,000 closures, all 4M exact releases and foundry/hardware signoff. Remaining executable configurations and original profile bindings must preserve semantic uniqueness and cannot be padded. Proprietary compact releases require authorized inputs. No industrial load-scale, validation lab, process deck or hardware certification is asserted.
"""
(R.parent/'FAMILY_GRID_025.md').write_text(report)
print(report)
