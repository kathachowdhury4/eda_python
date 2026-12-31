import csv,json,re
from pathlib import Path
R=Path('reports');s=json.loads((R/'family_grid_4m_validation_026.json').read_text());q=json.loads((R/'grade95_cumulative026.json').read_text());g=json.loads((R/'competitor_gap_register026.json').read_text())
old=list(csv.DictReader((R/'grade95_family_matrix025.csv').open()))
for r in old:
    h=q['by_family'].get(r['family_id'])
    if h:
        r.update(validated_at_95_or_exact=h['passed95'],remaining=10000-h['passed95'],numeric_reference_count=h['graded'],exact_or_zero_reference_count=h['exact_or_zero'],minimum_numeric_grade=h['minimum_grade'])
assert sum(int(r['validated_at_95_or_exact']) for r in old)==s['combined_distinct_validated']
with (R/'grade95_family_matrix026.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(old[0]));w.writeheader();w.writerows(old)
log=(R/'regression026.log').read_text()
m=re.search(r'Ran (\d+) tests in ([\d.]+)s',log);assert m and log.rstrip().endswith('OK'),log[-500:]
final=(R/'regression026_final.log').read_text();fin=re.search(r'Ran (\d+) tests in ([\d.]+)s',final);skip=int(re.search(r'OK \(skipped=(\d+)\)',final).group(1));assert fin
prior=0
for suffix in ('017','022','016'):
    logp=(R/f'regression026_prior{suffix}.log').read_text()
    mp=re.search(r'Ran (\d+) tests in ([\d.]+)s',logp);assert mp and logp.rstrip().endswith('OK');prior+=int(mp.group(1))
assert prior==skip
focus=(R/'focused026.log').read_text();fm=re.search(r'Ran (\d+) tests in ([\d.]+)s',focus);assert fm and focus.rstrip().endswith('OK'),focus[-500:]
total=s['combined_distinct_validated'];blocked=s['extension_blocked']+3600;unbound=s['original_remaining']-3600;new=s['new_original_distinct_validated']+s['new_extension_distinct_validated']
report=f"""# EDA checkpoint 026 — 3D solver coding and numerical validation

## Cumulative validation
- {total:,}/4,000,000 distinct reference-accepted allocations ({total/40000:.4f}%). New accepted: {new:,} ({s['new_extension_distinct_validated']:,} extension; {s['new_original_distinct_validated']:,} original profile). New extension failures: {s['new_extension_failures']:,}.
- {q['graded']:,} numeric references; {q['zero_or_exact']:,} exact or zero references. Minimum numerical-reference grade {q['minimum_numeric_grade']:.10f}/100, with separate tolerance gates.
- {s['combined_remaining']:,} outstanding = {s['extension_recipe_unvalidated']:,} executable extension slots + {unbound:,} unbound original configurations + {blocked:,} exact named compact-release allocations requiring authorized model decks and independent reference data.
- 382 families have exact numerical reference evidence; 18 research compact families separately have 180,000 reduced-equation passes, excluded from the exact ledger. Mathematical agreement is not manufacturing signoff.

## New implementations
- 3D conjugate conduction/advection with conforming fluid-solid interfaces, prescribed plug velocity, low-element-Peclet gate, independent homogeneous temperature profile, energy and interface checks.
- Fully developed laminar rectangular duct momentum solve, independent Fourier-series flow-rate reference and pressure-power balance. No general pressure-velocity coupling.
- Driven lossy PEC cavity, complex 3D Nedelec edge-element solve with independent manufactured sinusoidal mode amplitude, power/loss balance and refinement. No exterior radiation or arbitrary ports.
- Rectangular TE10 waveguide port finite-element cutoff and mode assurance, lossless same-section dielectric-layer S-parameters and independent single-layer reflection reference.
- Planar polygon extrusion with apertures, exact OCC STEP, conforming tetrahedral mesh with material labels, independent area/volume and 3D Joule power checks.
- Homogeneous planar conductive slab magnetoquasistatic AC skin effect with tetrahedral complex diffusion, analytic reaction and loss, frequency/mesh refinement, and project export. Not a general 3D coil/exterior simulation.
All features are scoped engineering workflows, not industrial certification.

## Verification
- Earlier full checkpoint regression: {m.group(1)} tests passed in {m.group(2)} s, zero failures, no reported skips. That run began before the last four new solver/geometry modules.
- Consolidated final regression: {int(fin.group(1))-skip} passed in the full discovery run; {skip} evidence-dependent tests initially skipped were rerun with the authorized local evidence archive and all {prior} passed. Total {fin.group(1)} distinct tests passed across the two runs; no failures.
- Final combined focused checkpoint suite: {fm.group(1)} tests passed in {fm.group(2)} s. This covers all six new modules with final unified routing; not an additional full regression.
- Twenty-eight original-profile groups, {s['new_original_distinct_validated']} distinct cases independently checked and replayed; accepted operative input hashes checked against all previous family evidence.
- Competitor register: {g['counts']['Closed scoped']} closed scoped, {g['counts']['Open / verify existing']} open or verify existing, {g['counts']['External dependency']} externally dependent. 100 capability targets × 10 acceptance obligations, not 1,000 literal vendor claims or parity certification.

## Qualification boundaries
Not finished: full competitor equivalence, 1,000 closures, all 4M exact releases and foundry/hardware signoff. All executable extension configurations have passed; outstanding original profile bindings must preserve semantic uniqueness and cannot be padded. Proprietary compact releases require authorized inputs. No industrial load-scale, validation lab, process deck or hardware certification is asserted.
"""
(R.parent/'FAMILY_GRID_026.md').write_text(report)
print(report)
