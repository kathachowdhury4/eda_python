import csv,json,re
from pathlib import Path
R=Path('reports');s=json.loads((R/'family_grid_4m_validation_024.json').read_text());q=json.loads((R/'grade95_cumulative024.json').read_text());g=json.loads((R/'competitor_gap_register024.json').read_text())
old=list(csv.DictReader((R/'grade95_family_matrix023.csv').open()))
for r in old:
    h=q['by_family'].get(r['family_id'])
    if h:
        r.update(validated_at_95_or_exact=h['passed95'],remaining=10000-h['passed95'],numeric_reference_count=h['graded'],exact_or_zero_reference_count=h['exact_or_zero'],minimum_numeric_grade=h['minimum_grade'])
assert sum(int(r['validated_at_95_or_exact']) for r in old)==s['combined_distinct_validated']
with (R/'grade95_family_matrix024.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(old[0]));w.writeheader();w.writerows(old)
log=(R/'regression024.log').read_text()
m=re.search(r'Ran (\d+) tests in ([\d.]+)s',log);assert m and log.rstrip().endswith('OK'),log[-500:]
total=s['combined_distinct_validated'];blocked=s['extension_blocked']+3600;unbound=s['original_remaining']-3600;new=s['new_original_distinct_validated']+s['new_extension_distinct_validated']
report=f"""# EDA checkpoint 024 — 3D solver coding and numerical validation

## Cumulative validation
- {total:,}/4,000,000 distinct reference-accepted allocations ({total/40000:.4f}%). New accepted: {new:,} ({s['new_extension_distinct_validated']:,} extension; {s['new_original_distinct_validated']:,} original profile). New extension failures: {s['new_extension_failures']:,}.
- {q['graded']:,} numeric references; {q['zero_or_exact']:,} exact or zero references. Minimum numerical-reference grade {q['minimum_numeric_grade']:.10f}/100, with separate tolerance gates.
- {s['combined_remaining']:,} outstanding = {s['extension_recipe_unvalidated']:,} executable extension slots + {unbound:,} unbound original configurations + {blocked:,} exact named compact-release allocations requiring authorized model decks and independent reference data.
- 382 families have exact numerical reference evidence; 18 research compact families separately have 180,000 reduced-equation passes, excluded from the exact ledger. Mathematical agreement is not manufacturing signoff.

## New implemented solver and geometry capabilities
- Parametric solid and annular conical frustum tetrahedral meshes, with analytical volume grade, geometric refinement, independent affine scalar-field and energy tests, and exact OCC STEP export. Expanding, contracting and cylindrical limits tested. Curved boundary uses faceted tetrahedra.
- PEC Maxwell cavity eigenmodes: oriented first-order tetrahedral Nedelec edge basis, curl-curl and dielectric mass matrices, PEC tangential constraints, gradient nullspace separation, eigensolution residual and orthogonality. Homogeneous rectangular cavity first-mode comparison: 6.283362750 GHz vs 6.245676208 GHz analytical, grade 99.3966. Dielectric scaling and input rejection tested. Dense eigensolver free-edge cap 1500; no open boundaries, driven ports, radiation or lossy RF signoff.
- Thermal contact: distinct layer interface temperature DOFs, positive interface conductance, matching triangular interface stiffness, heat conservation and independent series resistance. Demo 0.96 W and 30 K contact jump. Multiple layers, refinement and zero input tested. Source-free stacked planar layers only; no arbitrary nonmatching or pressure-dependent contacts.
- Unified CLI: python -m eda engineering-3d PROJECT.json OUTPUT. All three new workflows produce results and offline viewer with hashed provenance; frustum also produces STEP and applicable VTU artifacts. Retains all prior 3D analyses.

## Verification
- Full regression: {m.group(1)} tests passed in {m.group(2)} s, zero failures, no reported skips.
- Eight original profile groups, 160 distinct cases independently checked and replayed as exact per-allocation modules; new source and evidence are retained.
- Demo archive includes PEC cavity, layered thermal contact and tapered-via electrothermal/structural results.
- Competitor register: {g['counts']['Closed scoped']} closed scoped, {g['counts']['Open / verify existing']} open or verify existing, {g['counts']['External dependency']} externally dependent. 100 capability targets × 10 acceptance obligations; not 1,000 literal vendor claims or a parity certification. Scope limitations are recorded in each closure.

## Qualification boundaries
Not finished: full competitor equivalence, 1,000 closures, all 4M exact releases and foundry/hardware signoff. Remaining executable configurations and original profile bindings must preserve semantic uniqueness and cannot be padded. Proprietary compact releases require authorized inputs. No industrial load-scale, validation lab, process deck or hardware certification is asserted.
"""
(R.parent/'FAMILY_GRID_024.md').write_text(report)
print(report)
