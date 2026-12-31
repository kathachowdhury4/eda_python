# EDA checkpoint 014 — code first, then numerical validation

Date: 29 December 2026 (India). Continuation of verified local checkpoint 013.

## Implementation complete for this increment

The source retains the 400 Python family files, the 10,000 stable slots per
family and all original 80,000 allocation IDs. Six previously finite family
contracts have been expanded using new algorithmic strategies (not identifier
permutations), without changing the original 200-slot family bindings.

| Family | New extension contract | New validated cases |
|---|---|---:|
| D07-F02 | Arrival-aware AND tree, heap pairing and Kraft-bound reference | 9,800 |
| D07-F05 | Multi-product Boolean factoring and reconstruction | 9,800 |
| D16-F07 | Exact modular affine equivalence proof and counterexample | 9,800 |
| D20-F02 | Typed affine RTL generation; exhaustive small-word arithmetic reference | 9,800 |
| D20-F07 | Declared capability/work-budget solver selection and abstention | 9,800 |
| D20-F09 | Expiry- and budget-aware approval decision with immutable hash | 9,800 |
| **Total** | | **58,800** |

The reference comparisons for these new strategies use the analytically
specified Kraft bound, reconstruction/monomial counts, modular identity,
independent integer arithmetic, deterministic routing policy and approval
decision logic. The cases are constructed benchmarks, not external foundry
references; the RTL output has not undergone external HDL compilation, the
routing budgets are declared abstract workload units, and the approval solver
is a pure decision function rather than an actual permission-consuming service.

A local `CompactGridBundle` evaluator has also been implemented for the 18
unavailable exact compact-family versions. It includes source/digest and
version checks, indexed independent fixtures, admission checking, per-slot
execution, residual checks, constrained piecewise equations, coupled bounded
implicit systems, stable metadata and fail-closed missing-slot behavior.
No authentic model decks have been supplied, so the 18 named families remain
blocked; the artificial test-only equation bundle is not a real compact model.

## Distinct numerical coverage

| Metric | Count |
|---|---:|
| Family files / slots per family | 400 / 10,000 |
| Total allocation slots | 4,000,000 |
| Families with scoped executable kernels and extension recipes | 382 |
| Candidate extension slots with recipes | 3,743,600 |
| Distinct new cases passed in checkpoint 013 | 2,737,868 |
| Distinct new cases passed in checkpoint 014 | 58,800 |
| Original distinct validated cases | 53,405 |
| **Combined unique validated** | **2,850,073 (71.251825%)** |
| New recipe slots not yet tested | 946,932 |
| Exact compact-device extension slots blocked | 176,400 |
| Original slots without distinct validation | 26,595 |
| **Remaining** | **1,149,927** |

All 58,800 new attempts passed. 54,040 received a relative numerical score of
100/100; 4,760 were exact/zero-only checks with no percentage score. Per-case
IDs and operative input hashes were verified unique, and compared against
original bound input hashes during execution. All six evidence files were
verified by SHA-256. No overlap with checkpoint 013 extension evidence.
Previous minimum relative grade 99.21734276/100 remains unchanged over all
defined scored cases. This score is synthetic reference agreement, not
industrial accuracy or certification. Original 22,995 repeated nominal
executions are not included as distinct validation.

## Testing and release boundary

- 14 targeted family-grid and compact-bundle tests passed, including baseline
  preservation, all 400 modules, proof counterexample, rejection paths,
  digest mismatch, absence of reference slots and a test-only implicit
  two-state equation fixture.
- Full regression: all 598 tests passed in 117.297 seconds. Existing SciPy and Starlette deprecation warnings remain; no regression failures.
- 95-stage bounded adaptive solver, 3D FEM/thermal/electromagnetic and
  CFD/Bio bridge, ML and bounded agentic features are retained; this increment
  focuses on model and validation coding. This is a prototype, not
  independently qualified or demonstrated industry-grade parity.
- The checkpoint's source ZIP contains the complete local source lineage,
  not an unverified merge of separate automated runs. The new evidence ZIP
  is an incremental archive; use the checkpoint 013 numerical evidence ZIP
  for earlier cases.

## Next

Implement the remaining exact-device models from authorized, version-specific
equations and independently sourced model cards and reference fixtures.
Complete original distinct profile contracts only when meaningful,
then execute the outstanding numerical campaigns. Avoid substituting
generic MOS or bipolar models for named standard versions.
