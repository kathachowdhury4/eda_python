# EDA checkpoint 018 — 95-grade acceptance upgrade
29 December 2026

## Acceptance standard
Minimum relative numerical reference grade is now **95/100** for all implemented solver reference routes: nominal family checks, original and extended catalogue profiles, scenario campaigns, caller-provided reference validation, compact-bundle validation/admission, and adaptive-depth CFD/Bio numerical workflows. The existing tolerance and independent physics/conservation conditions still must pass. A grade is computed from recorded actual and nonzero numeric expected values as 100 × max(0, 1 − |actual − expected| / |expected|). Zero-only and categorical metrics use existing strict comparison tolerances or exact comparisons, without fabricating a percentage grade. The 95-stage maximum refinement budget remains separate from the 95/100 grade floor.

No numerical "upgrade" is claimed where an existing solver already passes the stricter standard. Old evidence was regraded from recorded actual/expected values, not numerically rerun; all 382 implemented solvers were freshly rerun on their nominal references using the new acceptance code. Their minimum nominal grade is 99.2173427553; some nominal checks are exact rather than relative. Ten new duplicate K-map truth-table inputs were repaired with distinct high-word truth tables and independently checked exhaustively. Their rejected rows and original commit digests were retained.

## Measured results
| Metric | Value |
|---|---:|
| Allocated slots | 4,000,000 |
| Validated before this cycle | 3,463,795 |
| Prior raw evidence satisfying grade 95 or exact test | 3,463,795 |
| Prior raw evidence below 95 | 0 |
| New distinct validated configurations | 113,134 |
| New final failed cases | 0 |
| Cumulative validated at 95 or exact | 3,576,929 (89.423225%) |
| Cumulative graded nonzero numeric configurations | 3,153,229 |
| Cumulative exact/zero-only configurations | 423,700 |
| Minimum numeric grade (all cumulative evidence) | 97.6518725691 |
| Minimum new numeric grade | 99.9999999999996 |
| Remaining executable extension slots | 220,816 |
| Original outstanding not blocked by missing exact model | 22,255 |
| Missing exact model slots (18 families) | 180,000 |
| Total outstanding | 423,071 |

## Family-level disposition
- 342 implemented families have numerical grade evidence of at least 95.
- 40 implemented families have exact or zero-reference evidence only; no numerical grade is assigned.
- 18 exact compact families remain blocked pending authorized real release-specific equations and matching reference data.
- The 400-row family grade matrix lists every family's accepted count, remaining count, numerical grade where meaningful, nominal grade, and qualification disposition.

## Adaptive depth revalidation
| Actual benchmark | Grade | Executed stages |
|---|---:|---:|
| Bio diffusion | 99.644569 | 4 |
| CFD pipe flow | 99.981252 | 1 |
| Bio manufactured slab | 99.989149 | 95 |

All benchmarks passed their physics/reference gates. The solver does not run arbitrary extra stages after meeting all criteria. The 95-stage slab regression still verifies failure at a 94-stage cap when its requested tolerance cannot yet be met.

## Regression and reproducibility
Full regression rerun: 628 tests executed, all passed, zero failures. Seven focused quality-gate tests, all 382 nominal family references, the distinct K-map repair check, and three adaptive reference benchmarks were also executed; counts overlap the full regression where those tests are included.
The initial full regression exposed one logging suppression side effect from old campaign helper imports. The globally disabling import statements were moved into standalone script entry points and the specific failing test was rerun successfully, followed by the complete suite rerun. The direct nominal API test additionally proves that 95 rejects a poor near-zero relative comparison even when absolute tolerance would otherwise allow it.

The evidence archive contains cumulative 016–018 batch dependencies so later continuation can resume all committed slots. Earlier 013–015 evidence archives remain necessary for the entire historical evidence chain; the historical grade audit read their raw comparisons and verified their row artifact hashes. This is scoped reference agreement, not a general physical accuracy, industry parity or foundry qualification claim. The goal remains active and incomplete. The executable extension campaign can resume with `python campaign017.py 240 8` using the prior 013 evidence ZIP configured in EDA_PRIOR_EVIDENCE; new checks use the 95-grade gate.
