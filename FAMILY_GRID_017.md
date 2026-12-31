# EDA checkpoint 017 — continuous four-million validation campaign
29 December 2026

This is an intermediate durable checkpoint of the active completion objective, not an assertion that the four-million target is achieved.

## Implemented
- Restartable multi-process runner with atomic 500-slot evidence commits, digest verification, prior-slot and operative-input exclusion, duplicate repair using independent reference expectations, and bounded time limits. A restart reads committed evidence and continues at remaining IDs, not at zero.
- Full cumulative audit of 934 commits across 61 families; all prior 016 and relevant 013 hashes retained. 136 rejected duplicate configurations were repaired and revalidated.
- Compact-campaign batch adapter supports all 18 outstanding exact families when explicit release-specific bundles are supplied. Test-only and rejected bundles are never counted as genuine exact model coverage.
- Attempted a near-nominal original-profile pilot; no eligible new original slots were identified under its conservative full-evidence and scalar-profile guard. No original passes are claimed.

## Results
| Metric | Count |
|---|---:|
| Allocated slots | 4,000,000 |
| Prior distinct passes | 3,014,713 |
| Newly validated | 449,082 |
| New final failed cases | 0 |
| Combined distinct passes | 3,463,795 (86.594875%) |
| Total outstanding | 536,205 |
| Untested executable extension slots | 333,950 |
| Original outstanding (including blocked) | 25,855 |
| Exact compact extension blocked | 176,400 |
| Exact compact original blocked | 3,600 |
| Numeric reference grades | 344,615 |
| Exact/categorical/zero-only comparisons | 104,467 |
| Minimum nonzero reference grade | 99.217342755 |

618 full regression tests passed and 3 new post-regression campaign-integrity tests passed. The 4 compact-campaign tests are included in the 618. Prior reference evidence was inherited rather than numerically rerun. Reference grades quantify agreement on declared scoped metrics, not real-world accuracy, physical manufacturing qualification, or commercial parity.

## Continue without restarting
Extract source and evidence ZIPs into the same directory, merging eda_python trees. The evidence ZIP also contains the prior 016 case files as restart dependencies; those rows are not counted as new. Retain checkpoint 013 evidence ZIP and earlier 014/015 separate evidence for the historical chain. From eda_python set EDA_PRIOR_EVIDENCE to the actual checkpoint 013 numerical evidence ZIP, plus OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1.

Run: `python campaign017.py 240 8` (seconds, workers), then `python audit_campaign017.py`. The same runner resumes partial family batches. Exact compact models require real authorized release-specific equations and independently matching reference decks; see examples/COMPACT_CAMPAIGN_INPUTS.md. The present campaign doesn't fill missing physical equations with surrogates.
