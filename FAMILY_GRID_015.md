# EDA checkpoint 015 — reconciled four-million catalogue

Date: 29 December 2026. Recovered checkpoint 014 (source and incremental evidence), and verified every SHA-256 manifest entry in checkpoint 014 source (1,484), checkpoint 014 evidence (16), checkpoint 013 full expansion evidence (525), and the separate reconciled 80k branch (379). No prior ZIP overwritten.

## Changes and independent reference tests

- Added `resume_grid015.py` and `audit_grid015.py` for a bounded campaign. Prior slot IDs and operative hashes are loaded before any new slot is counted. A seven-family batch completed 67,900 new distinct synthetic references; each family completed all 9,700 previously untested extension slots. No failures or duplicate inputs were observed in these committed batches. Of those, 29,100 had nonzero numeric references (minimum relative agreement 100/100), 38,800 had exact/categorical/zero-only checks, not percentage grades. The grades refer only to declared metrics and synthetic references.
- Reconciled the independently saved 80k checkpoint 013 against the local checkpoint 014: 53,405 prior passing IDs and input hashes matched, zero same-ID input conflicts; 740 additional original IDs were checked against all prior extension hashes in affected families and had zero cross-catalogue collisions. Merged only the admissible reference recipes; then freshly executed all 740, with 740 passes and a minimum relative grade 99.99999999885011/100. Independently recomputed all 53,405 earlier original binding hashes without changing them. Preserved original diode solver tolerance tightening and newer compact-grid support rather than replacing these files with older branch versions. Original BRD and allocation trace files are unchanged.
- Recovered tensor thermal FEM and SAT miter implementations from the independently verified branch; wired tensor thermal into mesh operations and ran ten recovered positive/negative tests. These additional workflows are not counted as allocation passes. The existing CLI/web grid APIs are preserved. No new UI/AI expansion in this iteration.
- Ran 19 targeted family-grid, compact bundle and adaptive-depth tests plus ten recovered solver tests (29/29). Full general regression was not rerun; checkpoint 014's 598-test pass remains historical. The adaptive tests include actual manufactured Bio 95-stage refinement and 94-stage fail-closed negative test; this does not imply all EDA kernels ran 95 stages.

## Counts (unique per allocation and family-operative input)

| Item | Count |
|---|---:|
| Family modules | 400 |
| Configuration slots/family | 10,000 |
| Original BRD requirements | 340 |
| Implemented scoped model families | 382 |
| Total allocated slots | 4,000,000 |
| Prior checkpoint 014 distinct passes | 2,850,073 |
| New extension passes | 67,900 |
| Reconciled original passes | 740 |
| Combined distinct validated | 2,918,713 (72.967825%) |
| Original distinct validated | 54,145 / 80,000 |
| Extension distinct validated | 2,864,568 / 3,920,000 |
| Untested extension recipe slots | 879,032 |
| Blocked exact compact extension slots | 176,400 |
| Original outstanding (including 3,600 blocked exact compact) | 25,855 |
| Total outstanding | 1,081,287 |

## Limits and evidence

The remaining family batches did not finish within the execution budget; temporary incomplete streams are not included or counted. Earlier source and evidence are separately retained. The source ZIP includes the 400 stable family adapters and the original trace catalogue, not millions of duplicate files. For a full evidence chain, use the checkpoint 013 and 014 evidence ZIPs alongside this incremental checkpoint. A family-level CSV, summary JSON, exact per-case evidence, branch reconciliation and regression log are provided. `EDA_PRIOR_EVIDENCE` must point to the checkpoint 013 evidence ZIP when rerunning the bounded campaign and audit. The 80k branch's independently generated module archive remains separately preserved; regenerated standalone 80k modules and database installation were not performed in this increment.

Exact compact model coverage remains blocked until authorized release-specific equations and independent matching reference decks are available. Public release pages checked 29 December 2026: https://bsim.berkeley.edu/models/ , https://bsim.berkeley.edu/models/bsim4/ , https://bsim.berkeley.edu/models/bsimsoi/ . Public source availability is not equivalent to matched independent validation. No generic surrogate passed as a named exact compact family. The prototype is not foundry-qualified, independently certified or proven to have commercial EDA parity.
