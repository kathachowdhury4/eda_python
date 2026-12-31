# EDA checkpoint 016 — 3 million distinct reference-tested configurations
Date: 29 December 2026

## Code first, then validation

Recovered checkpoint 015 and verified all 1,511 source-manifest hashes before making changes. Added a bounded multi-process campaign runner, explicit exclusion of families already completed in checkpoints 014 and 015, slot and operative-input uniqueness checks against the original/reconciled configurations and checkpoint 013 per-family evidence, row-level digest verification, negative-path tests, targeted duplicate repair, and a cumulative trace audit. Existing 400 family modules, original allocation identifiers and 340 BRD links are retained.

Executed 48 new family batches of 2,000 previously untested slots each. Initially rejected 185 duplicate operative input hashes. Remediated those IDs with changed, admissible solver parameters and analytic reference expectations; reran the numerical checks and authenticated the final evidence. No duplicate or previously validated slot is counted again. The rejected input hashes and replacement hashes are retained in the repair history. The first repair pass corrected 129 and the second corrected 56. All 96,000 final cases passed.

## Results

| Metric | Value |
|---|---:|
| Allocated catalogue slots | 4,000,000 |
| Family adapters | 400 |
| Implemented bounded families | 382 |
| Prior distinct numeric/reference passes | 2,918,713 |
| New distinct reference passes | 96,000 |
| Final failures among new slots | 0 |
| Combined distinct validated | 3,014,713 (75.367825%) |
| Remaining outstanding | 985,287 |
| Remaining extension recipes not validated | 783,032 |
| Exact compact extension slots blocked | 176,400 |
| Outstanding original slots | 25,855 |
| Original blocked slots included above | 3,600 |

The new campaign has 74,000 nonzero numeric-reference grades and 22,000 exact/categorical/zero-only cases. Scores measure agreement with declared reference metrics, not independent evidence of real-world accuracy. Minimum numeric grade: 99.217342755/100. The prior count is inherited from checkpoint 015; every new row was checked against its relevant 013 evidence and original hashes. Earlier campaigns were not rerun. Partial family batches are not claims of entire family completion.

## Targeted tests

Six campaign-integrity tests, fourteen family-grid tests and twelve adaptive-depth tests passed (32 distinct tests). The campaign-integrity and family-grid suites were repeated after duplicate repair. See the test log for the actual run record.

## Reproduce

Extract checkpoint source and its evidence archive into the same parent directory. Install Python dependencies from requirements.txt. Set EDA_PRIOR_EVIDENCE to the verified checkpoint 013 numerical evidence ZIP. From eda_python, use:
- python audit_grid016.py (recompute all committed checkpoint 016 counts)
- python -m unittest discover -s tests -p 'test_resume_grid016.py' -v
- python -m unittest discover -s tests -p 'test_family_grid*.py' -v
- python -m unittest discover -s tests -p 'test_adaptive_depth*.py' -v

The checkpoint contains the shared source and 400 stable adapters, not four million independent equations or four million duplicate files. New row evidence is packaged separately; checkpoint 013–015 evidence remains necessary for the full historical chain. No new foundry model decks or commercial qualification evidence were supplied. No exact compact-family surrogate is counted as an exact model. Full regression suite, physical manufacturing qualification, actual hardware GPU qualification and external industrial benchmarks were not rerun. No new UI or AI expansion was performed.
