# EDA independent-model upgrade checkpoint 036

Apply this cumulative source overlay to the existing checkpoint 033 Python project. It includes both 035 and 036 solver sources, the unified selector, validation and campaign code. No new candidate calls the original solver; the core implementation is run separately for comparison. The 036 admission record is produced by actual independent reference comparisons, not by naming an alias. An existing geometry utility is not counted as a solver implementation.

## Run
```sh
python -m unittest discover -s tests -p test_upgrade036.py -v
python -m unittest discover -s tests -p test_upgrade035.py -v
python -m unittest discover -s tests -p test_workflow031.py -v
python build_upgrade036.py
python campaign_upgrade036.py --workers 4
```
The default campaign schedules all admitted candidates. Completed chunk evidence is immutable and hash-checked, so it can be resumed. Restore all evidence archives into the project root before resuming. `--families` restricts the run to specific admitted IDs. `--slots` chooses a bounded prefix. Use `--aggregate` to verify the saved per-family evidence and aggregate distinct accepted comparisons. `seal_upgrade036.py` produces a fixed audited archive snapshot.

## Family status
- 24 previous admitted upgrades.
- 62 newly coded kernels; 124/124 nominal/stress candidate comparisons passed the bounded independent reference gates.
- 59 newly admitted based on verified numerical, exact discrete or measured performance benefit; 3 additional candidates remain pending measurable improvement. Total admitted: 83/400. Remaining: 317.
- Actual executable 3D additions: vectorized conforming tetrahedral and hexahedral mesh generation, homogeneous electrode field and anisotropic layered thermal field, conservative remapping. Their applicable geometry is bounded and rectilinear; no general industrial CAD or multiphysics certification is claimed.
- 14 OR methods are available through the unified workflow; only independently eligible choices proceed to ranking. Default core fallback remains.
- Original four-million core evidence remains separate. The upgraded campaign only counts actual unique passed allocation inputs. No extrapolation and no counting unavailable or unbound configurations.

## Tests
The 036 focused suite tested 5 methods, with numerous parameterized numerical cases and exact geometry/digital checks; prior 035 focused 8 methods and existing workflow 3 methods passed. Full product regression and industrial qualification are not claimed.
