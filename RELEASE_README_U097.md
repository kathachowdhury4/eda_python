# EDA Studio U097 — reconstructed full source release
Date: 30 December 2026. Recovered the complete source by applying U084–U097 incremental patches to the existing U083 tree. The reconstructed package fingerprint matches the prior U097 validation exactly: 3376f2a32c82709817bda431aecef66baf45fb0511266a590c5e2bf5e5d3d68c; 999 Python package files, 60,916 physical lines.

## Installation and reproducibility
Extract this archive, cd eda_python, and create a Python 3.12 virtual environment. Install requirements-tested.txt then requirements.txt, review platform dependencies and the historical README.md. Native ngspice, Xyce, MPI, CAD tools and CUDA are optional or configuration-specific, with platform-specific installation, driver and licensing requirements. Existing third_party source/build artifacts are retained with their notices. They are not a substitute for appropriate installation, licensing or foundry decks. The final source tree is the verified package; README.md and other checkpoint documents retain historical revision labels.
Run:
    python -m eda.upgrade097 list
    python -m eda.upgrade097 qualify --output u097_benchmarks.json
    python run_quality_u097.py
    python verify_u097_scale.py
For a web client use the existing python -m eda command documented in README.md, and select /u097. Explicitly configure native platform paths as needed.
The separate test-result archives provide reports, original raw model replay records and an index to historical input archives. To recreate historical checkpoint runs place their evidence under the documented reports paths. A test skip due to missing prerequisite is not evidence of passing. No external foundry approval or GPU hardware execution is implied.

## Prior verified result
U097 full regression: 1,273 tests, 1,260 pass, 13 skip, zero failures/errors; eight local engineering qualification groups passed. Earlier U091 reported 4,000,000 cumulative historical internal model passes, not fresh U097 requalification. A 4,096,000 spatial-DOF solve is distinct from 4,000,000 catalogue configurations.
Commercial competitor 9/10 is not independently established. Reduced IGBT transient remains rejected. Retain all tests and evidence.
