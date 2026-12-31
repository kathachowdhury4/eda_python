# Python engineering standards and enterprise-oriented architecture

Scope: checkpoint 0.6.0. This is a research-development EDA platform, not certified foundry, physical-verification, or commercial signoff software.

## Applied design patterns and design principles

| Pattern | Concrete implementation | Purpose |
|---|---|---|
| Strategy | `eda.spec.Model` and `eda.patterns.SolverStrategy`; `Model.run` | Different numerical kernels share a stable execution contract |
| Registry / Factory | `eda.patterns.SolverRegistry.create` | Central allowlisted family selection; no arbitrary code execution |
| Repository | `eda.catalog.Catalog`, `eda.patterns.ModelRepository` | Baseline access and transactional persistence |
| Adapter | `eda.patterns.FunctionExecutor`, `eda.service.execute_worker` | Isolate process execution and JSON protocol |
| Dependency injection | `Service(repository=..., executor=...)` | Supply test or alternate persistence/solver adapters |
| Facade | `eda.service.Service`, `eda.mesh_solver.run_mesh_operation` | Coordinate app workflows, audit and error conditions |
| Chain of responsibility | `ValidationPipeline`, `OUTPUT_PIPELINE` | Ordered guards fail closed before accepting output |
| Decorator | `eda.observability.instrument` | Cross-cutting operation timing, errors, and correlation |
| Command | `Service.make_plan`, `approve_execute` | Immutable allowlisted action with exact hash and explicit approval |
| Unit of work | SQLite transaction context | Atomic writes for configurations, runs and approvals |

SOLID: narrow solver and repository ports support SRP, OCP, LSP, ISP and DIP. Existing compact legacy domain implementations are not fully refactored; services and repository still have some broader responsibilities. Pattern names are not proof of enterprise maturity.

## Error handling and observability

- `eda.errors`: typed validation, unsupported configuration, worker failure, timeout, numerical and persistence errors with stable codes. API boundary does not leak raw exceptions, model input, SQL or credentials.
- `eda.observability`: JSON stderr logging, bounded rotating file (10 MB, five backups), correlation IDs propagated into request, service, subprocess and audit; log fields allowlisted. Audit data intentionally retains engineering provenance and must be access-controlled.
- Subprocess execution uses a 60 s time budget; failure is recorded rather than releasing fabricated solver output. User parameters must pass the schema and numerical guards.
- API uses write token and local trusted hosts. Application is local single-user; production SSO, RBAC, network security, tenancy isolation, distributed tracing/export, encryption at rest, HA and load testing are pending.
- Enable logging: `EDA_LOG_LEVEL=INFO EDA_LOG_FILE=eda.log python -m eda web`. Numerical JSON stdout and log stderr are separate.
- Individual module: `EDA_LOG_LEVEL=INFO python -m model_files.eda_000001`. Extract both archives into the same parent so `eda_python/eda` and `eda_python/model_files` coexist; execute from `eda_python`.
- Every model source retains allocation, model family, profile, design, BRD references, solver revision and specific test plan. The exact source archive was recompiled and retested after logging/exception integration; unsupported and unbound modules are not numerical passes.

## Coding rules for ongoing development

Use clear module/class/function names, typed public interfaces, docstrings for physics units and limitations, pure numerical kernels, deterministic seeds, strict finite input and output checks, explicit resource bounds, no arbitrary eval/exec in the product runtime, parameterized SQL, transactional writes, and dependency pinning. The offline archive compiler executes only generated source from the immutable baseline; never use it on untrusted archives. No silent catches or fallback results. Tests must include positive, negative, conservation, convergence and reproducibility checks plus external baselines when available. Integrate full formatting and static type/lint tooling in CI when available; existing legacy code uses compact utility methods and has not received a comprehensive PEP 8/mypy/Ruff migration.

## Traceability (partial implementation, not full BRD acceptance)

| Baseline requirement | Relevant implementation | Evidence |
|---|---|---|
| NFR-16 run correlation | observability, service, worker, web | test_engineering_standards.py |
| NFR-18 errors and results | errors, service, web, worker | worker timeout, invalid response, typed API errors |
| FR-W07-04 audit and provenance | service, catalog | run hash, transaction and approval tests |
| NFR-11 data leakage | JsonFormatter and safe API response | no-secret log/redaction tests |
| NFR-14 version contract | model modules, catalog, solver exit result | revision-bound module checks and database bindings |
| FR-W04-07 API and adapters | patterns, mesh dispatcher and write-token API | typed endpoint and injected executor tests |
| FR-W02-06 3D interaction | viewer, geometry, FEM, CFD | actual field rendering and scene selection tests |
| FR-W02-08 geometry validation | tetra_data and refine_edge | orientation, volume, boundary conformity tests |
| FR-D15-01 to FR-D15-05 | mesh_solver, fluid3d, enterprise_fem | analytic manufactured and invariant checks |

## Solver depth and limitations

General tetrahedral thermal and elastic FEM accept bounded imported meshes. 3D electrical and heat fields use heterogeneous cell values. Implicit transient heat reuses factorization and checks energy balance. Nonlinear two-way conductivity-temperature feedback enforces convergence and conservation. Structural modes use sparse generalized eigenvalues and residual/mass orthogonality checks. Local adaptive heat refinement splits every tetrahedron sharing a marked edge and transfers material/source data; its estimator is not certified. 3D Navier–Stokes uses periodic spectral projection, RK2, dealiasing and CFL control; this is not arbitrary wall-bounded CFD. Existing Maxwell is a bounded manufactured edge-element case. No full nonlinear contact/plasticity, curved tetrahedral mesh generation, advanced foundry PDK models, large-scale HPC validation, signoff or independently qualified models.

## U094 enterprise quality policy

- Use application ports and immutable registries to compose strategies; keep numerical kernels independent of delivery and storage.
- At API, CLI, project and runtime boundaries use the shared instrumentation, typed input contract, cancellation semantics and error classification. Background threads carry a copied correlation context; MPI ranks share a correlation ID and write separate bounded log files. Never log source, model inputs, secret values, tracebacks, or raw exception text in shared reports.
- Persist related artifacts atomically; publish a new directory only after successful completion, or use verified durable checkpoint semantics for restartable runs. Keep the run-ledger transaction rules separate from orchestration.
- Preserve verified numerical semantics when performing structural cleanup. Never add empty loggers to pure numerical leaves solely to inflate the count. Reused library internals are separately auditable and should not be rewritten without behavioral equivalence evidence.
- Run `python run_quality_u094.py` to compile and inspect every EDA Python file, enforce no introduced bare handlers, mutable defaults, dynamic execution, unsafe pickle/shell patterns or unobserved designated primary boundaries, and run the full unittest suite. The baseline is tied to the pre-U094 tree identity.
- AST conformance is not a proof of all five SOLID principles, complete typing, security, or enterprise readiness. Treat long functions, wildcard imports, missing type annotations, and remaining reviewed broad catches as actionable review items; use external lint/type check, dynamic coverage and independent validation where available.

## U095 source maintainability and typed contracts

- Separate reference checks by family using immutable dispatch maps, preserve public signatures, and compose web route groups through explicit application ports. The web service accepts a substituted service implementation without changing the default SQLite implementation.
- Separate setup, assembly, iterative solve and publication where feasible. Large numerical phases use named frozen records to document grouped mesh, material, boundary, iteration and output state; their contained numerical arrays remain intentionally mutable.
- Every explicitly declared Python function and method must carry argument and return annotations, including variadic arguments. Existing annotations are retained and concrete contracts are derived from model registry schemas, validators, literals and known return contracts. Use explicit Any when a type cannot be responsibly determined without stronger domain contracts. Report Any usage separately from annotation presence; no automatic type-soundness claim. Python lambda expressions cannot carry annotations.
- Use explicit imports instead of wildcard imports, and keep named function definitions to no more than 100 physical lines (without minifying mathematical statements). Retain code provenance by recomputing source hashes; historical numerical qualification reflects the historical revision.
- Run `python run_quality_u095.py` for original-file retention, whole-tree compilation, U094 safety policy, signature completeness and full regression. SOLID requires behavior/substitution and domain review in addition to static structural checks. External type-checking, independent review and foundry qualification remain separate gates.

## U096 advanced engineering acceptance policy

- Circuit BDF2 applies charge-conservative implicit derivatives to the existing nonlinear MNA system. The uniform step grid requires aligned source breakpoints. Promotion uses explicit reference tolerances and compares the same physical circuit against backward Euler; it is not a blanket replacement for the legacy solver.
- Digital timing validates a directed acyclic graph, propagating earliest/latest arrivals and retaining separate setup/hold paths for each specified corner. Routed PCB nets are accepted only after independent connectivity and grid clearance checks; this is not an unrestricted differential-pair or impedance router.
- Yee fields are staggered in three dimensions, PEC tangential electric field is enforced, and the physical CFL limit is enforced. Conductive loss is supported. The U096 cavity benchmark is a specific mode, not a general HF/optical arbitrary-geometry port solver.
- Transient electrothermal FEM uses P1 conformal tetrahedra, per-cell material coefficients, mass-lumped implicit heat storage, and nonlinear conductivity-temperature iteration. Independent electrical terminal power and thermal energy balances are evaluated per time step. The CAD bridge uses native CSG meshing and planar boundary node selection. Reject missing materials, unanchored components, incompatible planes, and nonconvergent states.
- Matrix-free anisotropic screened Poisson CG uses CPU or explicitly requested CUDA; report the actual backend, residual, manufactured error (when applicable), resource estimate and runtime. No silent CUDA fallback. A spatial grid degree of freedom is not a distinct mathematical model or foundry-qualified device.
- Selector operation registry is immutable. API/CLI accept defined domains and report run/request hashes and case-scoped comparison evidence. An execution without a reference is unqualified; any failed reference rejects the candidate. Caller-supplied reference provenance is not authenticated by the application.
- Run `python run_quality_u096.py` on frozen product sources. The runner performs static evidence, executable analytical/manufactured benchmarks and complete regression, retaining each log. Run `python verify_u096_scale.py` for a 4,096,000-DOF CPU field and native CAD analytical cases. Synthetic evidence, commercial competitor parity, independently witnessed GPU scaling, and sign-off at a foundry remain distinct categories.

## U097 deeper solver program (target 9/10)

- Variable-step BDF2 uses the prior accepted state and step ratio, two-half-step startup, breakpoint restarts, Newton residual checks and conservative embedded backward-Euler comparison. It reports accepted and rejected steps, not only successful outputs.
- Clock-aware multicorner analysis times independently reachable launch/capture paths, explicit false paths, explicit multicycle setup periods, and explicitly related clock domains. Unreviewed CDC paths fail closed rather than being silently excluded.
- PCB optimization tries deterministic alternative net orderings within a total search budget, preserves terminal reservations, validates distinct-net clearance and obstacle clearance, and selects the lowest-cost DRC-clean candidate. It cannot assert optimal unrestricted physical routing.
- Driven heterogeneous Yee FDTD uses staggered electric and magnetic fields with local epsilon/conductivity, physical time-step guard, soft Gaussian current excitation, field probes, and the discretely consistent stored-energy/work/loss invariant. PEC boundary restrictions and non-dispersive material model remain explicit.
- Variable coefficient elliptic field solve uses harmonic face fluxes, a discrete sine transform preconditioner for the homogeneous Dirichlet operator, and PCG residual verification. Independently assemble a small sparse reference and use a continuum manufactured case for spatial convergence. CUDA is optional and must fail closed when unavailable.
- 3D electrothermal-mechanical workflow reuses the real nonlinear transient electrical/heat solve, transfers cell temperatures to a small-strain structural solve, and visualizes actual computed voltage, nodal temperatures and displacement fields from the native mesh. This is not a general nonlinear mechanical or foundry qualification.
- U097 API, CLI and workbench route through the immutable operation map; failed comparisons are rejected, no reference means unqualified, and the request hash records the input. Run `python run_quality_u097.py` and the supplemental `python verify_u097_scale.py`. A 9/10 commercial competitor score can only be assigned under a defined matched-case independent benchmark across the actual target product features; a synthetic pass is not that benchmark.
