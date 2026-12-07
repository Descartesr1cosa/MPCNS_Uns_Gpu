# MPCNS_Uns
Fully unstructured, DEC-preserving Hall-MHD on a signed cell complex (cell -> face -> edge -> node), for the magnetospheres of
Mercury (two ions, H+ / Na+), Mars (ten ions) and the Moon (one ion, resistive interior from a conductivity table), with a new [Earth single-fluid ideal-MHD development branch](EarthUns/README.md). See [PLAN.md](PLAN.md) for the original plan and [Earth development results](docs/EarthDevelopment.md) for the Earth branch's verified scope.

## Quick start: install a ready-to-run CASE
```
./install.sh /path/to/work Mercury     # or Mars, Lunar;  = cmake build + cmake --install build --prefix /path/to/work -DUNS_CASE_MODEL=...
cd /path/to/work/CASE/01_Meshgen && ./mpcns_pre          # then 02_MercuryRun: ./MercuryUns, 03_MercuryRefine, 04_MercuryRunFine
                                                          # (Lunar: 02_LunarRun ./LunarUns, 03_LunarRefine, 04_LunarRunFine)
```
Each step folder holds the program, a `config.yml` (paths, ranks) and the parameter files by kind (`mesh/partition/refine/physics/numerics/run.txt`); the solver starts MPI itself.  Which parameter lives where: [case_template/README.md](case_template/README.md) (templates = the only copy of the input files).

Lunar on this Windows workstation: [6-rank coarse-grid run, restart and plotting guide](LunarUns/docs/RunLunar.md). It distinguishes the reproducible local baseline from the still-unresolved reference-model conductivity and timing differences.

## Source, build and run directories

Keep the checkout as downloaded from Git. Build in `build/` (git-ignored), and keep generated cases, meshes, checkpoints, plots and logs in a sibling `../Run/` directory. `EarthUns/cases/`, `case_template/` and `tests/` contain versioned templates and test source; copy templates to a run directory before executing them. `Run/` inside this repository contains only a historical layout note.

From the repository directory, use `cmake -S . -B build`, then `cmake --build build --parallel 1`. Earth Python runners default to this build and accept `--work ../Run/<new-case>`; the former sibling `../TEMP/` location remains accepted for historical runs. Use `python -B` to keep bytecode caches out of the source tree. Example: `python -B EarthUns/tools/run_smoke.py --work ../Run/earth_smoke --ranks 1`.

## Windows
* **Recommended: WSL2** (Ubuntu): `sudo apt install build-essential cmake openmpi-bin libopenmpi-dev`, then exactly the Linux steps (`./install.sh ~/work Mercury`).  Keep the CASE inside the WSL file system (fast I/O); Windows reaches it as `\\wsl$\Ubuntu\home\<you>\work\CASE`, ParaView for Windows opens `DATA/solution.pvd` from there.
* **Native Windows**: MinGW-w64 13.1 + MS-MPI runtime/SDK was tested on 2026-12-05: the full Release build, serial tests, direct 1/2-rank MPI tests and reduced Mercury/Mars/Lunar cases passed. MSVC was not tested. Known issues remain in MPI self-launch argument quoting, OpenMPI-specific CTest flags, the preprocessor's command-line `nproc` alias and runtime packaging (`libwinpthread-1.dll` is still required by this MinGW build). The installation scripts and original case defaults also need explicit resource limits. See [Windows validation and required changes](docs/WindowsRun.md) for bounded commands and workarounds; do not run the original defaults unchanged on a constrained machine.

## Layout (dependencies point downwards only)
```
src/uns/        mesh library: core, complex, geometry, generate, partition, parallel, refine, io, comm   (namespace uns)
Preprocess/     mpcns_pre: mesh generation / partition / refinement tool
Common/         model-independent MHD blocks shared by both solvers                                     (namespace mhd, library mhd_common)
  config/         Config: run configuration read from setup files
  physics/        Euler helpers + Rusanov flux, nondimensional scales, chemistry-rate struct
  state/          FieldSet
  boundary/       face / edge classification (wall, inflow, outflow)
  fluid/          limited-gradient reconstruction, finite-volume flux right-hand side
  induction/      constrained transport (B -= dt d1 E), edge assembly, ideal UCT EMF, cell current,
                  semi-implicit Hall / resistive solve (GMRES), Hall hook
  diagnostics/    div B            io/  global-field gather (restart)            app/  common main(): setup, mesh read, selftest
MercuryUns/     Mercury only (namespace mercury): driver/Solver, multigrid, initial state, Na+ exosphere/sources, gyration,
                two-ion ambipolar term, interior resistivity
MarsUns/        Mars only (namespace mars): driver/MarsSolver, physics/ (ten ions, photochemistry, atmosphere, crustal dipoles),
                docs/, tools/, tests/
LunarUns/       Moon only (namespace lunar): driver/LunarSolver (one H+ fluid, absorbing surface, Hall + ambipolar, resistive interior),
                physics/Conductivity (sigma(r) table -> eta), docs/, tools/, tests/
EarthUns/       Earth single-fluid ideal MHD: split dipole, conservative MHD fluxes, CT, SSPRK2, small cases and verification tools
tests/          library + Mercury + shared-block tests;   MarsUns/tests/  Mars tests
docs/           Mercury-side and general documentation;   MarsUns/docs/Mars.md  Mars branch
case_template/  input templates installed by install.sh (config.yml + txt per step)
```
Executables: `build/Preprocess/mpcns_pre`, `build/MercuryUns/MercuryUns`, `build/MarsUns/MarsUns`, `build/LunarUns/LunarUns`, `build/EarthUns/EarthUns`.

Docs: [PLAN.md](PLAN.md) (plan + milestone status), docs/MercuryRun.md (Mercury state, open problems, read first when resuming), docs/Methods.md (math), docs/Multigrid.md, docs/Solver.md, MarsUns/docs/Mars.md, LunarUns/docs/Lunar.md.

Development records (Chinese): [Windows run issues and modification checklist](docs/WindowsRun.md); [Earth literature and roadmap](docs/EarthMagnetosphereRoadmap.md); [Earth implementation and bounded-case results](docs/EarthDevelopment.md); [previous grid assessment](docs/EarthConvergence.md); [latest positivity, dissipation and grid results](docs/EarthPositivity.md). Conservative CT energy flux, limited MUSCL and local fallback pass the bounded positivity regressions; global steady-state and magnetopause convergence remain unestablished. Build targets `EarthUns` and `test_earth`; use `EarthUns/tools/run_smoke.py` for historical startup checks and `run_convergence.py --method muscl --solar-wind-boundary` for the new bounded grid workflow.

Latest (2026-12-06): [Earth nonconformal CT fix and 180-second restart verification](docs/EarthNonconformalCT.md). The 59,007-cell three-level case reaches 180 s without rejected steps or non-conservative energy synchronization; uninterrupted and restarted checkpoints are byte-identical. Adds a low-beta refined-grid regression and the server-side XY/XZ postprocessor. This local repository is the source of truth for code, tests, documentation and later submission; remote deployments are debugging copies.

Earlier follow-up: [Earth initialization, boundary, transport and topology checks](docs/EarthStructure.md). Adds one-factor studies, an inner-region mass-flux ledger, independent field-line diagnostics, optional radial initialization and beta-gated hybrid fluxes, and verified fixed-geometry caching. These remain bounded development tests, not a validated global steady magnetosphere.
Earth now supports versioned checkpoints, repartitioned restarts, and conservative local-refinement continuation; see [Earth restart and transfer](docs/EarthRestart.md). The preprocessor preserves perturbation face fluxes and parent integrals, checks pressure, and rejects infeasible energy budgets. This does not establish long-time positivity or steady-state convergence on every refined grid.
Tests: inspect with `ctest --test-dir build -N`. For bounded Earth verification use `ctest --test-dir build -R '^test_earth(_startup|_restart|_nonconformal_positivity)?_np[12]$' -j1 --output-on-failure`; include `test_io`, `test_refine_spec` and `test_refine_mesh` for the eleven-test refinement/restart suite. The original full test list includes larger MPI launches and should not be run unchanged under a small process budget.

Output: ParaView reads the VTU/PVD files directly; for Tecplot convert with `tools/vtu2tec/vtu2tec.py` driven by `tools/vtu2tec/config.yml` (binary .plt, see docs/FileFormats.md).
