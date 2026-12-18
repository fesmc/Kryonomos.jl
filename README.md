# Kryonomos.jl

*The law of the cold: coupled ice-sheet modeling.*

A Julia package for running the [Yelmo.jl](https://github.com/fesmc/Yelmo.jl) ice-sheet
model coupled to the systems that drive it (subglacial hydrology, solid-Earth deformation),
with worked examples.

The ice sheet is the core. Each coupling wires one more system to it and runs the whole
loop: build the models, push the coupled fields in, step, pull the response back out.

```
src/                    the Kryonomos package: the Yelmo ↔ hydrology coupling (using Kryonomos)
test/                   unit tests (settings, namelist editing)
examples/fasthydrology/ drivers and run scripts for Antarctica and Greenland
examples/fastisostasy/  Yelmo ↔ FastIsostasy demonstration
```

| Example | Coupling | Status |
|---|---|---|
| `examples/fasthydrology/` | Yelmo ↔ subglacial hydrology (two-way) | main example, tested on Antarctica and Greenland |
| `examples/fastisostasy/` | Yelmo ↔ [FastIsostasy.jl](https://github.com/JanJereczek/FastIsostasy.jl) | smaller demonstration |

## Ice sheet ↔ subglacial hydrology (`examples/fasthydrology/`)

Yelmo runs as **`YelmoMirror`**: the Fortran Yelmo core driven from Julia through
`libyelmo_c_api.so`. Each coupling step Yelmo hands the hydrology its ice thickness, bed,
basal velocity, basal melt and frictional heat. The hydrology returns the effective pressure
`N_eff` that Yelmo's friction law uses, and the freeze-on capacity for Yelmo's basal thermal
boundary condition.

`FASTHYDRO_BRANCH` picks the hydrology model, by number or name:

| Branch | Hydrology | Kind |
|---|---|---|
| `1` / `none` | Yelmo's own till model (reference run) | — |
| `2` / `k24` | Kazmierczak et al. (2024), [FastHydrology.jl](https://github.com/fesmc/FastHydrology.jl) | steady state |
| `3` / `hab` | height above buoyancy, FastHydrology.jl | steady state |
| `4` / `shakti` | [Shakti.jl](https://github.com/fesmc/Shakti.jl) (GlaDS-2 sheet), on the GPU | time-evolving |
| `5` / `aguamenti` | Aguamenti, FastHydrology.jl | steady state |

Two domains, both restarted from a yelmox ISMIP7 spin-up (friction, temperature and forcing
come from the restart file):

| Driver | Grid |
|---|---|
| `Antarctica_yelmo-fasthydrology.jl` | `ANT-32KM` (default) or `ANT-16KM`, set with `ANT_GRID` |
| `Greenland_yelmo-fasthydrology.jl` | `GRL-16KM` |

Tested: every branch on both domains, and a full year of Shakti on AIS-16 km with 1-day steps
(all 365 steps converge, about 3 minutes on one A100).

### Setup (once)

1. **Sibling checkouts.** Put these next to each other in one folder:
   `Kryonomos.jl`, `Yelmo.jl`, `Shakti.jl`, `FastHydrology.jl`.
   `Project.toml` (the package) and `examples/Project.toml` (the examples, which load the
   package from `..`) both find them by relative path.
2. **Yelmo's Fortran library.** Configure Yelmo's Fortran build for your machine
   (Yelmo.jl README), then run `examples/fasthydrology/build_libyelmo.sh`.
   It builds `libyelmo_c_api.so` and records the commits it was built from. Each run checks
   that record, so a library that no longer matches the Yelmo source stops the run
   instead of being used silently.
3. **Data links in `examples/`** (not repository content):
   ```bash
   cd examples
   ln -s /albedo/work/projects/p_forclima/ice_data ice_data
   ln -s /albedo/work/projects/p_forclima/fesmdata fesmdata
   ln -s ../../Yelmo.jl/yelmo/input                input
   ```
   The paths shown are albedo's. Elsewhere, link your own copies.
4. **Julia environment.** Instantiate it:
   ```bash
   julia --project=examples -e 'using Pkg; Pkg.instantiate()'
   ```
   On albedo, add `examples/LocalPreferences.toml` so CUDA matches the A100 driver:
   ```toml
   [CUDA_Runtime_jll]
   version = "12.2"
   ```
   `KRYO_PROJECT` points a run at another environment (for example, one that pins different
   checkouts of the sibling packages).
5. **Restart files.** The defaults are the ISMIP7 spin-ups on albedo (see
   `ISMIP7_RESTART_DEFAULT` in the Antarctica driver). Set `ISMIP7_RESTART` to use another.

### Run

On albedo, submit from the `Kryonomos.jl` root. The job requests one A100 GPU node:

```bash
FASTHYDRO_BRANCH=shakti ANT_GRID=ANT-16KM sbatch examples/fasthydrology/run_albedo.sh
```

```bash
DOMAIN=Greenland FASTHYDRO_BRANCH=k24 sbatch examples/fasthydrology/run_albedo.sh
```

The job log is `kryo_<job id>.out`. Everything the run writes goes to
`examples/fasthydrology/runs/<job id>/`:
- its Yelmo namelist
- the NetCDF output `yelmo_<branch>.nc`, with `N_eff` in it
- the plots `N_*.png` and `uxy_s_*.png`

Without Slurm, run a driver directly:

```bash
FASTHYDRO_BRANCH=2 julia examples/fasthydrology/Antarctica_yelmo-fasthydrology.jl
```

YelmoMirror can start only once per Julia process, so each run is one branch.

### Settings

Every setting is an environment variable. The main ones:

| Variable | Default | Meaning |
|---|---|---|
| `FASTHYDRO_BRANCH` | — | hydrology: `1`–`5` or `none`, `k24`, `hab`, `shakti`, `aguamenti` |
| `DOMAIN` | `Antarctica` | `Antarctica` or `Greenland` (`run_albedo.sh` only) |
| `ANT_GRID` | `ANT-32KM` | `ANT-32KM` or `ANT-16KM` |
| `ISMIP7_RESTART` | albedo spin-up | Yelmo restart file to start from |
| `DT_YR`, `TIME_END_YR` | `2`, `4` | step and length [yr] of the steady-state branches |
| `DT_SHAKTI_HOURS` | `2` | Shakti step [h]; 24 works well on AIS-16 km |
| `DT_YELMO_YR` | `0.02` | Yelmo step inside a Shakti run [yr] |
| `TIME_END_SHAKTI_DAYS` | `5` | Shakti run length [days] |
| `SHAKTI_SOLVER` | `lu` (`cudss` on a GPU in `run_albedo.sh`) | head solver: `lu`, `cudss`, `bicgstab` |
| `OUTPUT_DT_YR` | `end` | NetCDF output: `end` writes start and end, a number writes every that many years, `0` turns it off |
| `KRYO_PROJECT` | `examples/` | Julia environment to run in |
| `CODING_DIR` | folder holding this repo | where `Yelmo.jl` is |

The coupling's own settings (Shakti's sheet, solver, frozen bed, ...) are listed with their
defaults in the docstring of `Kryonomos.Settings` (`src/settings.jl`). They are read from the
environment when a run first needs them, or set from a script:

```julia
using Kryonomos
settings!(dt_yelmo_yr = 0.05, frozen_bed_threshold = nothing)
```

K24's `K24_*` knobs are in the drivers, each next to its definition with a comment.

### Faster start: a system image

A short run spends most of its time loading and compiling Julia packages. A system image with
the heavy dependencies precompiled cuts that: 5 Shakti days on AIS-16 km take 86 s instead of
123 s. Build it once per environment:

```bash
KRYO_PROJECT=$PWD/examples sbatch examples/fasthydrology/sysimage/build_sysimage.sh
```

The build takes about 20 minutes. It writes `kryo_sysimage.so` into `KRYO_PROJECT`, and
`run_albedo.sh` uses it automatically from then on. The first run with a new image takes about
5 minutes, because Julia recompiles the packages outside the image once. Rebuild it after updating packages in that
environment. Our own packages (Kryonomos, Yelmo, Shakti, FastHydrology) are left out of the image on
purpose, so edits to them take effect without a rebuild.

### Code layout

```
src/
  Kryonomos.jl                        the module and its exports
  settings.jl                         constants and run settings (Settings, settings!)
  framework.jl                        coupling types, time loop (Kryonomos.run!), output
  yelmo.jl                            the Yelmo side of every coupling (init_yelmo, masks, basal terms)
  shakti.jl, hab.jl, aguamenti.jl     one file per hydrology model
examples/fasthydrology/
  Antarctica_yelmo-fasthydrology.jl   driver: Yelmo setup, K24 coupling, main()
  Greenland_yelmo-fasthydrology.jl    the same for Greenland
  *_ismip7_mirror.nml                 Yelmo namelists of the ISMIP7 restarts
  run_albedo.sh                       Slurm job script
  build_libyelmo.sh                   builds Yelmo's Fortran library
  sysimage/                           system image build
  Antarctica_k24_spinup.jl            K24 spin-up driver (work in progress)
```

A driver builds Yelmo for its domain and hands it to the package:

```julia
using Kryonomos
yelmo    = init_yelmo(build_yelmo_mirror; external_neff = true)   # build_yelmo_mirror: the driver's
coupling = CoupledHydrology(build_hydrology_sim_HAB(yelmo))
Kryonomos.run!(coupling, yelmo; dt = 2.0, time_end = 4.0, output = open_output(yelmo, "hab"))
```

A new hydrology model plugs in by adding a method to `Kryonomos.couple_step!` (steady-state
models) or `Kryonomos._step!` (time-evolving models), as the drivers do for K24. See
`src/framework.jl`. The K24 coupling stays in the drivers because its Antarctica version carries
spin-up experiments. Unit tests: `julia --project=examples test/runtests.jl`.

## Ice sheet ↔ solid Earth (`examples/fastisostasy/`)

Bedrock responding to the ice load through FastIsostasy.jl, on Greenland. The folder has its
own environment (`examples/fastisostasy/Project.toml`), because FastIsostasy's dependencies
conflict with Shakti's.

| Script | Yelmo backend |
|---|---|
| `Greenland_yelmo-fastisostasy.jl` | `YelmoMirror` (Fortran) |
| `Greenland_yelmo-fastisostasy-native.jl` | `YelmoModel` (pure Julia) |
