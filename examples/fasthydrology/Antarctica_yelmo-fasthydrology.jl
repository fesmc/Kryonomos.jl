## Two-way coupling of YelmoMirror (Yelmo's Fortran core) with a subglacial hydrology model, Antarctica.
## Antarctica twin of Greenland_yelmo-fasthydrology.jl: same structure and function names, so the two diff cleanly.
## Restarts from the yelmox ISMIP7 spin-up on ANT_GRID (ANT-16KM or ANT-32KM), which carries its own forcing.
## FASTHYDRO_BRANCH picks the hydrology (1 none, 2 K24, 3 HAB, 4 Shakti, 5 Aguamenti). How to run: README.md.

## Preamble ############################################################
# Run from examples/: that is where Project.toml/Manifest.toml live, and where the
# Fortran side resolves its relative input/ paths (input/yelmo_defaults.nml,
# input/yelmo_phys_const.nml) and ice_data/. This script lives one level down,
# so cd to the parent rather than to @__DIR__.
cd(dirname(@__DIR__))
import Pkg; Pkg.activate(get(ENV, "KRYO_PROJECT", "."))   # KRYO_PROJECT: e.g. a GPU copy of this env with its own LocalPreferences
#######################################################################

using Revise
using CairoMakie
using Oceananigans.Fields
using Oceananigans.Grids
using Oceananigans.AbstractOperations: Average
using Yelmo
using Yelmo: YelmoMirror                       # Fortran-backed backend: same physics, same nml,
                                                 # same data -- ccall into libyelmo_c_api.so instead
                                                 # of running Julia code directly.
using Yelmo.YelmoMirrorPar: YelmoMirrorParameters  # YelmoMirror's parameter type (structurally the
                                                 # same nml blocks as YelmoParameters, plus
                                                 # p.phys since Mirror keeps constants Fortran-side).
using IceSheetBenchmarks
using Statistics
using NCDatasets
using FastHydrology
using Shakti
using Kryonomos                                  # the coupling: src/ of this repository
using Kryonomos: dt_shakti_yr, time_end_shakti_yr, _kappa, _override_field, _nml_set

# ── Constants ─────────────────────────────────────────────────────────────────

# CODING_DIR: the folder holding Yelmo.jl (and its benchmarks). Defaults to the folder this repository sits in, so
# sibling checkouts (Kryonomos.jl, Yelmo.jl, Shakti.jl, FastHydrology.jl side by side) need no setting.
const CODING_DIR                   = get(ENV, "CODING_DIR", normpath(joinpath(@__DIR__, "..", "..", "..")))
const YELMO_PROJECT                = joinpath(CODING_DIR, "Yelmo.jl")
const ICE_SHEET_BENCHMARKS_PROJECT = joinpath(YELMO_PROJECT, "benchmarks/IceSheetBenchmarks")
const RUN_DIR                      = @__DIR__
# Antarctica input data (Julia backend): examples/ice_data/Antarctica/<ANT_GRID>/ (BedMachine topography).
# ANT_GRID picks the grid ("ANT-32KM" default, or "ANT-16KM"): data files, the Mirror namelist's
# &yelmo grid_name and the default ISMIP7 restart all follow it. The ISMIP7 Yelmo namelists of the 32 km
# (j32_ours) and 16 km (spinup_ANT-16KM_javi) spin-ups differ only in grid_name.
const ANT_GRID                     = get(ENV, "ANT_GRID", "ANT-32KM")
ANT_GRID in ("ANT-32KM", "ANT-16KM") || error("ANT_GRID must be 'ANT-32KM' or 'ANT-16KM', got '$ANT_GRID'")
const DATA_DIR                     = joinpath(dirname(RUN_DIR), "ice_data", "Antarctica", ANT_GRID)

# Julia backend: reuses run01/Greenland.nml's physics/solver settings verbatim -- every knob it sets is
# domain-agnostic Yelmo config, so only the *data* side differs per domain.
const YELMO_NML          = joinpath(dirname(RUN_DIR), "run01", "Greenland.nml")   # lives inside this repo, so always relative to it
const YELMO_REGIONS_FILE = joinpath(DATA_DIR, "$(ANT_GRID)_REGIONS.nc")
const YELMO_BASINS_FILE  = joinpath(DATA_DIR, "$(ANT_GRID)_BASINS-nasa.nc")
const YELMO_TOPO_FILE    = joinpath(DATA_DIR, "$(ANT_GRID)_TOPO-BedMachine.nc")

# Yelmo works in year-based units (velocities in m/yr, ATT in Pa^-3 yr^-1) while FastHydrology
# (and Shakti) work in SI/second-based units, so every field crossing the coupling is converted:
# K24/HAB/Aguamenti with FastHydrology's perYear2perSecond (365.25 d year), Shakti with Yelmo's own
# sec_year (Kryonomos.SEC_YEAR, 365.2422 d, the year Fortran converts C_frz back with). RHO_I, RHO_W and
# L_ICE (exported by Kryonomos) are Yelmo's &phys constants, so all models convert between ice, water and
# heat the same way. The basal source terms and the exchange back to Yelmo are Kryonomos's (src/yelmo.jl).

# Yelmo step and run length of the steady-state branches (none, K24, HAB, Aguamenti): their hydrology has no
# time step of its own and is re-solved from the Yelmo state at every coupling step. The Shakti branch is
# prognostic and has its own steps: DT_SHAKTI_HOURS, DT_YELMO_YR and TIME_END_SHAKTI_DAYS (Kryonomos.Settings).
const DT_YR       = parse(Float64, get(ENV, "DT_YR", "2.0"))
const TIME_END_YR = parse(Float64, get(ENV, "TIME_END_YR", "4.0"))

# The coupling framework and the K24, HAB, Shakti and Aguamenti couplings are the Kryonomos package (src/);
# their options are Kryonomos.Settings (environment variables, e.g. K24_KAPPA, SHAKTI_SHEET).

# ── Backend selection ────────────────────────────────────────────────────────
# "mirror" (default) — YelmoMirror, the Fortran-backed backend (ccall into libyelmo_c_api.so),
#                      the one for coupled runs.
# "yelmo"            — pure-Julia YelmoModel (FASTHYDRO_BACKEND=yelmo), for comparison only:
#                      much slower on these setups.
#
# Every coupling function below (Yelmo_to_FastHydrology_*!, FastHydrology_to_Yelmo_*!,
# couple_step!, step!, run!) is reused unchanged across both backends -- on the Yelmo side they
# only touch interior(...) fields, which both backends expose identically (FastHydrology's own
# fields are plain (Nx, Ny) matrices). What differs is model
# construction (build_yelmo vs build_yelmo_mirror) and how the "N_eff is set externally" flag
# is expressed: yhyd.bkt_N_closure = -1 in Julia's YelmoParameters (dyn.N_eff left alone) and
# hyd.bkt_N_closure = -1 in Fortran's &yhyd (N_CLOSURE_EXTERNAL -- apply_N_closure leaves
# hyd%now%N untouched) plus pushing N via the C API's hyd_N setter (yelmo_set_var2D,
# case("hyd_N")): calc_ydyn_neff's dyn%now%N_eff = hyd%now%N fast path then
# carries the pushed value through. Yelmo.jl's yelmo_sync! already pushes ylmo.dyn.N_eff under
# both cnames, so writing yelmo.dyn.N_eff in *_to_Yelmo_*! below reaches Fortran either way.
const BACKEND = lowercase(get(ENV, "FASTHYDRO_BACKEND", "mirror"))
BACKEND in ("yelmo", "mirror") ||
    error("FASTHYDRO_BACKEND must be 'yelmo' or 'mirror', got '$BACKEND'")

# The Mirror setup: the ISMIP7 spin-up of yelmox for this domain, restarted from its final state (optimised
# friction, spun-up temperature, its own smb/T_srf/Q_geo), with Antarctica_ismip7_mirror.nml handed to Fortran verbatim
# (YelmoMirror's nml_file). ISMIP7_RESTART (or YELMO_RESTART) picks another restart file.
get(ENV, "MIRROR_SETUP", "ismip7") == "ismip7" || error("MIRROR_SETUP: only \"ismip7\" exists (the old \"tutorial\" " *
    "cold start was removed: its namelists were never part of the repository)")
const YELMO_NML_ISMIP7  = joinpath(RUN_DIR, "Antarctica_ismip7_mirror.nml")
const ISMIP7_RESTART_DEFAULT = Dict(
    "ANT-32KM" => joinpath(homedir(), "yelmox/output/ismip7_ant/j32_ours/restart-30.000-kyr/yelmo_restart.nc"),
    "ANT-16KM" => "/albedo/work/user/taange001/yelmox_output/ismip7_ant/spinup_ANT-16KM_javi/seg3/restart-15.000-kyr/yelmo_restart.nc")
const ISMIP7_RESTART    = get(ENV, "ISMIP7_RESTART", ISMIP7_RESTART_DEFAULT[ANT_GRID])

# FASTHYDRO_BRANCH picks the coupling: 1 or "none" (Yelmo's own N_eff), 2 or "k24" (Kazmierczak et al. 2024),
# 3 or "hab" (height above buoyancy), 4 or "shakti", 5 or "aguamenti". YelmoMirror's Fortran yelmo_init cannot run twice
# in one process ("allocatable array is already allocated" in ydyn_alloc), so on the Mirror backend each run takes
# exactly one branch; the Julia backend (FASTHYDRO_BACKEND=yelmo) runs every branch in turn when it is unset.
const BRANCH_SEL = get(ENV, "FASTHYDRO_BRANCH", "")
const BRANCH_NAMES = ["none", "k24", "hab", "shakti", "aguamenti"]
function _branch_indices(n)
    if isempty(BRANCH_SEL)
        BACKEND == "mirror" && error("Set FASTHYDRO_BRANCH to the coupling to run: " *
            join(("$i/$(BRANCH_NAMES[i])" for i in 1:n), ", ") * " (YelmoMirror runs one branch per process).")
        return 1:n
    end
    i = something(tryparse(Int, BRANCH_SEL), findfirst(==(lowercase(BRANCH_SEL)), BRANCH_NAMES), 0)
    1 <= i <= n || error("FASTHYDRO_BRANCH = \"$BRANCH_SEL\": use 1-$n or one of $(BRANCH_NAMES[1:n])")
    return [i]
end

# ── Helpers ───────────────────────────────────────────────────────────────────



# ── Yelmo setup ───────────────────────────────────────────────────────────────

"""`external_neff = true` overrides `yhyd.bkt_N_closure` to -1 (see `setup_yelmo` for the full
rationale) -- only appropriate for a branch where hydrology coupling will actually push N_eff
every step. The "No coupling" branch must pass `external_neff = false` and keep the shared nml's
own method = 3 (van Pelt & Bueler till closure): nothing would ever push N_eff for it, so under
method = -1 it would stay at its Field-allocation default (zero) for the whole run -- a
frictionless bed."""
function build_yelmo_parameters(; external_neff::Bool)
    p = YelmoParameters(YELMO_NML, "Antarctica")

    # YELMO_NML (shared with the Greenland script) has domain = "Greenland" baked into its
    # &yelmo block; override it explicitly since nothing else here re-derives it from the
    # "Antarctica" name label above.
    yelmo = _override_field(p.yelmo, :domain, "Antarctica")
    p     = _override_field(p, :yelmo, yelmo)

    init_topo = _override_field(p.yelmo_init_topo, :init_topo_path, YELMO_TOPO_FILE)

    masks = _override_field(p.yelmo_masks, :regions_path, YELMO_REGIONS_FILE)
    masks = _override_field(masks,         :basins_path,  YELMO_BASINS_FILE)

    p = _override_field(p, :yelmo_init_topo, init_topo)
    p = _override_field(p, :yelmo_masks,     masks)

    if external_neff
        # run01/Greenland.nml keeps the default yhyd.bkt_N_closure = 3 (van Pelt & Bueler till
        # closure), which makes calc_ydyn_neff! *recompute* dyn.N_eff from the till water every step --
        # silently discarding whatever N_eff the coupling below just pushed in from K24/HAB/Shakti
        # before Yelmo.step! ever uses it. bkt_N_closure = -1 is the one setting that makes
        # calc_ydyn_neff! a no-op ("N_eff set externally -- leave alone", see
        # Yelmo.jl/src/dyn/neff.jl), so the pushed N_eff is what the velocity solve actually sees.
        # (Yelmo.jl's retired yneff.method carried this flag before.)
        yhyd = _override_field(p.yhyd, :bkt_N_closure, -1)
        p    = _override_field(p, :yhyd, yhyd)
    end

    return p
end

function build_yelmo(; external_neff::Bool)
    mkpath(RUN_DIR)

    for (path, label) in [
        (YELMO_NML,          "Yelmo namelist"),
        (YELMO_REGIONS_FILE, "regions file"),
        (YELMO_BASINS_FILE,  "basins file"),
        (YELMO_TOPO_FILE,    "topography file"),
    ]
        isfile(path) || error("Yelmo $label not found: $path")
    end

    p         = build_yelmo_parameters(; external_neff)
    benchmark = InitMIPBenchmark(YELMO_REGIONS_FILE)
    y         = YelmoModel(benchmark, 0.0; p, boundaries=:bounded, rundir=RUN_DIR)

    init_topo_load!(y; grad_lim_zb=p.ytopo.grad_lim_zb)
    init_masks!(y)
    fill!(interior(y.bnd.H_sed), 100.0)

    return p, y
end

"""The ISMIP7 namelist for one run: restart from `restart`, enthalpy thermodynamics with the capacity
basal BC (capacity from the hydrology when coupled, from Yelmo's own till bucket otherwise), and N_eff
set externally when coupled."""
function mirror_nml_ismip7(; external_neff::Bool, restart = get(ENV, "YELMO_RESTART", ISMIP7_RESTART))
    txt = read(YELMO_NML_ISMIP7, String)
    txt = _nml_set(txt, "yelmo", "restart", restart)
    txt = _nml_set(txt, "yelmo", "grid_name", ANT_GRID)
    txt = _nml_set(txt, "ytherm", "method", "enth")
    txt = _nml_set(txt, "ytherm", "basal_bc_method", "capacity")
    txt = _nml_set(txt, "ytherm", "cap_source", external_neff ? "hyd" : "till")
    external_neff && (txt = _nml_set(txt, "yhyd", "bkt_N_closure", -1))
    return txt
end

# rundir: one folder per Slurm job, so concurrent runs never share a namelist or output files
"""Mirror counterpart of `build_yelmo`. Unlike the Julia backend, Mirror's Fortran-side
`yelmo_init` reads topography/masks/regions itself from the nml's own
`ice_data/{domain}/{grid_name}/...` path templates, resolved relative to the process's current
working directory (`RUN_DIR`, since the preamble `cd`s there) -- see
`examples/ice_data/Antarctica/ANT-32KM/` for the symlinks this relies on (same data as
DATA_DIR, under the exact filenames the nml expects). No `init_topo_load!`/`init_masks!`
equivalent is needed here; Fortran does that itself during `yelmo_init`."""
function build_yelmo_mirror(; external_neff::Bool, alias = "fasthydro_mirror_ant",
                            rundir = joinpath(RUN_DIR, "runs", get(ENV, "SLURM_JOB_ID", "local")))
    mkpath(rundir)
    check_yelmo_build(joinpath(pkgdir(Yelmo), "yelmo", "libyelmo", "include", "libyelmo_c_api.so"))
    nml = joinpath(rundir, alias * "_Antarctica.nml")
    write(nml, mirror_nml_ismip7(; external_neff))
    p = YelmoMirrorParameters(nml, "Antarctica")   # Julia-side view (constants, dt_min, H_ice_thin)
    y = YelmoMirror(p, 0.0; alias, rundir, overwrite = true, nml_file = nml)
    # smb, T_srf, Q_geo, cb_ref, ... come from the restart (read in init_state!)
    return p, y
end

"""Fresh, initialised Yelmo model on the backend FASTHYDRO_BACKEND picks (see `Kryonomos.init_yelmo`)."""
setup_yelmo(; external_neff::Bool) = init_yelmo(BACKEND == "mirror" ? build_yelmo_mirror : build_yelmo; external_neff)

# ── Plotting (dispatched on simulation type) ──────────────────────────────────

"""Visualize effective pressure N, dispatched on whichever FastHydrology simulation type is active."""
plot_N(sim::SteadyStateSimulation, title; kwargs...) =
    visualize_field(sim.grid, sim.state.N; plot_title = "Effective pressure: " * title, kwargs...)

function plot_N(sim::TimeSimulation{<:ShaktiHydroModel}, title; kwargs...)
    shakti_sim = sim.model.sim
    visualize_field(shakti_sim.grid.x, shakti_sim.grid.y, shakti_sim.state.N; plot_title = "Effective pressure: " * title, kwargs...)
end

function main()

    # ── Run ───────────────────────────────────────────────────────────────────────

    @info "Running the FastHydrology coupling" backend=BACKEND branch=BRANCH_SEL

    plot_title_list    = ["No coupling", "K24 coupling", "HAB coupling", "Shakti coupling", "Aguamenti coupling"]
    # external_neff must match each branch's coupling: false for "No coupling" (nothing pushes
    # N_eff, so Yelmo's own till closure must stay active), true for the hydrology-coupled
    # branches (see build_yelmo_parameters / setup_yelmo).
    external_neff_list = [false, true, true, true, true]
    make_coupling_list = [
        yelmo -> NoCoupling(),
        yelmo -> CoupledHydrology(build_hydrology_sim_K24(yelmo)),
        yelmo -> CoupledHydrology(build_hydrology_sim_HAB(yelmo)),
        yelmo -> CoupledHydrology(build_hydrology_sim_Shakti(yelmo, dt_shakti_yr()); frozen_bed_threshold = settings().frozen_bed_threshold),
        yelmo -> CoupledHydrology(build_hydrology_sim_Aguamenti(yelmo; kappa = _kappa(yelmo))),
    ]

    branch_indices = _branch_indices(length(make_coupling_list))   # FASTHYDRO_BRANCH, see BRANCH_SEL

    for idx in branch_indices
        make_coupling = make_coupling_list[idx]

        # Fresh Yelmo model per branch, so all start from the same t=0 state --
        # otherwise each branch would continue from wherever the previous one left off.
        yelmo    = setup_yelmo(; external_neff = external_neff_list[idx])
        coupling = make_coupling(yelmo)
        install_ub_hook!(coupling, yelmo)

        # Run the total time simulation. Shakti runs at its own much shorter/finer
        # dt/time_end (Kryonomos.Settings: DT_SHAKTI_HOURS, TIME_END_SHAKTI_DAYS) -- everything else keeps
        # the shared DT_YR/TIME_END_YR.
        dt_this       = idx == 4 ? dt_shakti_yr()       : DT_YR
        time_end_this = idx == 4 ? time_end_shakti_yr() : TIME_END_YR
        slug = lowercase(replace(plot_title_list[idx], " " => "_")) * (BACKEND == "mirror" ? "_mirror" : "")
        @time Kryonomos.run!(coupling, yelmo; dt=dt_this, time_end=time_end_this, output=open_output(yelmo, slug))

        # Plots go next to the run's namelist and output (runs/<job id>/), not to a display.
        if coupling isa CoupledHydrology
            plot_N(coupling.sim, plot_title_list[idx]; display_flag = false, savefig_path = joinpath(yelmo.rundir, "N_$(slug).png"))
        end
        visualize_field(xnodes(yelmo.dyn.uxy_s), ynodes(yelmo.dyn.uxy_s), interior(yelmo.dyn.uxy_s, :, :, 1);
            plot_title    = "Surface horizontal velocity magnitude: " * plot_title_list[idx],
            display_flag  = false,
            savefig_path  = joinpath(yelmo.rundir, "uxy_s_$(slug).png"),
        )

    end

end

# KRYO_NO_MAIN=1 lets another script include this file for its setup functions without running the smoke test.
get(ENV, "KRYO_NO_MAIN", "") == "" && main()
