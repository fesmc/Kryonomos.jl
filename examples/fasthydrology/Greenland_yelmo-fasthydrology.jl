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

# ── Constants ─────────────────────────────────────────────────────────────────

# CODING_DIR defaults to this machine's layout but is overridable (e.g. on a cluster where
# sibling repos live somewhere else) via the CODING_DIR environment variable.
const CODING_DIR                   = get(ENV, "CODING_DIR", "/Users/taange001/Documents/Coding")
const YELMO_PROJECT                = joinpath(CODING_DIR, "Yelmo.jl")
const ICE_SHEET_BENCHMARKS_PROJECT = joinpath(YELMO_PROJECT, "benchmarks/IceSheetBenchmarks")
const RUN_DIR                      = @__DIR__
const DATA_DIR                     = joinpath(YELMO_PROJECT, "benchmarks/initmip-grl/data/GRL-16KM")
const PLOT_DIR                     = joinpath(dirname(RUN_DIR), "plots")

const YELMO_NML          = joinpath(dirname(RUN_DIR), "run01", "Greenland.nml")   # lives inside this repo, so always relative to it
const YELMO_REGIONS_FILE = joinpath(DATA_DIR, "GRL-16KM_REGIONS.nc")
const YELMO_BASINS_FILE  = joinpath(DATA_DIR, "GRL-16KM_BASINS-nasa.nc")
const YELMO_TOPO_FILE    = joinpath(DATA_DIR, "GRL-16KM_TOPO-M17-v5.nc")
const GHF_FILE           = joinpath(dirname(RUN_DIR), "ice_data/Greenland/GRL-16KM/GRL-16KM_GHF-S04.nc")
const CLIMATE_FILE       = joinpath(dirname(RUN_DIR), "ice_data/Greenland/GRL-16KM/GRL-16KM_MARv3.11-ERA_annmean_1961-1990.nc")
const BMB_SHLF_CONST     = -0.5   # [m/yr]

# Yelmo works in year-based units (velocities in m/yr, ATT in Pa^-3 yr^-1) while FastHydrology
# (and Shakti) work in SI/second-based units, so every field crossing the coupling is converted:
# K24/HAB with FastHydrology's perYear2perSecond (365.25 d year), Shakti with Yelmo's own sec_year
# (365.2422 d, SEC_YEAR in shakti_coupling.jl, the year Fortran converts C_frz back with). RHO_I and L_ICE are Yelmo's (&phys rho_ice, L_ice) and are passed to K24 and
# Shakti too, so all three convert between ice, water and heat the same way.
const RHO_I = 910.0
const RHO_W = 1000.0
const L_ICE = 333500.0

# ── Basal source terms and the hydrology -> thermodynamics exchange ──────────
# K24 and Shakti build their water source from the terms of the basal melt rate: geothermal heat G,
# heat conducted into the ice q_T (Yelmo's Q_ice_b) and the frictional / dissipation heat they
# compute themselves, plus water reaching the bed from above, i_eb (Yelmo's melt_int, the englacial
# water drained to the bed). In return they hand Yelmo's capacity basal boundary condition the
# freeze-on capacity C_frz and the water-side heat Q_diss (+ Q_sens), pushed into hyd%now with
# ytherm.cap_source = "hyd" (Mirror backend only; the Julia backend has no capacity rule yet).

"""Heat conducted from the bed into the ice [W/m^2] (Yelmo's Q_ice_b, mW/m^2)."""
_q_T(yelmo) = interior(yelmo.thrm.Q_ice_b, :, :, 1) .* 1e-3
# Heat from below [W/m^2] for the hydrology's melt balance: the flux at the top of Yelmo's bedrock
# column (Q_rock), which is what Yelmo's own basal balance uses -- not Q_geo at depth, which differs
# while the bedrock is still warming. With Q_geo, L*mdot = G + Q_b + Q_wat - q_T is off from Yelmo's
# balance by Q_geo - Q_rock. SHAKTI_G_SOURCE=geo restores the old behaviour.
const G_SOURCE = get(ENV, "SHAKTI_G_SOURCE", "rock")
_G(yelmo) = interior(G_SOURCE == "geo" ? yelmo.bnd.Q_geo : yelmo.thrm.Q_rock, :, :, 1) .* 1e-3

"""Englacial water drained to the bed [m/yr ice equivalent] (Yelmo's melt_int; zero where the
backend does not provide it)."""
_melt_int(yelmo) = hasproperty(yelmo.thrm, :melt_int) ? interior(yelmo.thrm.melt_int, :, :, 1) :
                   zeros(size(interior(yelmo.thrm.Q_ice_b, :, :, 1)))

"""Push the hydrology's capacity and water-side heat into Yelmo (SI units); Mirror backend only."""
_push_exchange!(yelmo; kwargs...) = BACKEND == "mirror" && get(ENV, "K24_CAP", "hyd") == "hyd" ? Yelmo.yelmo_set_hydrology_exchange!(yelmo; kwargs...) : nothing

# Outer (Yelmo) timestep and total run length, shared by every coupling branch. K24/HAB are
# steady-state (no internal dt of their own -- they just re-solve from whatever Yelmo state is
# pushed in each step), so DT_YR only really matters for Shakti, which is genuinely time-evolving:
# its own internal dt (see build_hydrology_sim_Shakti) is set equal to DT_YR (in seconds) rather
# than sub-cycled at Shakti's own finer native timestep, so one Shakti step covers exactly one
# Yelmo step. This is deliberately not physically resolved for Shakti's fast subglacial-flow
# timescale -- kept cheap (few steps) purely to check the push/step/pull cycle runs end to end and
# every field is properly refreshed, not to produce a physically converged Shakti run.
const DT_YR       = 2.0
const TIME_END_YR = 4.0

# Shakti coupling (Shakti >= 1.0): its configuration (SHAKTI_SHEET, SHAKTI_SOLVER, DT_SHAKTI_HOURS,
# DT_YELMO_YR, FROZEN_BED_THRESHOLD, ...) and the Yelmo <-> Shakti exchange, shared with the other
# ice-sheet driver.
include(joinpath(@__DIR__, "shakti_coupling.jl"))
include(joinpath(@__DIR__, "yelmo_build_check.jl"))

# ── Backend selection ────────────────────────────────────────────────────────
# "yelmo" (default) — pure-Julia YelmoModel, as this script has always run.
# "mirror"           — YelmoMirror, the Fortran-backed backend (ccall into libyelmo_c_api.so).
#                       Set FASTHYDRO_BACKEND=mirror to use this instead.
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
const BACKEND = lowercase(get(ENV, "FASTHYDRO_BACKEND", "yelmo"))
BACKEND in ("yelmo", "mirror") ||
    error("FASTHYDRO_BACKEND must be 'yelmo' or 'mirror', got '$BACKEND'")

# Mirror-only: same physics as YELMO_NML, minus one key (`nml_yneff`) that Julia's backend
# tolerates but Fortran's nml_validate rejects as unknown -- see that file's header comment.
# Shared with tutorial_yelmo_greenland.jl (same InitMIP-Greenland setup), not duplicated here.
const YELMO_NML_MIRROR = joinpath(dirname(RUN_DIR), "tutorial", "Greenland_mirror.nml")

# MIRROR_SETUP = "ismip7" (default): the ISMIP7 GRL-16KM spin-up of yelmox, restarted from its 15 kyr
# state (optimised friction, spun-up temperature, its own smb/T_srf/Q_geo), with the namelist
# Greenland_ismip7_mirror.nml passed to Fortran verbatim (YelmoMirror's nml_file), so no key is lost
# in the Julia parameter structs. "tutorial": the older cold-start setup (YELMO_NML_MIRROR, constant
# cf_ref, MAR forcing pushed from Julia).
const MIRROR_SETUP      = get(ENV, "MIRROR_SETUP", "ismip7")
const YELMO_NML_ISMIP7  = joinpath(RUN_DIR, "Greenland_ismip7_mirror.nml")
const ISMIP7_RESTART    = get(ENV, "ISMIP7_RESTART",
                              joinpath(homedir(), "yelmox/output/ismip7_grl/spinup_GRL-16KM/restart-15.000-kyr/yelmo_restart.nc"))

# Mirror-only workaround: YelmoMirror's Fortran-side yelmo_init cannot safely be called a
# second time in the same process when building from a file-based grid (grid=nothing, as
# build_yelmo_mirror does below) -- observed to crash in ydyn_alloc ("allocatable array is
# already allocated") on the second of four sequential branch builds. This is a pre-existing
# Fortran-side issue unrelated to the hydrology coupling this script tests (crashes allocating
# plain velocity-diagnostic arrays, nothing hydrology- or N_eff-specific), not root-caused here
# -- out of scope for wiring up the coupling. Workaround: run one branch per process. When set,
# FASTHYDRO_BRANCH restricts main()'s loop to that single 1-based branch index; unset (the
# "yelmo" backend's normal mode) runs all four branches in one process, as before.
const BRANCH_SEL = get(ENV, "FASTHYDRO_BRANCH", "")

# ── Helpers ───────────────────────────────────────────────────────────────────

"""Replace field `f` in struct `s` with value `v`, returning a new instance."""
function _override_field(s, f::Symbol, v)
    vals = (n === f ? v : getfield(s, n) for n in fieldnames(typeof(s)))
    return typeof(s)(vals...)
end

"""Compute a lazy `BinaryOperation` and return the interior 2-D slice."""
function _compute_interior(op)
    result = Field(op)
    compute!(result)
    return interior(result, :, :, 1)
end

"""FastHydrology (>= 3) mask codes from Yelmo's own labels, as `load_yelmox` does: grounded ice GROUNDED, every
other cell an outlet (ice-free land LAND, floating ice and open water OCEAN)."""
function _fh_mask(y)
    g = _compute_interior(y.tpo.f_ice * y.tpo.f_grnd) .> 0
    h = Array(interior(y.tpo.H_ice, :, :, 1))
    b = Array(interior(y.bnd.z_bed, :, :, 1))
    return map((gc, hc, bc) -> gc ? FastHydrology.GROUNDED : (hc <= 0 && bc >= 0) ? FastHydrology.LAND : FastHydrology.OCEAN, g, h, b)
end

# ── Yelmo setup ───────────────────────────────────────────────────────────────

"""`external_neff = true` overrides `yhyd.bkt_N_closure` to -1 (see `setup_yelmo` for the full
rationale) -- only appropriate for a branch where hydrology coupling will actually push N_eff
every step. The "No coupling" branch must pass `external_neff = false` and keep the shared nml's
own method = 3 (van Pelt & Bueler till closure): nothing would ever push N_eff for it, so under
method = -1 it would stay at its Field-allocation default (zero) for the whole run -- a
frictionless bed."""
function build_yelmo_parameters(; external_neff::Bool)
    p = YelmoParameters(YELMO_NML, "Greenland")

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

"""Mirror counterpart of `build_yelmo_parameters`. `external_neff = true` overrides
`hyd.bkt_N_closure` to `-1` -- the same flag as the Julia backend's `yhyd.bkt_N_closure = -1`
(see `build_yelmo_parameters`'s docstring for the full rationale, and
`yelmo/src/yelmo_dynamics.f90::calc_ydyn_neff` for the Fortran-side bypass this flag controls).
Same contract as the Julia backend: only appropriate for a branch that will actually push
N_eff every step. "No coupling" must pass `external_neff = false` and keep the shared nml's own
&yhyd default (`bkt_N_closure = 3`, till closure), so `calc_ydyn_neff` keeps recomputing `dyn%now%N_eff`
from `hyd%now%N` (FastHydrology's till closure) every step -- nothing ever pushes N_eff for
that branch, same reasoning as `bkt_N_closure = 3` on the Julia side."""
function build_yelmo_parameters_mirror(; external_neff::Bool)
    p = YelmoMirrorParameters(YELMO_NML_MIRROR, "Greenland")
    # YELMO_RESTART: start from a full Yelmo restart (e.g. a spun-up state) instead of the cold start
    rs = get(ENV, "YELMO_RESTART", "None")
    rs == "None" || (p = _override_field(p, :yelmo, _override_field(p.yelmo, :restart, rs)))

    if external_neff
        hyd = _override_field(p.hyd, :bkt_N_closure, -1)
        p   = _override_field(p, :hyd, hyd)
        # the external hydrology also supplies the freeze-on capacity (see _push_exchange!); the
        # capacity basal BC exists only in the enthalpy solver
        ytherm = _override_field(p.ytherm, :cap_source, "hyd")
        ytherm = _override_field(ytherm, :method, "enth")
        p      = _override_field(p, :ytherm, ytherm)
    end

    return p
end

"""Mirror counterpart of `build_yelmo`. Unlike the Julia backend, Mirror's Fortran-side
`yelmo_init` reads topography/masks/regions itself from the nml's own
`ice_data/{domain}/{grid_name}/...` path templates, resolved relative to the process's current
working directory (`RUN_DIR`, since the preamble `cd`s there) -- see
`examples/ice_data/Greenland/GRL-16KM/` for the symlinks this relies on (same data as
DATA_DIR, under the exact filenames the nml expects). No `init_topo_load!`/`init_masks!`
equivalent is needed here; Fortran does that itself during `yelmo_init`."""
_nml_val(v::Bool) = v ? ".true." : ".false."
_nml_val(v::AbstractString) = "'" * v * "'"
_nml_val(v) = string(v)

"""Set `key = value` in namelist group `&group` of `txt` (replacing the key or appending it)."""
function _nml_set(txt::AbstractString, group::AbstractString, key::AbstractString, val)
    m = match(Regex("^&$(group)[ \\t]*\\n(.*?)^/", "ms"), txt)
    m === nothing && error("namelist group &$group not found")
    lines = split(chomp(m.captures[1]), '\n')
    i = findfirst(l -> (k = match(r"^\s*(\w+)\s*=", l); k !== nothing && lowercase(k.captures[1]) == lowercase(key)), lines)
    newl = " $(key) = $(_nml_val(val))"
    i === nothing ? push!(lines, newl) : (lines[i] = newl)
    return txt[1:prevind(txt, m.offset)] * "&$(group)\n" * join(lines, "\n") * "\n/" * txt[m.offset + ncodeunits(m.match):end]
end

"""The ISMIP7 namelist for one run: restart from `restart`, enthalpy thermodynamics with the capacity
basal BC (capacity from the hydrology when coupled, from Yelmo's own till bucket otherwise), and N_eff
set externally when coupled."""
function mirror_nml_ismip7(; external_neff::Bool, restart = get(ENV, "YELMO_RESTART", ISMIP7_RESTART))
    txt = read(YELMO_NML_ISMIP7, String)
    txt = _nml_set(txt, "yelmo", "restart", restart)
    # YELMO_THERM=temp keeps the namelist's own ytherm (the 'temp' scheme with Yelmo's default basal BC,
    # as the K24 spin-up of yelmox ran) instead of enthalpy + the capacity BC.
    if get(ENV, "YELMO_THERM", "enth") == "enth"
        txt = _nml_set(txt, "ytherm", "method", "enth")
        txt = _nml_set(txt, "ytherm", "basal_bc_method", "capacity")
        txt = _nml_set(txt, "ytherm", "cap_source", (external_neff && get(ENV, "K24_CAP", "hyd") == "hyd") || get(ENV, "K24_CAP", "") == "fort" ? "hyd" : "till")   # K24_CAP=till: Yelmo's own capacity even when coupled
    end
    external_neff && (txt = _nml_set(txt, "yhyd", "bkt_N_closure", -1))
    if get(ENV, "YELMO_YHYD_K24", "0") == "1"   # K24 inside Fortran Yelmo (sliding law 4), as the yelmox spin-up ran it
        txt = _nml_set(txt, "yhyd", "method_transport", 1)
        txt = _nml_set(txt, "yhyd", "k24_sliding_law", 4)
    end
    haskey(ENV, "YELMO_CAP_COLD_TOL") && error("YELMO_CAP_COLD_TOL: ytherm.cap_cold_tol was removed from Yelmo (10634c9, replaced by the sensible heat to warm the base in bmb_star)")
    haskey(ENV, "YELMO_QB_METHOD") && (txt = _nml_set(txt, "ytherm", "qb_method", parse(Int, ENV["YELMO_QB_METHOD"])))   # Yelmo basal frictional heating form (1 faces, 2 faces at quadrature nodes, 3 simple stagger, 4 quadrature)
    return txt
end

# rundir: one folder per Slurm job, so concurrent runs never share a namelist or output files
function build_yelmo_mirror(; external_neff::Bool, alias = "fasthydro_mirror",
                            rundir = joinpath(RUN_DIR, "runs", get(ENV, "SLURM_JOB_ID", "local")))
    mkpath(rundir)
    check_yelmo_build(joinpath(pkgdir(Yelmo), "yelmo", "libyelmo", "include", "libyelmo_c_api.so"))
    if MIRROR_SETUP == "ismip7"
        nml = joinpath(rundir, alias * "_Greenland.nml")
        write(nml, mirror_nml_ismip7(; external_neff))
        p = YelmoMirrorParameters(nml, "Greenland")   # Julia-side view (constants, dt_min, H_ice_thin)
        y = YelmoMirror(p, 0.0; alias, rundir, overwrite = true, nml_file = nml)
        # smb, T_srf, Q_geo, cb_ref, ... come from the restart (read in init_state!)
    else
        isfile(YELMO_NML_MIRROR) || error("Yelmo Mirror namelist not found: $YELMO_NML_MIRROR")
        p = build_yelmo_parameters_mirror(; external_neff)
        y = YelmoMirror(p, 0.0; alias, rundir, overwrite = true)
        fill!(interior(y.bnd.H_sed), 100.0)
        apply_forcing_mirror!(y, p.phys.rho_ice, p.phys.rho_w)
    end
    return p, y
end

# ── Coupling type hierarchy ───────────────────────────────────────────────────

_read2d!(dest::AbstractMatrix, filename, varname) = NCDataset(ds -> (dest .= ds[varname][:, :]), filename)

"""Present-day forcing for the Mirror backend (as tutorial_yelmo_greenland_hydrology_mirror.jl):
MAR 1961-1990 smb and surface temperature, Shapiro & Ritzwoller (2004) geothermal heat flux,
constant shelf melt. Without it the Fortran side runs with smb = T_srf = Q_geo = 0 (T_srf in K),
i.e. a 0 K surface and no geothermal heat, which drives the whole bed far below melting."""
function apply_forcing_mirror!(y, rho_ice, rho_w)
    smb_conv  = 1.0e-3 * rho_w / rho_ice
    smb_raw   = zeros(size(interior(y.bnd.smb_ref))[1:2])
    T_srf_raw = zeros(size(smb_raw))
    _read2d!(smb_raw,   CLIMATE_FILE, "smb")
    _read2d!(T_srf_raw, CLIMATE_FILE, "T_srf")
    interior(y.bnd.smb_ref)[:, :, 1] .= smb_raw .* smb_conv
    interior(y.bnd.T_srf)[:, :, 1]   .= T_srf_raw .+ 273.15
    smb   = @view interior(y.bnd.smb_ref)[:, :, 1]
    H_ice = @view interior(y.tpo.H_ice)[:, :, 1]
    @. smb = ifelse(H_ice <= 0.0, smb - 2.0, smb)
    _read2d!((@view interior(y.bnd.Q_geo)[:, :, 1]), GHF_FILE, "ghf")
    fill!(interior(y.bnd.bmb_shlf), BMB_SHLF_CONST)
    fill!(interior(y.bnd.z_sl), 0.0)
    return y
end

abstract type HydrologyCoupling end

"""Fully coupled: Yelmo ↔ FastHydrology exchange each timestep. `S` is whichever FastHydrology
simulation type (`SteadyStateSimulation{KazmierczakHydroModel}`, `SteadyStateSimulation{HABHydroModel}`,
or `TimeSimulation{ShaktiHydroModel}`) `build_hydrology_sim_*` below produced -- `couple_step!`
dispatches on `sim.model`'s type to run the right coupling for whichever one is active.

`frozen_bed_threshold`: see [`FROZEN_BED_THRESHOLD`](@ref)'s own definition above (a `T_prime_b` threshold in K, or `nothing`) -- forwarded to
`couple_step!` every step (only the Shakti method does anything with it)."""
struct CoupledHydrology{S, FB} <: HydrologyCoupling
    sim::S
    frozen_bed_threshold::FB
end
CoupledHydrology(sim; frozen_bed_threshold = nothing) = CoupledHydrology(sim, frozen_bed_threshold)

"""No hydrology: Yelmo advances alone."""
struct NoCoupling <: HydrologyCoupling end

# ── K24 (Kazmierczak et al. 2024): build + coupling functions ─────────────────

# K24's frictional heat comes from a sliding law. "field" (default, K24 sliding law 4) is
# PrescribedFieldSlidingLaw with Yelmo's own basal stress tau_b, refreshed every step; "none" is
# NoFrictionSlidingLaw. With no friction K24's source at cold bases becomes -Q_b/L (q_T already
# contains the frictional heat), and N and u_b alternate step to step.
const K24_SLIDING = get(ENV, "K24_SLIDING", "field")
K24_SLIDING in ("field", "none") || error("K24_SLIDING must be 'field' or 'none', got '$K24_SLIDING'")
# K24 is steady, so N is a function of u_b. Computed once per Yelmo step from the previous u_b, N and
# u_b alternate between two states (a 2-step cycle in thousands of cells). With K24_UB_HOOK=1
# (default) Yelmo's DIVA iteration re-evaluates N from each iteration's u_b through
# `yelmo.hooks.neff_from_ub` (FastHydrology.N_from_ub!, routing held from the step's full K24 update),
# so N and u_b converge together. 0 restores the once-per-step N. Julia backend only.
# Rate factor K24 sees: the basal layer (Fortran Yelmo's choice, mat%now%ATT(:,:,1)) with K24_A_BASAL=1 (default),
# or the depth average (earlier behaviour) with 0. N_inf scales with A_glen^(-1/n), and the basal layer of a
# warm base is far softer than the depth mean.
const K24_A_BASAL = get(ENV, "K24_A_BASAL", "1") != "0"
_A_visc(yelmo) = perYear2perSecond.(K24_A_BASAL ? interior(yelmo.mat.ATT)[:, :, 1] : mean(interior(yelmo.mat.ATT), dims=3)[:, :, 1])
const K24_UB_HOOK = get(ENV, "K24_UB_HOOK", "1") != "0"

"""Build a FastHydrology SteadyStateSimulation wrapping KazmierczakHydroModel, from `yelmo`'s current fields."""
function build_hydrology_sim_K24(yelmo)

    T = Float32

    Nx, Ny = yelmo.g.Nx, yelmo.g.Ny
    xlims  = (0, T(yelmo.g.Δxᶜᵃᵃ * Nx))
    ylims  = (0, T(yelmo.g.Δyᵃᶜᵃ * Ny))

    mask    = _fh_mask(yelmo)
    h       = interior(yelmo.tpo.H_ice,  :, :, 1)   # ice thickness
    b       = interior(yelmo.bnd.z_bed,  :, :, 1)   # bedrock elevation
    abs_v_b = perYear2perSecond.(interior(yelmo.dyn.uxy_b, :, :, 1))              # basal speed
    A_visc  = _A_visc(yelmo)   # basal (or depth-averaged) rate factor, see K24_A_BASAL
    # Water source from terms [W/m^2] and water from above [kg/m^2/s] (see _q_T/_melt_int).
    G       = _G(yelmo)
    q_T     = _q_T(yelmo)
    i_eb    = perYear2perSecond.(_melt_int(yelmo) .* RHO_I)
    kappa   = zeros(T, Nx, Ny)   # bed hardness (0: hard, 1: soft)

    coupling_length_kamb86 = 0.0   # stress-gradient coupling length [ice thicknesses]; 0 disables the smoothing
    fill_iters    = 10    # iterations to fill local minima in potential field

    grid  = ArrayHydroGrid(Nx, Ny, xlims, ylims; T = T)
    sliding_law = K24_SLIDING == "field" ? PrescribedFieldSlidingLaw(grid, T.(interior(yelmo.dyn.taub, :, :, 1))) :
                                           NoFrictionSlidingLaw()
    model = KazmierczakHydroModel(grid, kappa, abs_v_b, A_visc, G, q_T; i_eb = i_eb, rho_i = RHO_I, L_w = L_ICE,
                                  coupling_length_kamb86 = coupling_length_kamb86, fill_iters = fill_iters,
                                  sliding_law = sliding_law)
    state = HydroState(grid, HydroMask(mask), h, b)
    return SteadyStateSimulation(model, grid, state)
end

"""Copy Yelmo fields → FastHydrology state/model (K24)."""
function Yelmo_to_FastHydrology_K24!(sim, yelmo)
    sim.state.mask    .= _fh_mask(yelmo)
    sim.state.h       .= interior(yelmo.tpo.H_ice, :, :, 1)
    sim.state.b       .= interior(yelmo.bnd.z_bed, :, :, 1)
    sim.model.abs_v_b .= perYear2perSecond.(interior(yelmo.dyn.uxy_b, :, :, 1))
    sim.model.A_visc  .= _A_visc(yelmo)
    set_basal_terms!(sim.model; G = _G(yelmo), q_T = _q_T(yelmo),
                     i_eb = perYear2perSecond.(_melt_int(yelmo) .* RHO_I))
    fill!(sim.model.kappa, 0)
    K24_SLIDING == "field" && (sim.model.sliding_law.tau_b .= interior(yelmo.dyn.taub, :, :, 1))   # [Pa]
end

"""Install the DIVA-iteration hook that re-evaluates K24's N from the iteration's basal velocity
(`yelmo.hooks.neff_from_ub`, see YelmoHooks.jl). N comes from `FastHydrology.N_from_ub!`: the routing
(q, |grad phi|, phi0) stays as the step's full K24 update (`couple_step!`) left it; the geometry and
rate factor the velocity solve uses are refreshed in place, as the inputs of that update were.
Requires `yhyd.bkt_N_closure = -1` (set by `external_neff`). A no-op for models whose N does not respond to
u_b. Julia backend: `yelmo.hooks.neff_from_ub`; Mirror backend: Fortran Yelmo's DIVA iteration calls back into
Julia (`yelmo_set_neff_callback!`)."""
const NEFF_CALLS = Ref(0)   # calls of the N hook (diagnostic)
const NEFF_IN = Ref{Any}(nothing)   # N the first call of a step received (diagnostic)
install_ub_hook!(coupling, yelmo) = nothing
function install_ub_hook!(coupling::CoupledHydrology{<:SteadyStateSimulation{<:KazmierczakHydroModel}}, yelmo)
    K24_UB_HOOK || return nothing
    sim = coupling.sim
    FastHydrology.N_responds_to_ub(sim.model) || return nothing
    if BACKEND == "mirror"
        # Fortran Yelmo calls this in every DIVA Picard iteration with the iteration's basal speed
        # [m/yr] on aa-nodes and takes N [Pa] back (yelmo_set_neff_callback!). The geometry, rate
        # factor and the routing are those of this step's `couple_step!`, which ran just before.
        Yelmo.yelmo_set_neff_callback!(yelmo, function (N_eff, uxy_b)
            NEFF_CALLS[] += 1
            NEFF_IN[] === nothing && (NEFF_IN[] = copy(N_eff))
            FastHydrology.N_from_ub!(sim.model, sim.grid, sim.state, perYear2perSecond.(uxy_b))
            N_eff .= sim.state.N
            return nothing
        end)
        return nothing
    end
    yelmo.hooks.neff_from_ub = function (N_eff, ux_b, uy_b)
        NEFF_CALLS[] += 1
        uxy_b = yelmo.dyn.uxy_b   # scratch aa field: rebuilt by Yelmo's end-of-step diagnostics
        Yelmo.calc_magnitude_from_staggered!(uxy_b, ux_b, uy_b, yelmo.tpo.f_ice_dyn)
        sim.state.mask   .= _fh_mask(yelmo)
        sim.state.h      .= interior(yelmo.tpo.H_ice, :, :, 1)
        sim.model.A_visc .= _A_visc(yelmo)
        FastHydrology.N_from_ub!(sim.model, sim.grid, sim.state, perYear2perSecond.(interior(uxy_b, :, :, 1)))
        interior(N_eff, :, :, 1) .= sim.state.N
        return nothing
    end
    return nothing
end

"""Copy FastHydrology outputs → Yelmo boundary fields (K24)."""
function FastHydrology_to_Yelmo_K24!(yelmo, sim)
    yelmo.dyn.N_eff .= sim.state.N   # effective pressure
    yelmo.thrm.H_w  .= sim.state.W   # subglacial water thickness
    C_frz = FastHydrology.freeze_on_capacity!(zeros(size(interior(yelmo.dyn.N_eff, :, :, 1))), sim.model, sim.grid, sim.state)
    _push_exchange!(yelmo; C_frz = C_frz, Q_diss = Array(sim.model.Q_diss))
end

# ── HAB (height above buoyancy): build + coupling functions ───────────────────

"""Build a FastHydrology SteadyStateSimulation wrapping HABHydroModel, from `yelmo`'s current fields.
HAB needs no model-specific input fields (no abs_v_b/A_visc/mdot/kappa), only the shared
mask/h/b state."""
function build_hydrology_sim_HAB(yelmo)

    T = Float32
    Nx, Ny = yelmo.g.Nx, yelmo.g.Ny
    xlims  = (0, T(yelmo.g.Δxᶜᵃᵃ * Nx))
    ylims  = (0, T(yelmo.g.Δyᵃᶜᵃ * Ny))

    mask = _fh_mask(yelmo)
    h    = interior(yelmo.tpo.H_ice, :, :, 1)
    b    = interior(yelmo.bnd.z_bed, :, :, 1)

    grid  = ArrayHydroGrid(Nx, Ny, xlims, ylims; T = T)
    model = HABHydroModel(grid)
    state = HydroState(grid, HydroMask(mask), h, b)
    return SteadyStateSimulation(model, grid, state)
end

"""Copy Yelmo fields → FastHydrology state (HAB)."""
function Yelmo_to_FastHydrology_HAB!(sim, yelmo)
    sim.state.mask .= _fh_mask(yelmo)
    sim.state.h    .= interior(yelmo.tpo.H_ice, :, :, 1)
    sim.state.b    .= interior(yelmo.bnd.z_bed, :, :, 1)
end

"""Copy FastHydrology outputs → Yelmo boundary fields (HAB has no time-evolving water layer, only N)."""
function FastHydrology_to_Yelmo_HAB!(yelmo, sim)
    yelmo.dyn.N_eff .= sim.state.N
end

# ── Shakti: build + coupling functions ────────────────────────────────────────

# ── Coupling dispatch (per active FastHydrology model) ────────────────────────

"""Advance the hydrology model by one Yelmo timestep and push results back, dispatched on
whichever FastHydrology model is active in `sim`. `frozen_bed_threshold` (see
[`FROZEN_BED_THRESHOLD`](@ref)) is accepted by every method for a uniform call site in `step!`
below, but only the Shakti method does anything with it -- K24/HAB have no FROZEN_BED concept."""
function couple_step!(::KazmierczakHydroModel, sim, yelmo, dt; frozen_bed_threshold = nothing)
    Yelmo_to_FastHydrology_K24!(sim, yelmo)
    FastHydrology.run!(sim)
    FastHydrology_to_Yelmo_K24!(yelmo, sim)
end

function couple_step!(::HABHydroModel, sim, yelmo, dt; frozen_bed_threshold = nothing)
    Yelmo_to_FastHydrology_HAB!(sim, yelmo)
    FastHydrology.run!(sim)
    FastHydrology_to_Yelmo_HAB!(yelmo, sim)
end

# ── Time stepping (dispatched on coupling type) ───────────────────────────────

"""Single timestep with active hydrology coupling."""
function step!(coupling::CoupledHydrology, yelmo, t, dt)
    _step!(coupling.sim.model, coupling, yelmo, t, dt)
end
function _step!(model, coupling, yelmo, t, dt)
    couple_step!(model, coupling.sim, yelmo, dt; frozen_bed_threshold = coupling.frozen_bed_threshold)
    Yelmo.step!(yelmo, dt)
end

"""Single timestep, hydrology disabled — Yelmo advances alone."""
function step!(::NoCoupling, yelmo, t, dt)
    Yelmo.step!(yelmo, dt)
end

"""Run the simulation to `time_end` using whatever coupling strategy is provided."""
function run!(coupling::HydrologyCoupling, yelmo; dt=1.0, time_end=3.0)
    for t in dt:dt:time_end
        step!(coupling, yelmo, t, dt)
        # write_output!(yelmo_out, yelmo)
        println("t = $t yr")
    end
end

"""Build a fresh, initialized Yelmo model (same recipe every time, so runs start from the same t=0
state). `external_neff` must match whatever the coupling built from the returned model will do:
`true` for a branch that pushes hydrology-derived N_eff every step (K24/HAB/Shakti), `false` for
"No coupling" (see `build_yelmo_parameters`/`build_yelmo_parameters_mirror`).

Dispatches on the global `BACKEND` ("yelmo" or "mirror"). The N_eff bootstrap seed below applies
identically to both: `init_state!` (called at the end, for either backend) runs an internal
predictor/corrector spin-up -- including one velocity solve -- before the main time loop has
ever called `couple_step!` to push a real hydrology-derived N_eff. For "mirror", `init_state!`
also does `yelmo_sync!` first thing, pushing whatever's currently in `yelmo.dyn.N_eff` (Julia
buffer) into Fortran before that spin-up runs -- so seeding it here works the same way for both
backends, just via a different underlying push mechanism."""
function setup_yelmo(; external_neff::Bool)
    if BACKEND == "mirror"
        p, yelmo = build_yelmo_mirror(; external_neff)
        rho_ice, g = p.phys.rho_ice, p.phys.g
    else
        p, yelmo = build_yelmo(; external_neff)
        yelmo.bnd.H_sed .= 100.0
        rho_ice, g = yelmo.c.rho_ice, yelmo.c.g
    end

    if external_neff
        # With N_eff set externally (yhyd.bkt_N_closure = -1 for
        # external_neff branches), calc_ydyn_neff! is a no-op, so without this N_eff would still
        # be sitting at its Field-allocation default (zero) for that first solve -- a
        # frictionless bed, which is what made the SSA solver diverge before this was added.
        # Seed it with an overburden estimate (same formula as bkt_N_closure == 1, overburden) as a
        # physically reasonable placeholder; the first real couple_step! call overwrites it
        # before the first actual *time* step.
        H_ice = interior(yelmo.tpo.H_ice, :, :, 1)
        interior(yelmo.dyn.N_eff, :, :, 1) .= rho_ice * g .* H_ice
    end

    init_state!(yelmo, 0.0; thrm_method="robin-cold")
    return yelmo
end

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

    mkpath(PLOT_DIR)

    @info "Running FastHydrology coupling smoke test..." backend=BACKEND dt_yr=DT_YR time_end_yr=TIME_END_YR

    plot_title_list    = ["No coupling", "K24 coupling", "HAB coupling", "Shakti coupling"]
    # external_neff must match each branch's coupling: false for "No coupling" (nothing pushes
    # N_eff, so Yelmo's own till closure must stay active), true for the three hydrology-coupled
    # branches (see build_yelmo_parameters / setup_yelmo).
    external_neff_list = [false, true, true, true]
    make_coupling_list = [
        yelmo -> NoCoupling(),
        yelmo -> CoupledHydrology(build_hydrology_sim_K24(yelmo)),
        yelmo -> CoupledHydrology(build_hydrology_sim_HAB(yelmo)),
        yelmo -> CoupledHydrology(build_hydrology_sim_Shakti(yelmo, DT_SHAKTI_YR); frozen_bed_threshold = FROZEN_BED_THRESHOLD),
    ]

    # See BRANCH_SEL's definition above: unset runs all four branches in this one process
    # (the "yelmo" backend's normal mode); set (typically by a per-branch sbatch loop for the
    # "mirror" backend) restricts this run to just that one branch.
    branch_indices = isempty(BRANCH_SEL) ? eachindex(make_coupling_list) : [parse(Int, BRANCH_SEL)]

    for idx in branch_indices
        make_coupling = make_coupling_list[idx]

        # Fresh Yelmo model per branch, so all four start from the same t=0 state --
        # otherwise each branch would continue from wherever the previous one left off.
        yelmo    = setup_yelmo(; external_neff = external_neff_list[idx])
        coupling = make_coupling(yelmo)
        install_ub_hook!(coupling, yelmo)

        # Write to file
        # yelmo_output_groups = [:tpo, :dyn, :thrm, :mat, :bnd]
        # yelmo_out = init_output(yelmo, joinpath(yelmo.rundir, "yelmo.nc"); selection=OutputSelection(groups=yelmo_output_groups))
        # write_output!(yelmo_out, yelmo)

        # Run the total time simulation. Shakti runs at its own much shorter/finer
        # dt/time_end (see DT_SHAKTI_YR/TIME_END_SHAKTI_YR above) -- everything else keeps
        # the shared DT_YR/TIME_END_YR.
        dt_this       = idx == 4 ? DT_SHAKTI_YR       : DT_YR
        time_end_this = idx == 4 ? TIME_END_SHAKTI_YR : TIME_END_YR
        @time run!(coupling, yelmo; dt=dt_this, time_end=time_end_this)

        # close(yelmo_out)

        # Visualize fields -- headless-safe: saved to PLOT_DIR rather than displayed, since a
        # cluster run has no display to pop a window on. "_mirror" suffix on the mirror backend
        # keeps its plots alongside (not overwriting) the default "yelmo" backend's, so the two
        # can be compared directly.
        slug = lowercase(replace(plot_title_list[idx], " " => "_")) * (BACKEND == "mirror" ? "_mirror" : "")
        if coupling isa CoupledHydrology
            plot_N(coupling.sim, plot_title_list[idx]; display_flag = false, savefig_path = joinpath(PLOT_DIR, "N_$(slug).png"))
        end
        visualize_field(xnodes(yelmo.dyn.uxy_s), ynodes(yelmo.dyn.uxy_s), interior(yelmo.dyn.uxy_s, :, :, 1);
            plot_title    = "Surface horizontal velocity magnitude: " * plot_title_list[idx],
            display_flag  = false,
            savefig_path  = joinpath(PLOT_DIR, "uxy_s_$(slug).png"),
        )

    end

end

# KRYO_NO_MAIN=1 lets another script include this file for its setup functions without running the smoke test.
get(ENV, "KRYO_NO_MAIN", "") == "" && main()
