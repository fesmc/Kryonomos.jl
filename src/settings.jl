# ── Physical constants and run settings ──────────────────────────────────────

# Yelmo's &phys constants. Every field crossing the coupling converts ice, water and heat with these, and
# the Shakti coupling checks that the model uses the same ones (`_check_yelmo_constants`).
"""Yelmo's ice density [kg/m^3] (&phys rho_ice)."""
const RHO_I = 910.0
"""Yelmo's water density [kg/m^3] (&phys rho_w)."""
const RHO_W = 1000.0
"""Yelmo's latent heat of fusion [J/kg] (&phys L_ice)."""
const L_ICE = 333500.0
"""Yelmo's year [s] (&Earth sec_year, 365.2422 d). Shakti's fields are converted with it, not with
FastHydrology's SECONDS_PER_YEAR (365.25 d): Fortran converts C_frz back with sec_year, so another year
here would put a 2e-5 relative mismatch on every exchanged flux. K24/HAB/Aguamenti use FastHydrology's
`perYear2perSecond`."""
const SEC_YEAR = 31556926.0

"""
    Settings(; kwargs...)

The coupling's run settings. `settings()` builds them from the environment variables below the first
time they are needed (at run time, so a precompiled package still sees the job's environment);
`settings!(; kwargs...)` changes them from a script.

| field                   | environment variable     | default  |                                                     |
|:------------------------|:-------------------------|:---------|:----------------------------------------------------|
| `dt_shakti_hours`       | `DT_SHAKTI_HOURS`        | 2.0      | Shakti's step [h]                                   |
| `dt_yelmo_yr`           | `DT_YELMO_YR`            | 0.02     | Yelmo's step while coupled to Shakti [yr]           |
| `time_end_shakti_days`  | `TIME_END_SHAKTI_DAYS`   | 5.0      | length of a Shakti run [d]                          |
| `shakti_sheet`          | `SHAKTI_SHEET`           | glads2   | glads2, shakti or shakti_original                   |
| `shakti_solver`         | `SHAKTI_SOLVER`          | lu       | lu, cudss, bicgstab, cholesky or cg_mf              |
| `shakti_qb`             | `SHAKTI_QB`              | yelmo    | frictional heat on Yelmo's faces, or Shakti's cells |
| `frozen_bed_threshold`  | `FROZEN_BED_THRESHOLD`   | -0.1     | T'_b [K] below which the bed freezes; `nothing`/none|
| `frozen_bed_hysteresis` | `FROZEN_BED_HYSTERESIS`  | 0.05     | a frozen cell thaws at threshold + this [K]         |
| `held_slope_cap`        | `SHAKTI_HELD_SLOPE_CAP`  | 1.0      | Shakti's held_slope_cap (Inf: off)                  |
| `b_max`, `b_min`        | `SHAKTI_B_MAX`, `_B_MIN` | 1, 1e-6  | Shakti's gap bounds [m]                             |
| `N_min`                 | `SHAKTI_N_MIN`           | -Inf     | Shakti's N floor [Pa] (-Inf under GlaDS-2)          |
| `mdot_potential`        | `SHAKTI_MDOT_POTENTIAL`  | true     | Shakti's mdot_includes_potential                    |
| `outflow_only`          | `SHAKTI_OUTFLOW_ONLY`    | true     | Shakti's outlets only take water out                |
| `picard_iters`          | `SHAKTI_PICARD_ITERS`    | 500      | Shakti's Picard iteration cap                       |
| `g_source`              | `SHAKTI_G_SOURCE`        | rock     | heat from below: Yelmo's Q_rock, or geo (Q_geo)     |
| `basal_rate_factor`     | `K24_A_BASAL` (≠ 0)      | true     | rate factor of the basal layer, else depth mean     |
| `aguamenti_ub_hook`     | `AGUAMENTI_UB_HOOK` (=1) | true     | Aguamenti's N in every DIVA iteration               |
| `output_dt_yr`          | `OUTPUT_DT_YR`           | end      | output interval [yr]; `nothing`/end: start and end; 0: none |
| `push_exchange`         | -                        | true     | hand C_frz and the water-side heat to Yelmo (Mirror) |

K24 (`src/k24.jl` describes each option where it is used):

| field                   | environment variable     | default  |                                                     |
|:------------------------|:-------------------------|:---------|:----------------------------------------------------|
| `k24_sliding`           | `K24_SLIDING`            | field    | frictional heat from Yelmo's tau_b, or none         |
| `k24_ub_hook`           | `K24_UB_HOOK` (≠ 0)      | true     | K24's N in every DIVA iteration                     |
| `k24_kappa`             | `K24_KAPPA`              | hard     | bed type: hard, soft, mixed or mixed_smooth         |
| `k24_kappa_bed`         | `K24_KAPPA_BED`          | pd       | bed of the bed type: present-day (pd) or now        |
| `k24_friction`          | `K24_FRICTION`           | cell     | frictional heat on cells, faces or nodes            |
| `k24_n_min`             | `K24_N_MIN`              | 0        | floor on N_inf [Pa]                                 |
| `k24_kamb86`            | `K24_KAMB86`             | 0        | Kamb & Echelmeyer coupling length [ice thicknesses] |
| `k24_frozen_bed`        | `K24_FROZEN_BED`         | none     | T'_b [K] below which the bed is dry and frozen      |
| `k24_frozen_hyst`       | `K24_FROZEN_HYST`        | 0.5      | a frozen cell thaws at k24_frozen_bed + this [K]    |
| `k24_w_sat`             | `K24_W_SAT`              | 0        | wetness blend of N [m]; 0: off                      |
| `k24_tau_n`             | `K24_TAU_N`              | 0        | time relaxation of N [yr]; 0: off                   |
| `k24_relax_qt`          | `K24_RELAX_QT`           | 1        | under-relaxation of q_T; 1: off                     |
| `k24_cold_absorb`       | `K24_COLD_ABSORB`        | none     | same-step freeze-on at cold bases [K] (stale)       |
| `k24_freeze_demand`     | `K24_FREEZE_DEMAND` (≠ 0)| false    | demand-limited same-step freeze-on                  |
| `k24_cfrz_off`          | `K24_CFRZ_OFF` (≠ 0)     | false    | hand Yelmo no freeze-on capacity (diagnostic)       |
| `k24_tau_src`           | `K24_TAU_SRC`            | 0        | thermal memory of the melt source [yr]; 0: off      |
| `k24_hold`              | `K24_HOLD`               | (empty)  | comma list of pathways to hold (diagnostic)         |

Aguamenti (`src/aguamenti.jl`; its bed type is `k24_kappa`, its cold base `frozen_bed_threshold`):

| field                   | environment variable     | default  |                                                     |
|:------------------------|:-------------------------|:---------|:----------------------------------------------------|
| `aguamenti_sliding`     | `AGUAMENTI_SLIDING`      | none     | frictional heat from Yelmo's tau_b (field), or none |
| `aguamenti_spinup`      | `AGUAMENTI_SPINUP`       | 1        | steady solves at the cold start                     |
| `aguamenti_h_w`         | `AGUAMENTI_H_W` (=1)     | false    | write Yelmo's H_w (Julia backend's basal BC)        |
"""
Base.@kwdef struct Settings
    dt_shakti_hours::Float64       = 2.0
    dt_yelmo_yr::Float64           = 0.02
    time_end_shakti_days::Float64  = 5.0
    shakti_sheet::String           = "glads2"
    shakti_solver::String          = "lu"
    shakti_qb::String              = "yelmo"
    frozen_bed_threshold::Union{Nothing, Float64} = -0.1
    frozen_bed_hysteresis::Float64 = 0.05
    held_slope_cap::Float64        = 1.0
    b_max::Float64                 = 1.0
    b_min::Float64                 = 1e-6
    N_min::Float64                 = -Inf
    mdot_potential::Bool           = true
    outflow_only::Bool             = true
    picard_iters::Int              = 500
    g_source::String               = "rock"
    basal_rate_factor::Bool        = true
    aguamenti_ub_hook::Bool        = true
    output_dt_yr::Union{Nothing, Float64} = nothing
    push_exchange::Bool            = true
    k24_sliding::String            = "field"
    k24_ub_hook::Bool              = true
    k24_kappa::Symbol              = :hard
    k24_kappa_bed::String          = "pd"
    k24_friction::String           = "cell"
    k24_n_min::Float64             = 0.0
    k24_kamb86::Float64            = 0.0
    k24_frozen_bed::Union{Nothing, Float64} = nothing
    k24_frozen_hyst::Float64       = 0.5
    k24_w_sat::Float64             = 0.0
    k24_tau_n::Float64             = 0.0
    k24_relax_qt::Float64          = 1.0
    k24_cold_absorb::Union{Nothing, Float64} = nothing
    k24_freeze_demand::Bool        = false
    k24_cfrz_off::Bool             = false
    k24_tau_src::Float64           = 0.0
    k24_hold::Set{String}          = Set{String}()
    aguamenti_sliding::String      = "none"
    aguamenti_spinup::Int          = 1
    aguamenti_h_w::Bool            = false
end

# Field by field, so that settings holding equal sets compare equal
Base.:(==)(a::Settings, b::Settings) = all(getfield(a, f) == getfield(b, f) for f in fieldnames(Settings))
Base.hash(s::Settings, h::UInt) = hash(Tuple(getfield(s, f) for f in fieldnames(Settings)), h)

"""Shakti's step [yr]."""
dt_shakti_yr(s::Settings = settings()) = s.dt_shakti_hours * 3600 / SEC_YEAR
"""Length of a Shakti run [yr]."""
time_end_shakti_yr(s::Settings = settings()) = s.time_end_shakti_days * 86400 / SEC_YEAR

_env(k, default) = get(ENV, k, default)
_env_float(k, default) = parse(Float64, get(ENV, k, default))
_env_none(k, default) = (v = get(ENV, k, default); v in ("none", "end") ? nothing : parse(Float64, v))

"""Settings from the environment (variables in [`Settings`](@ref)), unset ones at their defaults."""
function settings_from_env()
    haskey(ENV, "CAVITY_FILLING") && error("CAVITY_FILLING is gone (Shakti 1.0): the cavity filling is part of the " *
        "sheet. Use SHAKTI_SHEET=glads2 (unfilled cavities, the default) or SHAKTI_SHEET=shakti (filled cavities).")
    haskey(ENV, "SHAKTI_CLAMP_BUDGET") && error("SHAKTI_CLAMP_BUDGET is gone: Shakti 1.0 always books the water of a " *
        "b_max/b_min clamp in the head rows (cavity_head_terms).")
    return Settings(;
        dt_shakti_hours       = _env_float("DT_SHAKTI_HOURS", "2.0"),
        dt_yelmo_yr           = _env_float("DT_YELMO_YR", "0.02"),
        time_end_shakti_days  = _env_float("TIME_END_SHAKTI_DAYS", "5.0"),
        shakti_sheet          = lowercase(_env("SHAKTI_SHEET", "glads2")),
        shakti_solver         = lowercase(_env("SHAKTI_SOLVER", "lu")),
        shakti_qb             = lowercase(_env("SHAKTI_QB", "yelmo")),
        frozen_bed_threshold  = _env_none("FROZEN_BED_THRESHOLD", "-0.1"),
        frozen_bed_hysteresis = _env_float("FROZEN_BED_HYSTERESIS", "0.05"),
        held_slope_cap        = _env_float("SHAKTI_HELD_SLOPE_CAP", "1.0"),
        b_max                 = _env_float("SHAKTI_B_MAX", "1.0"),
        b_min                 = _env_float("SHAKTI_B_MIN", "1e-6"),
        N_min                 = _env_float("SHAKTI_N_MIN", "-Inf"),
        mdot_potential        = _env("SHAKTI_MDOT_POTENTIAL", "true") == "true",
        outflow_only          = _env("SHAKTI_OUTFLOW_ONLY", "true") == "true",
        picard_iters          = parse(Int, _env("SHAKTI_PICARD_ITERS", "500")),
        g_source              = _env("SHAKTI_G_SOURCE", "rock"),
        basal_rate_factor     = _env("K24_A_BASAL", "1") != "0",
        aguamenti_ub_hook     = _env("AGUAMENTI_UB_HOOK", "1") == "1",
        output_dt_yr          = _env_none("OUTPUT_DT_YR", "end"),
        k24_sliding           = _env("K24_SLIDING", "field"),
        k24_ub_hook           = _env("K24_UB_HOOK", "1") != "0",
        k24_kappa             = Symbol(_env("K24_KAPPA", "hard")),
        k24_kappa_bed         = _env("K24_KAPPA_BED", "pd"),
        k24_friction          = _env("K24_FRICTION", "cell"),
        k24_n_min             = _env_float("K24_N_MIN", "0.0"),
        k24_kamb86            = _env_float("K24_KAMB86", "0.0"),
        k24_frozen_bed        = _env_none("K24_FROZEN_BED", "none"),
        k24_frozen_hyst       = _env_float("K24_FROZEN_HYST", "0.5"),
        k24_w_sat             = _env_float("K24_W_SAT", "0.0"),
        k24_tau_n             = _env_float("K24_TAU_N", "0.0"),
        k24_relax_qt          = _env_float("K24_RELAX_QT", "1.0"),
        k24_cold_absorb       = _env_none("K24_COLD_ABSORB", "none"),
        k24_freeze_demand     = _env("K24_FREEZE_DEMAND", "0") != "0",
        k24_cfrz_off          = _env("K24_CFRZ_OFF", "0") != "0",
        k24_tau_src           = _env_float("K24_TAU_SRC", "0.0"),
        k24_hold              = Set{String}(filter(!isempty, strip.(split(_env("K24_HOLD", ""), ",")))),
        aguamenti_sliding     = _env("AGUAMENTI_SLIDING", "none"),
        aguamenti_spinup      = parse(Int, _env("AGUAMENTI_SPINUP", "1")),
        aguamenti_h_w         = _env("AGUAMENTI_H_W", "0") == "1")
end

"""Error on settings that cannot work; returns `s`."""
function validate(s::Settings)
    s.shakti_sheet in ("glads2", "shakti", "shakti_original") ||
        error("SHAKTI_SHEET must be \"glads2\", \"shakti\" or \"shakti_original\", got \"$(s.shakti_sheet)\"")
    s.shakti_solver in ("lu", "cudss", "bicgstab", "cholesky", "cg_mf") ||
        error("SHAKTI_SOLVER = $(s.shakti_solver) (use \"lu\", \"cudss\", \"bicgstab\", \"cholesky\" or \"cg_mf\")")
    s.shakti_qb in ("yelmo", "shakti") || error("SHAKTI_QB must be \"yelmo\" or \"shakti\", got \"$(s.shakti_qb)\"")
    s.g_source in ("rock", "geo") || error("SHAKTI_G_SOURCE must be \"rock\" or \"geo\", got \"$(s.g_source)\"")
    # T_prime_b <= 0, so a frozen cell must thaw at or below 0 K
    s.frozen_bed_threshold !== nothing && s.frozen_bed_threshold + s.frozen_bed_hysteresis > 0 &&
        error("FROZEN_BED_THRESHOLD + FROZEN_BED_HYSTERESIS = $(s.frozen_bed_threshold + s.frozen_bed_hysteresis) > 0: " *
              "T_prime_b <= 0, so frozen cells would never thaw")
    s.k24_sliding in ("field", "none") || error("K24_SLIDING must be \"field\" or \"none\", got \"$(s.k24_sliding)\"")
    s.k24_kappa in (:hard, :soft, :mixed, :mixed_smooth) ||
        error("K24_KAPPA must be hard, soft, mixed or mixed_smooth, got $(s.k24_kappa)")
    s.k24_kappa_bed in ("pd", "now") || error("K24_KAPPA_BED must be \"pd\" or \"now\", got \"$(s.k24_kappa_bed)\"")
    s.k24_friction in ("cell", "faces", "nodes") ||
        error("K24_FRICTION must be \"cell\", \"faces\" or \"nodes\", got \"$(s.k24_friction)\"")
    issubset(s.k24_hold, ("source", "fric", "qT", "A", "routing", "geom")) ||
        error("K24_HOLD: unknown item in $(s.k24_hold) (source, fric, qT, A, routing, geom)")
    s.aguamenti_sliding in ("field", "none") ||
        error("AGUAMENTI_SLIDING must be \"field\" or \"none\", got \"$(s.aguamenti_sliding)\"")
    s.aguamenti_spinup >= 1 || error("AGUAMENTI_SPINUP must be at least 1, got $(s.aguamenti_spinup)")
    s.k24_cold_absorb === nothing ||
        @warn "K24_COLD_ABSORB assumes Yelmo's removed cap_cold_tol test (yelmo 10634c9): not re-derived"
    return s
end

const _SETTINGS = Ref{Union{Nothing, Settings}}(nothing)

"""The current settings: read from the environment on first use (see [`Settings`](@ref))."""
function settings()::Settings
    s = _SETTINGS[]
    s === nothing || return s
    return (_SETTINGS[] = validate(settings_from_env()))
end

"""
    settings!(; kwargs...)
    settings!(s::Settings)

Change the settings: `settings!(dt_yelmo_yr = 0.05)` keeps every other one. Set them before building
the coupling, since the hydrology models read them when they are built.
"""
settings!(s::Settings) = (_SETTINGS[] = validate(s))
function settings!(; kwargs...)
    s = settings()
    return settings!(Settings(; (f => getfield(s, f) for f in fieldnames(Settings))..., kwargs...))
end
