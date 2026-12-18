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
| `aguamenti_ub_hook`     | `AGUAMENTI_UB_HOOK` (=1) | true     | Aguamenti's N in every DIVA iteration (Mirror)      |
| `output_dt_yr`          | `OUTPUT_DT_YR`           | end      | output interval [yr]; `nothing`/end: start and end; 0: none |
| `push_exchange`         | -                        | true     | hand C_frz and the water-side heat to Yelmo (Mirror) |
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
end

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
        output_dt_yr          = _env_none("OUTPUT_DT_YR", "end"))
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
