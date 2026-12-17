# ── Yelmo <-> Shakti two-way coupling (Shakti >= 1.0, through FastHydrology's ShaktiHydroModel) ──
#
# Shared by Greenland_yelmo-fasthydrology.jl and Antarctica_yelmo-fasthydrology.jl, which `include`
# this file (as coupling/shakti.jl). It uses these globals of the including driver (looked up when the functions run):
#   BACKEND                 "yelmo" (Julia YelmoModel) or "mirror" (YelmoMirror, Fortran)
#   RHO_I, RHO_W, L_ICE     the driver's copies of Yelmo's &phys constants (checked against the model)
#   _G, _q_T, _melt_int     basal heat from below, heat conducted into the ice, englacial drainage
#   _push_exchange!         hands C_frz, Q_diss, Q_sens to Yelmo's capacity basal BC (Mirror only)
#
# Units. Yelmo is year-based (m/yr, Pa^-3 yr^-1), Shakti SI. Every per-year field crossing here is
# converted with Yelmo's own year, SEC_YEAR = &phys sec_year (365.2422 d), not FastHydrology's
# SECONDS_PER_YEAR (365.25 d): Fortran converts C_frz back with sec_year (hyd%now%C_frz*sec_year),
# so a different year here would put a 2e-5 relative mismatch on every exchanged flux.
#
# Fortran side (Mirror). For the coupling to be two-way the driver's namelist must have
#   yhyd.bkt_N_closure = -1          N is the one pushed from Shakti (otherwise hydro_calc_N redoes it)
#   ytherm.method = "enth", ytherm.basal_bc_method = "capacity", ytherm.cap_source = "hyd"
# (only the enthalpy solver has the capacity rule that reads C_frz and Q_wat = Q_diss + Q_sens;
# the temp solver uses its W_til bucket and ignores both). `_check_mirror_coupling` enforces it.

# ── Configuration (environment) ──────────────────────────────────────────────

"""Yelmo's year [s] (&Earth sec_year, YelmoConstants.sec_year); `_check_yelmo_constants` asserts
the model agrees."""
const SEC_YEAR = 31556926.0
_peryr2pers(x) = x / SEC_YEAR

# Shakti is prognostic with its own stable step (hours): Shakti steps every DT_SHAKTI_HOURS and Yelmo
# only every DT_YELMO_YR (each YelmoMirror step! syncs every field both ways, and the ice changes on
# that timescale anyway). At DT_YELMO_YR = 0.1 yr the N -> friction -> melt -> N loop is a 2-step
# cycle, at 0.05 yr damped, at 0.02 yr gone (GrIS16).
const DT_SHAKTI_HOURS      = get(ENV, "DT_SHAKTI_HOURS", "2.0")
const DT_SHAKTI_YR         = parse(Float64, DT_SHAKTI_HOURS) * 3600 / SEC_YEAR
const DT_YELMO_YR          = parse(Float64, get(ENV, "DT_YELMO_YR", "0.02"))
const TIME_END_SHAKTI_DAYS = get(ENV, "TIME_END_SHAKTI_DAYS", "5.0")
const TIME_END_SHAKTI_YR   = parse(Float64, TIME_END_SHAKTI_DAYS) * 86400 / SEC_YEAR

# The sheet (Shakti.Sheet bundles cavity filling, uplift, hydraulic potential and gap coupling):
#   "glads2"          (default) GlaDS2Sheet(): unfilled cavities and ice uplift (free surface),
#                     0 <= p_w <= p_o -- the range Yelmo's friction laws expect of N
#   "shakti"          ShaktiSheet(): filled cavities, p_w may leave [0, p_o]
#   "shakti_original" ShaktiSheet(original = true) with ExplicitGapScheme(): the original SHAKTI
#                     equations (bed potential, explicit gap coupling, two-way outlets)
const SHAKTI_SHEET = lowercase(get(ENV, "SHAKTI_SHEET", "glads2"))
SHAKTI_SHEET in ("glads2", "shakti", "shakti_original") ||
    error("SHAKTI_SHEET must be \"glads2\", \"shakti\" or \"shakti_original\", got \"$SHAKTI_SHEET\"")
haskey(ENV, "CAVITY_FILLING") && error("CAVITY_FILLING is gone (Shakti 1.0): the cavity filling is part of the " *
    "sheet. Use SHAKTI_SHEET=glads2 (unfilled cavities, the default) or SHAKTI_SHEET=shakti (filled cavities).")
haskey(ENV, "SHAKTI_CLAMP_BUDGET") && error("SHAKTI_CLAMP_BUDGET is gone: Shakti 1.0 always books the water of a " *
    "b_max/b_min clamp in the head rows (cavity_head_terms).")

_shakti_sheet() = SHAKTI_SHEET == "glads2" ? Shakti.GlaDS2Sheet() :
                  Shakti.ShaktiSheet(original = SHAKTI_SHEET == "shakti_original")
_shakti_gap_scheme() = SHAKTI_SHEET == "shakti_original" ? Shakti.ExplicitGapScheme() : Shakti.FullyImplicitGapScheme()

# Linear solver of the head equation. The GlaDS-2 sheet's faces (ImplicitUpwind) make the matrix
# non-symmetric: "lu" (CPU, default), "cudss" (GPU LU) or "bicgstab" (matrix-free). "cholesky" and
# "cg_mf" need a symmetric matrix (SHAKTI_SHEET=shakti*); Shakti refuses them otherwise.
const SHAKTI_SOLVER = lowercase(get(ENV, "SHAKTI_SOLVER", "lu"))
function _shakti_linear_solver(grid)
    SHAKTI_SOLVER == "lu"       && return Shakti.LUDirectSolver(grid)
    SHAKTI_SOLVER == "cudss"    && return Shakti.CUDSSDirectSolver(grid)
    SHAKTI_SOLVER == "bicgstab" && return Shakti.BiCGStabIterativeSolver(grid)
    SHAKTI_SOLVER == "cholesky" && return Shakti.CholeskyDirectSolver(grid)
    SHAKTI_SOLVER == "cg_mf"    && return Shakti.CGIterativeSolver(grid, Shakti.MatrixFreeLinearSystem)
    error("SHAKTI_SOLVER = $SHAKTI_SOLVER (use \"lu\", \"cudss\", \"bicgstab\", \"cholesky\" or \"cg_mf\")")
end

# Frictional heat Q_b from the face products u_b*tau_b. "yelmo" (default): Shakti's frictional_heat_abs = :face,
# frictional_heat_margin = :full, Yelmo's own qb_method = 1 -- |u_b tau_b| per face, a face to an OCEAN/LAND cell
# wholly to its GROUNDED cell -- so the two models book the same friction work (Yelmo owns the momentum balance).
# One difference stays: at a grounding-line face Yelmo gives the floating cell half, Shakti (OCEAN there, no sheet)
# gives it all to the grounded cell. "shakti": Shakti's defaults (:cell, :half), the local heat density of v1.0.0.
const SHAKTI_QB = lowercase(get(ENV, "SHAKTI_QB", "yelmo"))
SHAKTI_QB in ("yelmo", "shakti") || error("SHAKTI_QB must be \"yelmo\" or \"shakti\", got \"$SHAKTI_QB\"")
_shakti_qb_kw() = SHAKTI_QB == "yelmo" ? (frictional_heat_abs = :face, frictional_heat_margin = :full) :
                                         (frictional_heat_abs = :cell, frictional_heat_margin = :half)

# Dynamic frozen bed (default on, -0.1 K): a Float64 is Shakti's T_freeze [K of T_prime_b]: each coupling
# step a GROUNDED cell freezes once T_prime_b < FROZEN_BED_THRESHOLD and a FROZEN_BED cell thaws once
# T_prime_b >= FROZEN_BED_THRESHOLD + FROZEN_BED_HYSTERESIS (`Shakti.update_frozen_mask!`). Frozen cells are dry
# and out of the head solve (N = overburden). Without the mask, cold cells where Yelmo's conductive heat flux
# exceeds G + Q_b refreeze (mdot < 0) with no water to freeze; Shakti's head is then ill-determined there and
# every Picard solve hits its iteration cap (GRL-16, A100: 500 its, 2.3 s/step; with the mask 6-9 its,
# 0.03 s/step; a -1 K threshold does not help, the trouble is in the barely-cold cells). T_prime_b <= 0, so
# threshold + hysteresis must stay <= 0 or frozen cells never thaw. Thawing needs b_min > 0 (SHAKTI_B_MIN).
# "none" keeps Shakti's mask the one `_shakti_mask` gives. K24/HAB have no frozen bed and ignore it; Aguamenti uses it as its cold mask.
const FROZEN_BED_THRESHOLD  = (v = get(ENV, "FROZEN_BED_THRESHOLD", "-0.1"); v == "none" ? nothing : parse(Float64, v))
const FROZEN_BED_HYSTERESIS = parse(Float64, get(ENV, "FROZEN_BED_HYSTERESIS", "0.05"))
FROZEN_BED_THRESHOLD !== nothing && FROZEN_BED_THRESHOLD + FROZEN_BED_HYSTERESIS > 0 &&
    error("FROZEN_BED_THRESHOLD + FROZEN_BED_HYSTERESIS = $(FROZEN_BED_THRESHOLD + FROZEN_BED_HYSTERESIS) > 0: T_prime_b <= 0, so frozen cells would never thaw")

# ── Consistency checks ───────────────────────────────────────────────────────

"""Yelmo's physical constants: `yelmo.c` (Julia) or the &phys group Fortran reads (Mirror)."""
_yelmo_phys(yelmo) = BACKEND == "mirror" ? yelmo.p.phys : yelmo.c

"""Error unless the model's constants are the ones this driver converts with."""
function _check_yelmo_constants(yelmo)
    ph = _yelmo_phys(yelmo)
    for (name, ours, theirs) in (("sec_year", SEC_YEAR, ph.sec_year), ("rho_ice", RHO_I, ph.rho_ice),
                                 ("rho_w", RHO_W, ph.rho_w), ("L_ice", L_ICE, ph.L_ice))
        ours == theirs || error("Yelmo's $name = $theirs but the coupling uses $ours: make them agree.")
    end
    return ph
end

"""Mirror: error unless Yelmo takes its N from Shakti, and warn loudly unless it also reads Shakti's
C_frz/Q_wat back (see file header) -- YELMO_THERM=temp or K24_CAP=till turn that half off on
purpose, leaving the coupling one-way in heat."""
function _check_mirror_coupling(yelmo)
    BACKEND == "mirror" || return nothing
    p = yelmo.p
    p.yhyd.bkt_N_closure == -1 || error("Shakti coupling (Mirror) needs yhyd.bkt_N_closure = -1 (N set " *
        "externally), the namelist has $(p.yhyd.bkt_N_closure): Yelmo would overwrite Shakti's N.")
    for (k, have, need) in (("method", p.ytherm.method, "enth"), ("basal_bc_method", p.ytherm.basal_bc_method, "capacity"),
                            ("cap_source", p.ytherm.cap_source, "hyd"))
        have == need || @warn "Shakti coupling (Mirror): ytherm.$k = $(repr(have)), not $(repr(need)): Yelmo ignores " *
            "Shakti's freeze-on capacity and water-side heat, so the coupling is one-way in heat."
    end
    return nothing
end

# ── Mask, construction, exchange ─────────────────────────────────────────────

"""Shakti's mask from Yelmo's current state. GROUNDED where Yelmo solves a grounded basal column:
fully ice-covered (f_ice == 1), mostly grounded (f_grnd >= 0.5) and with a dynamic column H_ice_dyn
(which carries partly covered front and grounding-line cells as full columns) thicker than
ytherm.H_ice_thin -- Yelmo's own test for solving the column, so the two models book melt over the
same area. Partly grounded cells (0 < f_grnd < 1) take Yelmo's mixed T_pmp/T_shlf basal condition,
not the capacity rule; the majority-grounded ones are kept so grounding-line water drains to the
ocean. Elsewhere OCEAN (bed below sea level) or LAND, the domain edge OTHER_BASIN (closed boundary),
and an isolated GROUNDED cell (no GROUNDED neighbour) OTHER_BASIN too: all its face conductances
vanish, so its matrix row would be zero and the head system singular."""
function _shakti_mask(yelmo)
    Nx, Ny = yelmo.g.Nx, yelmo.g.Ny
    f_ice  = interior(yelmo.tpo.f_ice, :, :, 1)
    f_grnd = interior(yelmo.tpo.f_grnd, :, :, 1)
    H      = interior(yelmo.tpo.H_ice_dyn, :, :, 1)
    zb     = interior(yelmo.bnd.z_bed, :, :, 1)
    H_thin = hasproperty(yelmo.p.ytherm, :H_ice_thin) ? yelmo.p.ytherm.H_ice_thin : 10.0   # Yelmo default
    mask = fill(Shakti.OTHER_BASIN, Nx, Ny)
    for j in 1:Ny, i in 1:Nx
        mask[i, j] = (f_ice[i, j] == 1 && f_grnd[i, j] >= 0.5 && H[i, j] > H_thin) ? Shakti.GROUNDED :
                     zb[i, j] < 0 ? Shakti.OCEAN : Shakti.LAND
    end
    mask[[1, Nx], :] .= Shakti.OTHER_BASIN
    mask[:, [1, Ny]] .= Shakti.OTHER_BASIN
    for j in 2:(Ny - 1), i in 2:(Nx - 1)
        if mask[i, j] == Shakti.GROUNDED
            mask[i+1, j] == Shakti.GROUNDED || mask[i-1, j] == Shakti.GROUNDED ||
            mask[i, j+1] == Shakti.GROUNDED || mask[i, j-1] == Shakti.GROUNDED || (mask[i, j] = Shakti.OTHER_BASIN)
        end
    end
    return mask
end

# Yelmo fields Shakti reads, in Shakti's units. Ice thickness: Shakti derives H = zs - zb - b at the start of every
# step (its ice sits on the gap b), Yelmo's ice H_ice sits on the bed with no gap. Yelmo owns the ice, so Shakti's H
# must be H_ice: zs = zb + H_ice + b, with Shakti's current b, re-set before every Shakti step (`_sync_zs!`), so
# the overburden po = rho_i g H is Yelmo's whatever the gap does between Yelmo steps. (The gap is Shakti's water
# layer; Yelmo's H_ice already loses the basal melt that opens it.) zs is not read from yelmo.tpo.z_srf: z_srf is
# sea-level referenced (0 over open ocean) and floats with the ice shelf. u_b and tau_b are on the
# x/y faces in both models (Yelmo's acx/acy, Shakti's ub_x/ub_y), so they copy across as they are.
const _shakti_zbH = Ref{Any}(nothing)   # zb + H_ice of Yelmo's last state (Shakti's zs less its gap)
_yelmo_zbH(yelmo) = interior(yelmo.bnd.z_bed, :, :, 1) .+ interior(yelmo.tpo.H_ice, :, :, 1)

"""zs = zb + H_ice + b, so that Shakti's H = zs - zb - b is Yelmo's H_ice (see above), then H and po."""
function _sync_zs!(shakti_sim)
    s = shakti_sim.state
    s.zs .= s.b
    s.zs .+= _shakti_zbH[]
    Shakti.compute_H!(s)
    Shakti.compute_po!(s, shakti_sim.p)
    return nothing
end

_shakti_A(yelmo)    = _peryr2pers.(mean(interior(yelmo.mat.ATT), dims=3)[:, :, 1])          # [Pa^-3 s^-1]
_shakti_ub_x(yelmo) = _peryr2pers.(interior(yelmo.dyn.ux_b, :, :, 1))                       # [m/s]
_shakti_ub_y(yelmo) = _peryr2pers.(interior(yelmo.dyn.uy_b, :, :, 1))
_shakti_ieb(yelmo)  = _peryr2pers.(_melt_int(yelmo) .* (RHO_I / RHO_W))                     # [m/s water]

"""Build a FastHydrology TimeSimulation wrapping a Shakti simulation, seeded from `yelmo`'s current
fields. `dt_yr` is Shakti's own step (DT_SHAKTI_YR); Yelmo advances every DT_YELMO_YR (see `_step!`).
No moulins: the water source is Shakti's own melt (G + Q_b + Q_diss + Q_sens - q_T) plus Yelmo's
englacial drainage (ieb_external)."""
function build_hydrology_sim_Shakti(yelmo, dt_yr)
    ph = _check_yelmo_constants(yelmo)
    _check_mirror_coupling(yelmo)

    T = Float64   # Shakti's own solvers are written for Float64
    Nx, Ny = yelmo.g.Nx, yelmo.g.Ny
    dx, dy = yelmo.g.Δxᶜᵃᵃ, yelmo.g.Δyᵃᶜᵃ
    grid = Shakti.Grid(Nx, Ny, T((Nx - 1) * dx), T((Ny - 1) * dy))

    mask = _shakti_mask(yelmo)   # re-applied every coupling step (Yelmo_to_FastHydrology_Shakti!)

    zb     = interior(yelmo.bnd.z_bed, :, :, 1)
    taub_x = interior(yelmo.dyn.taub_acx, :, :, 1)   # [Pa]
    taub_y = interior(yelmo.dyn.taub_acy, :, :, 1)
    G      = _G(yelmo)                                # [W/m^2]; Antarctica: check Q_rock/Q_geo carry no -9999 fill
    ieb    = zeros(size(G))                           # Shakti's own input: none (Yelmo's drainage is ieb_external)

    # Every density, g and L from Yelmo, so ice, water and heat convert the same way in both models
    # (Shakti's own defaults differ: rho_sw = 1027, L = 334e3).
    # b_max = 1 m (ISSM SHAKTI default) caps a runaway gap where N < 0 (only possible under the
    # filled-cavity sheets; Greenland 16 km once reached b ~ 1e35 m at an edge cell); the clamp is
    # consistent in the head rows. SHAKTI_N_MIN must stay -Inf under GlaDS-2 (Shakti refuses a
    # floor under a free surface).
    outflow_only = get(ENV, "SHAKTI_OUTFLOW_ONLY", "true") == "true"
    p = Shakti.ModelParameters(; rho_i = ph.rho_ice, rho_w = ph.rho_w, rho_sw = ph.rho_sw, g = ph.g, L = ph.L_ice,
                               b_max = parse(Float64, get(ENV, "SHAKTI_B_MAX", "1.0")),
                               b_min = parse(Float64, get(ENV, "SHAKTI_B_MIN", "1e-6")),
                               N_min = parse(Float64, get(ENV, "SHAKTI_N_MIN", "-Inf")),
                               mdot_includes_potential = get(ENV, "SHAKTI_MDOT_POTENTIAL", "true") == "true",
                               outflow_only_land = outflow_only, outflow_only_ocean = outflow_only,
                               T_freeze = FROZEN_BED_THRESHOLD === nothing ? -1.0 : FROZEN_BED_THRESHOLD,
                               T_hysteresis = FROZEN_BED_HYSTERESIS, freeze_closed_patches = true,
                               (isfinite(SHAKTI_HELD_SLOPE_CAP) ? (; held_slope_cap = SHAKTI_HELD_SLOPE_CAP) : (;))..., # needs Shakti >= 70f19e5
                               _shakti_qb_kw()...)
    FROZEN_BED_THRESHOLD !== nothing && p.b_min <= 0 &&
        @warn "FROZEN_BED_THRESHOLD is set but Shakti's b_min = $(p.b_min) (<= 0): thawed cells are reseeded at b = 0 and can diverge. Set SHAKTI_B_MIN > 0."
    mi = Shakti.ConstantMeltInput()
    sl = Shakti.PrescribedSlidingLaw()   # tau_b comes from Yelmo's own dynamics solve

    # initial gap: 1 mm where Yelmo's bed is temperate, b_min where it is frozen
    gap0  = ifelse.(interior(yelmo.thrm.T_prime_b, :, :, 1) .>= -0.1, 1e-3, p.b_min)
    _shakti_zbH[] = _yelmo_zbH(yelmo)
    zs    = _shakti_zbH[] .+ gap0   # H = zs - zb - b = H_ice
    state = Shakti.State(grid)
    Shakti.set_initial_conditions!(state, grid, p, sl, mask, _shakti_A(yelmo), zb, zs, gap0, G,
                                   _shakti_ub_x(yelmo), _shakti_ub_y(yelmo), ieb, taub_x, taub_y)
    copyto!(state.q_T, Array(_q_T(yelmo)))
    Shakti.set_ieb_external!(state, _shakti_ieb(yelmo))
    _shakti_zbH[] = copyto!(similar(state.zs), Array(_shakti_zbH[]))   # on Shakti's device and float type

    # SHAKTI_PICARD_ITERS: Picard iteration cap (default 500)
    ps = Shakti.PicardSolver(parse(Int, get(ENV, "SHAKTI_PICARD_ITERS", "500")), 1e-6, _shakti_linear_solver(grid), grid)
    # tsteps (1) only matters for Shakti.run!'s own loop; the coupling drives Shakti with FastHydrology.step!.
    shakti_sim = Shakti.Simulation(grid, state, 1, dt_yr * SEC_YEAR, p, mi, sl;
                                   ps = ps, sheet = _shakti_sheet(), gap_scheme = _shakti_gap_scheme())
    @info "Shakti coupling" sheet = SHAKTI_SHEET qb = SHAKTI_QB solver = SHAKTI_SOLVER dt_hours = dt_yr * SEC_YEAR / 3600 b_max = p.b_max b_min = p.b_min

    return TimeSimulation(ShaktiHydroModel(shakti_sim))
end

"""Push Yelmo's current ice geometry, rheology, basal stress/velocity and heat sources into the
Shakti simulation, and Shakti's mask from Yelmo's (`Shakti.set_mask!`). Shakti's `step!` does not
re-derive H/po/|u_b| from zs/zb/ub on its own, so the matching `compute_*!` refreshers are called
here after the raw fields are pushed."""
function Yelmo_to_FastHydrology_Shakti!(shakti_sim, yelmo)
    s = shakti_sim.state
    # copyto! (not .=) so the same code fills CPU or GPU state arrays
    copyto!(s.zb, Array(interior(yelmo.bnd.z_bed, :, :, 1)))
    _shakti_zbH[] = copyto!(similar(s.zs), Array(_yelmo_zbH(yelmo)))
    copyto!(s.A_visc, Array(_shakti_A(yelmo)))
    copyto!(s.ub_x, Array(_shakti_ub_x(yelmo)))
    copyto!(s.ub_y, Array(_shakti_ub_y(yelmo)))
    copyto!(s.taub_x, Array(interior(yelmo.dyn.taub_acx, :, :, 1)))
    copyto!(s.taub_y, Array(interior(yelmo.dyn.taub_acy, :, :, 1)))
    copyto!(s.G, Array(_G(yelmo)))
    copyto!(s.q_T, Array(_q_T(yelmo)))
    Shakti.set_ieb_external!(s, _shakti_ieb(yelmo))

    _sync_zs!(shakti_sim)
    Shakti.set_mask!(s, shakti_sim.p, _shakti_mask(yelmo))   # follow Yelmo's grounded, solved cells (and
                                                            # freeze enclosed GROUNDED patches, freeze_closed_patches)
    Shakti.compute_abs_ub!(s)
    _sync_zs!(shakti_sim)                                   # set_mask! may have reset b in reclassified cells
    return nothing
end

"""Reclassify grounded cells between GROUNDED and FROZEN_BED from Yelmo's T_prime_b
(`Shakti.update_frozen_mask!`, thresholds p.T_freeze / p.T_hysteresis). Returns Shakti's summary."""
function update_frozen_bed!(shakti_sim, yelmo)
    T_prime_b = copyto!(similar(shakti_sim.state.b), Array(interior(yelmo.thrm.T_prime_b, :, :, 1)))
    r = Shakti.update_frozen_mask!(shakti_sim.state, shakti_sim.p, T_prime_b)
    n_dry = FREEZE_DRY_DEFICIT ? freeze_dry_deficit!(shakti_sim) : 0
    # the dry cells just frozen can enclose a new GROUNDED patch
    n_closed, w_closed = n_dry > 0 ? Shakti.freeze_isolated_water!(shakti_sim.state, shakti_sim.p) : (0, zero(r.discarded_b))
    return merge(r, (n_dry = n_dry, n_closed = n_closed, discarded_b = r.discarded_b + w_closed))
end

# FREEZE_DRY_DEFICIT (default 1): a GROUNDED cell whose gap is at Shakti's floor b_min and whose bed
# loses heat (G + Q_b - q_T < 0) is frozen too (N = overburden, out of the head solve). Without it
# Shakti's Picard solve can stall on such a cell: its freeze-on sink stays at the capacity limit while
# its faces (K ~ b^3, b ~ b_min) carry almost no inflow, and its head creeps down a few mm per
# iteration. AIS-16 (YelmoMirror, 1-day steps, 2026-12-16): one cell on day 43, rel stuck at 1.01e-6
# > tol 1e-6, still not converged after 50000 iterations (SHAKTI_PICARD_ITERS); with the rule all 365
# days converge (at most 313 iterations). Physically such a cell is a dry bed at the melting point
# that cannot refreeze anything (C_frz ~ 0), so Yelmo cools it and update_frozen_mask! would freeze it
# anyway; the rule does that before the solve. It is not small: at day 42 it held ~500 more cells frozen
# (~4.5% of the GROUNDED area) and the median basal speed was ~8% lower than without it. It thaws through
# update_frozen_mask! and is frozen again while its heat budget stays negative. The proper fix is in
# Shakti's head solver (a Newton slope or line search across the capacity-limited freeze-on); until
# then this keeps the coupled run converging.
const FREEZE_DRY_DEFICIT = get(ENV, "FREEZE_DRY_DEFICIT", "1") == "1"

# SHAKTI_HELD_SLOPE_CAP (default Inf, off): Shakti's held_slope_cap, the real fix for the stall above. A filled
# cell whose gap is held at b_min takes the unclamped gap update's Newton slope in its head row; at a dry freezing
# cell that slope is ~1e7 times its neighbour coupling, so each Picard iteration moved the head only mm. Capped at
# c times that coupling, each iteration closes at least 1/(1 + c) of the remaining step: the day-43 replay
# converged in 11 iterations (caps 0.1 to 10 alike). With FREEZE_DRY_DEFICIT=0 and SHAKTI_HELD_SLOPE_CAP=1 the
# AIS-16 year ran all 365 days on cuDSS, 363 converged (days 362-363 hit the 500-iteration cap, under study), so
# FREEZE_DRY_DEFICIT stays the default for now.
const SHAKTI_HELD_SLOPE_CAP = parse(Float64, get(ENV, "SHAKTI_HELD_SLOPE_CAP", "Inf"))

"""Freeze GROUNDED cells with b <= b_min (to 1e-6 relative) and G + Q_b - q_T < 0. Returns the count."""
function freeze_dry_deficit!(shakti_sim)
    s, p = shakti_sim.state, shakti_sim.p
    sel = (s.mask .== Shakti.GROUNDED) .& (s.b .<= p.b_min * (1 + 1e-6)) .& ((s.G .+ s.Q_b .- s.q_T) .< 0)
    n = count(sel)
    n > 0 && Shakti.freeze_cells!(s, p, sel)
    return n
end

# Enclosed GROUNDED patches (no LAND/OCEAN cell next to any of their cells: all faces closed, nothing
# fixes the head, the head system is singular; AIS-16 at FROZEN_BED_THRESHOLD = -0.1 had 18 patches,
# 322 cells, SingularException in the first solve) are frozen by Shakti itself under
# ModelParameters(freeze_closed_patches = true), inside set_mask! and update_frozen_mask!. A frozen
# patch whose cells are still temperate thaws at the next update_frozen_mask! and is frozen again while
# it stays enclosed, so it is dry (N = overburden) for as long as the cold bed around it has no gap.

"""Hand Shakti's results to Yelmo: N_eff, and to the capacity basal BC the freeze-on capacity C_frz
[m/s ice] and the water-side heat Q_diss, Q_sens [W/m^2]. The gap room is a stock available once per
Yelmo step, while Shakti subcycles in hours, so C_frz is spread over the coming Yelmo step `dt_host` [s].

Shakti's water W is not handed over. In this configuration (method_transport = 0, bkt_N_closure = -1,
basal_bc_method = "capacity", cap_source = "hyd", frz_scale off) no Yelmo physics reads a water
thickness: Fortran `hydro_update` sets hyd%now%W = 0 every Yelmo step, the C API has no thrm_H_w
setter, and the till bucket W_til only enters the legacy basal BC and the frozen-bed sliding factor,
both off here. The water reaches Yelmo through N and C_frz."""
function FastHydrology_to_Yelmo_Shakti!(yelmo, shakti_sim;
        dt_host = max(shakti_sim.dt[], yelmo.p.yelmo.dt_min * SEC_YEAR))
    s = shakti_sim.state
    interior(yelmo.dyn.N_eff, :, :, 1) .= Array(s.N)
    C_frz = Array(Shakti.freeze_on_capacity!(fill!(similar(s.b), 0), shakti_sim; dt = dt_host))
    _push_exchange!(yelmo; C_frz = C_frz, Q_diss = Array(s.Q_diss), Q_sens = Array(s.Q_sens))
    return nothing
end

# ── Stepping ─────────────────────────────────────────────────────────────────

"""One Shakti step per Yelmo step (Shakti built with the same dt); guards against a mismatch."""
function couple_step!(model::ShaktiHydroModel, sim, yelmo, dt; frozen_bed_threshold = nothing)
    shakti_sim = model.sim
    isapprox(dt * SEC_YEAR, shakti_sim.dt[]; rtol = 1e-8) || error(
        "couple_step! (Shakti): outer dt = $dt yr ($(dt * SEC_YEAR) s) does not match shakti_sim.dt[] = " *
        "$(shakti_sim.dt[]) s -- rebuild the Shakti sim with the dt actually used by run!.")
    Yelmo_to_FastHydrology_Shakti!(shakti_sim, yelmo)
    frozen_bed_threshold !== nothing && update_frozen_bed!(shakti_sim, yelmo)
    _sync_zs!(shakti_sim)
    FastHydrology.step!(sim)
    FastHydrology_to_Yelmo_Shakti!(yelmo, shakti_sim)
end

const _shakti_read_at = Ref(NaN)   # Yelmo time Shakti last read its fields at

"""Shakti: step Shakti every call (dt = its own step), and Yelmo only once `t` is DT_YELMO_YR past
Yelmo's time. Shakti re-reads Yelmo's fields (and mask) only after Yelmo has moved, and pushes N,
C_frz, Q_diss, Q_sens right before each Yelmo step, with C_frz spread over that Yelmo step."""
function _step!(model::ShaktiHydroModel, coupling, yelmo, t, dt)
    ss = model.sim
    if yelmo.time != _shakti_read_at[]
        Yelmo_to_FastHydrology_Shakti!(ss, yelmo)
        coupling.frozen_bed_threshold !== nothing && update_frozen_bed!(ss, yelmo)
        _shakti_read_at[] = yelmo.time
    end
    _sync_zs!(ss)   # Shakti's H stays Yelmo's H_ice as its gap evolves between Yelmo steps
    FastHydrology.step!(coupling.sim)
    dt_y = t - yelmo.time
    if dt_y >= DT_YELMO_YR - 1e-3dt
        FastHydrology_to_Yelmo_Shakti!(yelmo, ss; dt_host = max(ss.dt[], dt_y * SEC_YEAR))
        Yelmo.step!(yelmo, dt_y)
    end
end
