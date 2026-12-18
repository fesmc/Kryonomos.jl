# ── Aguamenti hydrology, FastHydrology's AguamentiHydroModel ─────────────────
#
# Aguamenti (quasi-steady extension of K24 for hard, soft and mixed beds) has two prognostic fields,
# the till effective stress N_t and the channel indicator chi. It is built from Yelmo's fields,
# put in its steady state once (cold start: N_t = N, chi steady), and then advanced by
# FastHydrology.step! with the coupling dt and Yelmo's thinning rate dHidt (undrained till response).
#
# Exchange with Yelmo (same as K24):
#   Yelmo -> Aguamenti: mask, H_ice, z_bed, |u_b|, basal rate factor, kappa (bed type), G, q_T,
#                       i_eb (melt_int), and the cold mask T'_b < FROZEN_BED_THRESHOLD.
#   Aguamenti -> Yelmo: N_eff (Aguamenti's sliding pressure), and for the capacity basal BC the
#                       freeze-on capacity C_frz (water routed into a cell, which a cold cell
#                       refreezes) and the dissipation heat Q_diss.
# The bed type kappa (0 hard, 1 soft) is the driver's: build_hydrology_sim_Aguamenti(yelmo; kappa).
#
# Settings (see `Settings`):
#   aguamenti_sliding  "none" (default): no frictional heat; "field": frictional heat from Yelmo's basal
#                      stress tau_b, refreshed every step (PrescribedFieldSlidingLaw, as K24's k24_sliding).
#   aguamenti_spinup   number of steady solves at the cold start (default 1).
#   aguamenti_h_w      also write Yelmo's basal water H_w, which the Julia backend's basal BC reads as
#                      "is there water at the bed" (see FastHydrology_to_Yelmo_Aguamenti!). Off by default.
#   aguamenti_ub_hook  N re-evaluated in every DIVA iteration, on both backends (default on).

"""Cold (frozen) base for Aguamenti: T'_b below `settings().frozen_bed_threshold` [K] on grounded ice; none
when the threshold is `nothing`."""
function _aguamenti_cold(yelmo)
    T = interior(yelmo.thrm.T_prime_b, :, :, 1)
    thr = settings().frozen_bed_threshold
    thr === nothing && return zeros(Float64, size(T))
    return Float64.(T .< thr)
end

"""Build a SteadyStateSimulation wrapping AguamentiHydroModel (Float64) from `yelmo`'s current
fields, and put it in its steady state (the cold start of the prognostic N_t and chi). `kappa` is the bed
type on Yelmo's grid (0: hard, 1: soft; e.g. FastHydrology.initialize_κ)."""
function build_hydrology_sim_Aguamenti(yelmo; kappa::AbstractMatrix)
    T = Float64
    Nx, Ny = yelmo.g.Nx, yelmo.g.Ny
    xlims  = (0, T(yelmo.g.Δxᶜᵃᵃ * Nx))
    ylims  = (0, T(yelmo.g.Δyᵃᶜᵃ * Ny))

    mask    = _fh_mask(yelmo)
    h       = T.(interior(yelmo.tpo.H_ice, :, :, 1))
    b       = T.(interior(yelmo.bnd.z_bed, :, :, 1))
    abs_v_b = T.(perYear2perSecond.(interior(yelmo.dyn.uxy_b, :, :, 1)))
    A_visc  = T.(_A_visc(yelmo))
    G       = T.(_G(yelmo))
    q_T     = T.(_q_T(yelmo))
    i_eb    = T.(perYear2perSecond.(_melt_int(yelmo) .* RHO_I))
    kappa   = T.(kappa)

    grid  = ArrayHydroGrid(Nx, Ny, xlims, ylims; T = T)
    s     = settings()
    sliding_law = s.aguamenti_sliding == "field" ? PrescribedFieldSlidingLaw(grid, T.(interior(yelmo.dyn.taub, :, :, 1))) :
                                                   NoFrictionSlidingLaw()
    model = AguamentiHydroModel(grid, kappa, abs_v_b, A_visc, G, q_T;
                                i_eb = i_eb, cold = _aguamenti_cold(yelmo), rho_i = RHO_I, L_w = L_ICE,
                                sliding_law = sliding_law)
    state = HydroState(grid, HydroMask(mask), h, b; z_sl = _z_sl(yelmo))   # Yelmo's sea level, per cell
    for _ in 1:s.aguamenti_spinup
        FastHydrology.update_steady_state!(model, grid, state)
    end
    return SteadyStateSimulation(model, grid, state)
end

"""Copy Yelmo fields → Aguamenti state and inputs."""
function Yelmo_to_FastHydrology_Aguamenti!(sim, yelmo)
    sim.state.mask .= _fh_mask(yelmo)
    sim.state.h    .= interior(yelmo.tpo.H_ice, :, :, 1)
    sim.state.b    .= interior(yelmo.bnd.z_bed, :, :, 1)
    sim.state.z_sl .= interior(yelmo.bnd.z_sl, :, :, 1)
    FastHydrology.set_aguamenti_inputs!(sim.model;
        abs_v_b = perYear2perSecond.(interior(yelmo.dyn.uxy_b, :, :, 1)), A_visc = _A_visc(yelmo),
        cold = _aguamenti_cold(yelmo), G = _G(yelmo), q_T = _q_T(yelmo),
        i_eb = perYear2perSecond.(_melt_int(yelmo) .* RHO_I))
    settings().aguamenti_sliding == "field" && (sim.model.routing.sliding_law.tau_b .= interior(yelmo.dyn.taub, :, :, 1))   # [Pa]
    return nothing
end

"""Copy Aguamenti outputs → Yelmo: N_eff, and C_frz [m/s ice] and Q_diss [W/m^2] for the capacity
basal BC. C_frz is the water routed into each grounded cell (FastHydrology.freeze_on_capacity! on
Aguamenti's routing engine, whose psi_out Aguamenti's tape replay has written: cold cells pass no
water on, the till takes its share). W is not handed over (see FastHydrology_to_Yelmo_Shakti!), unless
`aguamenti_h_w` is on: then Yelmo's basal water H_w, which the Julia backend's thermal BC reads as "is
there water at the bed", is the height of the water layer in wet cells, and Yelmo's full till store
(yhyd.W_til_max) in temperate cells the till leaves dry but still supplies (soft bed, freeze-on covered
by the till), so they stay at the pressure-melting point; 0 in cold cells and dry hard-bed cells."""
function FastHydrology_to_Yelmo_Aguamenti!(yelmo, sim)
    interior(yelmo.dyn.N_eff, :, :, 1) .= sim.state.N
    C_frz = FastHydrology.freeze_on_capacity!(zeros(size(sim.state.N)), sim.model.routing, sim.grid, sim.state)
    _push_exchange!(yelmo; C_frz = C_frz, Q_diss = Array{Float64}(sim.model.Q_diss))
    if settings().aguamenti_h_w
        m = sim.model
        W_til_max = hasproperty(yelmo, :p) && hasproperty(yelmo.p, :yhyd) ? Float64(yelmo.p.yhyd.W_til_max) : 2.0
        till_fed = (m.regime .== FastHydrology.AGUAMENTI_DRY) .& (m.kappa .> 0) .& (m.freeze_deficit .<= 0)
        interior(yelmo.thrm.H_w, :, :, 1) .= ifelse.(till_fed, max.(sim.state.W, W_til_max), sim.state.W)
    end
    return nothing
end

function couple_step!(::AguamentiHydroModel, sim, yelmo, dt; frozen_bed_threshold = nothing)
    Yelmo_to_FastHydrology_Aguamenti!(sim, yelmo)
    dH_dt = perYear2perSecond.(Float64.(interior(yelmo.tpo.dHidt, :, :, 1)))
    FastHydrology.step!(sim.model, sim.grid, sim.state, dt * SEC_YEAR; dH_dt = dH_dt)
    FastHydrology_to_Yelmo_Aguamenti!(yelmo, sim)
    return nothing
end

"""Yelmo calls back in every DIVA iteration with the iteration's |u_b| and takes N [Pa] back; Aguamenti
re-evaluates the flux balance with the routing of this step held (FastHydrology.N_from_ub!). Mirror:
Fortran Yelmo's callback (`yelmo_set_neff_callback!`, |u_b| [m/yr] on aa-nodes); Julia backend:
`yelmo.hooks.neff_from_ub` (the staggered u_b, whose magnitude is formed here)."""
function install_ub_hook!(coupling::CoupledHydrology{<:SteadyStateSimulation{<:AguamentiHydroModel}}, yelmo)
    settings().aguamenti_ub_hook || return nothing
    sim = coupling.sim
    if is_mirror(yelmo)
        Yelmo.yelmo_set_neff_callback!(yelmo, function (N_eff, uxy_b)
            sim.state.h .= interior(yelmo.tpo.H_ice, :, :, 1)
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
        sim.state.h .= interior(yelmo.tpo.H_ice, :, :, 1)
        FastHydrology.N_from_ub!(sim.model, sim.grid, sim.state, perYear2perSecond.(interior(uxy_b, :, :, 1)))
        interior(N_eff, :, :, 1) .= sim.state.N
        return nothing
    end
    return nothing
end
