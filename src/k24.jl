# ── K24 (Kazmierczak et al. 2024), FastHydrology's KazmierczakHydroModel ──────
#
# Steady-state hydrology, re-solved from Yelmo's state every coupling step:
#   Yelmo -> K24: mask, H_ice, z_bed, |u_b|, basal rate factor, tau_b, G, q_T, i_eb, bed type kappa.
#   K24 -> Yelmo: N_eff, and for the capacity basal BC the freeze-on capacity C_frz and Q_diss.
# With k24_ub_hook (default) Yelmo's velocity solve re-evaluates N in every DIVA iteration.
#
# Settings (see `Settings`): k24_sliding, k24_ub_hook, kappa, kappa_bed, k24_friction, k24_n_min, k24_kamb86,
# and the spin-up options (all off by default): k24_frozen_bed/hyst, k24_w_sat, k24_tau_n, k24_relax_qt,
# k24_cold_absorb, k24_freeze_demand, k24_cfrz_off, k24_tau_src, k24_hold. Each is described next to the code
# that uses it, under its environment variable's name (K24_*).
#
# Run state of the options below (one coupled run per process, like the Shakti coupling's): the previous
# step's q_T, N and water-side heat, the frozen mask, the present-day bed, the K24_HOLD reference.

# K24's frictional heat comes from a sliding law. "field" (default, K24 sliding law 4) is
# PrescribedFieldSlidingLaw with Yelmo's own basal stress tau_b, refreshed every step; "none" is
# NoFrictionSlidingLaw. With no friction K24's source at cold bases becomes -Q_b/L (q_T already
# contains the frictional heat), and N and u_b alternate step to step.
# K24 is steady, so N is a function of u_b. Computed once per Yelmo step from the previous u_b, N and
# u_b alternate between two states (a 2-step cycle in thousands of cells). With K24_UB_HOOK=1
# (default) Yelmo's DIVA iteration re-evaluates N from each iteration's u_b through
# `yelmo.hooks.neff_from_ub` (FastHydrology.N_from_ub!, routing held from the step's full K24 update),
# so N and u_b converge together. 0 restores the once-per-step N. Julia backend only.
# Rate factor K24 sees: _A_visc, the basal layer with K24_A_BASAL=1 (default) or the depth average with 0
# (settings().basal_rate_factor).
#
# Bed type kappa (0: hard, 1: soft). K24_KAPPA=hard (default) is 0 everywhere; mixed_smooth is K24's own
# Antarctic rule (Kazmierczak et al. 2024, Sect. 4.1, "heterogeneous mixed"): soft below -1500 m bed
# elevation, hard above -500 m, linear in between; mixed is the sharp version at -1000 m. The bed is the
# present-day observed one (K24_KAPPA_BED=pd, default: bed type as a property of the substrate, set once)
# or the current, isostatically moving z_bed (K24_KAPPA_BED=now, recomputed at every K24 update).
# Present-day bed for K24_KAPPA_BED=pd. YelmoMirror cannot read dta%pd%z_bed (the C API has no
# dta_pd_z_bed getter, the Julia field is never filled), so on Mirror it is Yelmo's reference bed
# bnd%z_bed_ref (the observed bed after Yelmo's topography initialisation, before any isostatic
# change), taken the first time it is needed; a driver may set it beforehand (Antarctica_k24_spinup.jl
# does, cross-checked against the observation file).
const K24_PD_BED = Ref{Union{Nothing, Matrix{Float64}}}(nothing)
function _kappa_bed(yelmo)
    settings().k24_kappa_bed == "now" && return Float64.(interior(yelmo.bnd.z_bed, :, :, 1))
    K24_PD_BED[] !== nothing && return K24_PD_BED[]
    is_mirror(yelmo) && return (K24_PD_BED[] = Float64.(interior(yelmo.bnd.z_bed_ref, :, :, 1)))
    return Float64.(interior(yelmo.dta.pd_z_bed, :, :, 1))
end
function _kappa(yelmo)
    s = settings()
    s.k24_kappa === :hard && return zeros(yelmo.g.Nx, yelmo.g.Ny)   # needs no bed
    return FastHydrology.initialize_κ(yelmo.g.Nx, yelmo.g.Ny, _kappa_bed(yelmo); bed_rheology = s.k24_kappa)
end
#
# Frictional heat in K24's water source: "cell" (default) tau_b*|u_b| at cell centres; "faces"
# (StaggeredFriction) tau_x*u_x and tau_y*u_y formed on the C-grid faces and averaged to the centre, the
# construction of Yelmo's qb_method = 1; "nodes" (StaggeredFriction(quadrature = true)) |u||tau| at the
# 2x2 Gauss points, Yelmo's qb_method = 4. Pair it with the matching ytherm.qb_method so K24's melt and
# Yelmo's basal energy balance see the same heat.
# Face velocities in Yelmo's acx/acy convention, (Nx, Ny) with ux[i, j] on the face between cells i and i+1.
# Oceananigans Face fields carry Nx+1 faces with the Fortran acx array at 2:end (YelmoMirror _get_var!).
_acx(f, Nx) = (a = interior(f, :, :, 1); size(a, 1) == Nx + 1 ? a[2:end, :] : a)
_acy(f, Ny) = (a = interior(f, :, :, 1); size(a, 2) == Ny + 1 ? a[:, 2:end] : a)
_ub_faces(yelmo) = (perYear2perSecond.(_acx(yelmo.dyn.ux_b, yelmo.g.Nx)), perYear2perSecond.(_acy(yelmo.dyn.uy_b, yelmo.g.Ny)))
_friction_discretization(yelmo) = settings().k24_friction == "cell" ? CellCentredFriction() :
    StaggeredFriction(_ub_faces(yelmo)...; quadrature = settings().k24_friction == "nodes")

# Frozen bed (K24_FROZEN_BED = T'_b threshold [K]; default none). K24 has no frozen bed and routes water under any
# grounded ice. With a threshold, cells with T'_b below it leave K24's routing domain (water cannot pass; water that
# reaches a frozen front leaves the domain, i.e. refreezes) and are dry: N = overburden, in the full update and in the
# DIVA callback. A frozen cell thaws at T'_b >= threshold + K24_FROZEN_HYST, so cells at the threshold do not flip
# every update. The frozen state is updated once per full K24 update (couple_step!).
const K24_FROZEN      = Ref{Union{Nothing, BitMatrix}}(nothing)
function _update_frozen!(yelmo)
    s = settings()
    s.k24_frozen_bed === nothing && return nothing
    T = Array(interior(yelmo.thrm.T_prime_b, :, :, 1))
    if K24_FROZEN[] === nothing
        K24_FROZEN[] = BitMatrix(T .< s.k24_frozen_bed)
    else
        f = K24_FROZEN[]
        f .= ifelse.(T .< s.k24_frozen_bed, true, ifelse.(T .>= s.k24_frozen_bed + s.k24_frozen_hyst, false, f))
    end
    return K24_FROZEN[]
end
# frozen-bed cells stay out of the solve, as before: grounded ice that is not solved is OTHER_BASIN
_k24_mask(yelmo) = _fh_mask(yelmo, K24_FROZEN[])
"""Dry frozen bed: N = overburden rho_i g H at grounded frozen cells (no-op without `settings().k24_frozen_bed`)."""
function _frozen_N!(N::AbstractMatrix, yelmo)
    K24_FROZEN[] === nothing && return N
    fr = K24_FROZEN[] .& _grounded(yelmo)
    H  = interior(yelmo.tpo.H_ice, :, :, 1)
    @inbounds for I in findall(fr)
        N[I] = RHO_I * 9.81 * H[I]   # Earth g, as Yelmo's phys_const
    end
    return N
end

# Two optional treatments of the N K24 hands Yelmo (both off by default), applied after the frozen-bed
# override wherever N is pushed (full update and DIVA callback):
#  - K24_W_SAT [m] > 0: wetness blend N = Po - (Po - N_K24) min(1, W / K24_W_SAT). K24's hard-bed N drops
#    from overburden to ~N_K24 for any trickle (N_inf ~ Q^-0.27), a near-switch at a cell's wet/dry edge;
#    the blend makes N continuous in the water thickness, as a till-saturation closure does.
#  - K24_TAU_N [yr] > 0: implicit time relaxation N = N_prev + a (N_K24 - N_prev), a = dt / (tau + dt),
#    N_prev the N Yelmo used over the previous coupling step. Filters the coupling-step flicker of K24 N
#    (cold-bed cells fed by a trickle switch wet/dry with the lagged freeze-on exchange). Active once the
#    host sets K24_RELAX_N_ON[] = true (after any start-up use of the raw K24 N).
const K24_RELAX_N_ON = Ref(false)
const K24_N_PREV     = Ref{Union{Nothing, Matrix{Float64}}}(nothing)
const K24_DT         = Ref(NaN)
function _post_N!(N::AbstractMatrix, yelmo, sim)
    s = settings()
    _frozen_N!(N, yelmo)
    if s.k24_w_sat > 0
        H = interior(yelmo.tpo.H_ice, :, :, 1); W = sim.state.W; g = _grounded(yelmo)
        @inbounds for I in eachindex(N)
            g[I] || continue
            Po = RHO_I * 9.81 * H[I]
            N[I] = Po - (Po - N[I]) * min(1.0, W[I] / s.k24_w_sat)
        end
    end
    if s.k24_tau_n > 0 && K24_RELAX_N_ON[] && K24_N_PREV[] !== nothing && isfinite(K24_DT[])
        a = K24_DT[] / (s.k24_tau_n + K24_DT[])
        @. N = K24_N_PREV[] + a * (N - K24_N_PREV[])
    end
    return N
end

"""Build a FastHydrology SteadyStateSimulation wrapping KazmierczakHydroModel, from `yelmo`'s current fields."""
function build_hydrology_sim_K24(yelmo)

    T = Float32

    Nx, Ny = yelmo.g.Nx, yelmo.g.Ny
    xlims  = (0, T(yelmo.g.Δxᶜᵃᵃ * Nx))
    ylims  = (0, T(yelmo.g.Δyᵃᶜᵃ * Ny))

    _update_frozen!(yelmo)
    mask    = _k24_mask(yelmo)
    h       = interior(yelmo.tpo.H_ice,  :, :, 1)   # ice thickness
    b       = interior(yelmo.bnd.z_bed,  :, :, 1)   # bedrock elevation
    abs_v_b = perYear2perSecond.(interior(yelmo.dyn.uxy_b, :, :, 1))              # basal speed
    A_visc  = _A_visc(yelmo)   # basal (or depth-averaged) rate factor, see _A_visc
    # Water source from terms [W/m^2] and water from above [kg/m^2/s] (see _q_T/_melt_int).
    G       = _G(yelmo)
    q_T     = _q_T_k24(yelmo)
    i_eb    = perYear2perSecond.(_melt_int(yelmo) .* RHO_I)
    kappa   = T.(_kappa(yelmo))   # bed hardness (0: hard, 1: soft), see K24_KAPPA

    coupling_length_kamb86 = settings().k24_kamb86   # stress-gradient coupling length [ice thicknesses]; 0 disables the smoothing
    fill_iters    = 10    # iterations to fill local minima in potential field

    grid  = ArrayHydroGrid(Nx, Ny, xlims, ylims; T = T)
    sliding_law = settings().k24_sliding == "field" ? PrescribedFieldSlidingLaw(grid, T.(interior(yelmo.dyn.taub, :, :, 1))) :
                                           NoFrictionSlidingLaw()
    # FastHydrology wants every field in the grid's float type; YelmoMirror hands Float64 arrays back
    abs_v_b, A_visc, G, q_T, i_eb = T.(abs_v_b), T.(A_visc), T.(G), T.(q_T), T.(i_eb)
    model = KazmierczakHydroModel(grid, kappa, abs_v_b, A_visc, G, q_T; i_eb = i_eb, rho_i = RHO_I, L_w = L_ICE,
                                  coupling_length_kamb86 = coupling_length_kamb86, fill_iters = fill_iters,
                                  sliding_law = sliding_law, N_min = settings().k24_n_min,
                                  friction_discretization = _friction_discretization(yelmo))
    state = HydroState(grid, HydroMask(mask), h, b; z_sl = _z_sl(yelmo))   # Yelmo's sea level, per cell
    return SteadyStateSimulation(model, grid, state)
end

"""Copy Yelmo fields → FastHydrology state/model (K24)."""
function Yelmo_to_FastHydrology_K24!(sim, yelmo)
    _update_frozen!(yelmo)
    sim.state.mask    .= _k24_mask(yelmo)
    sim.state.h       .= interior(yelmo.tpo.H_ice, :, :, 1)
    sim.state.b       .= interior(yelmo.bnd.z_bed, :, :, 1)
    sim.state.z_sl    .= interior(yelmo.bnd.z_sl, :, :, 1)
    sim.model.abs_v_b .= perYear2perSecond.(interior(yelmo.dyn.uxy_b, :, :, 1))
    sim.model.A_visc  .= _A_visc(yelmo)
    set_basal_terms!(sim.model; G = _G(yelmo), q_T = _q_T_k24(yelmo),
                     i_eb = perYear2perSecond.(_melt_int(yelmo) .* RHO_I))
    settings().k24_kappa_bed == "now" && (sim.model.kappa .= _kappa(yelmo))
    if sim.model.friction_discretization isa StaggeredFriction   # this step's face velocities
        ux, uy = _ub_faces(yelmo)
        sim.model.friction_discretization.ux .= ux
        sim.model.friction_discretization.uy .= uy
    end
    settings().k24_sliding == "field" && (sim.model.sliding_law.tau_b .= interior(yelmo.dyn.taub, :, :, 1))   # [Pa]
end

"""Install the DIVA-iteration hook that re-evaluates K24's N from the iteration's basal velocity
(`yelmo.hooks.neff_from_ub`, see YelmoHooks.jl). N comes from `FastHydrology.N_from_ub!`: the routing
(q, |grad phi|, phi0) stays as the step's full K24 update (`couple_step!`) left it; the geometry and
rate factor the velocity solve uses are refreshed in place, as the inputs of that update were.
Requires `yhyd.bkt_N_closure = -1` (set by `external_neff`). A no-op for models whose N does not respond to
u_b. Julia backend: `yelmo.hooks.neff_from_ub`; Mirror backend: Fortran Yelmo's DIVA iteration calls back into
Julia (`yelmo_set_neff_callback!`)."""
const NEFF_CALLS = Ref(0)   # calls of the N hook (diagnostic)
const NEFF_TIME  = Ref(0.0) # wall time spent in the N hook [s] (diagnostic)
const NEFF_IN = Ref{Any}(nothing)   # N the first call of a step received (diagnostic)
function install_ub_hook!(coupling::CoupledHydrology{<:SteadyStateSimulation{<:KazmierczakHydroModel}}, yelmo)
    settings().k24_ub_hook || return nothing
    sim = coupling.sim
    FastHydrology.N_responds_to_ub(sim.model) || return nothing
    if is_mirror(yelmo)
        # Fortran Yelmo calls this in every DIVA Picard iteration with the iteration's basal speed
        # [m/yr] on aa-nodes and takes N [Pa] back (yelmo_set_neff_callback!). The geometry, rate
        # factor and the routing are those of this step's `couple_step!`, which ran just before.
        Yelmo.yelmo_set_neff_callback!(yelmo, function (N_eff, uxy_b)
            t0 = time()
            NEFF_CALLS[] += 1
            NEFF_IN[] === nothing && (NEFF_IN[] = copy(N_eff))
            "A" in settings().k24_hold && K24_HOLD_REF[] !== nothing && (sim.model.A_visc .= K24_HOLD_REF[].A)
            FastHydrology.N_from_ub!(sim.model, sim.grid, sim.state, perYear2perSecond.(uxy_b))
            N_eff .= sim.state.N
            _post_N!(N_eff, yelmo, sim)
            NEFF_TIME[] += time() - t0
            return nothing
        end)
        return nothing
    end
    yelmo.hooks.neff_from_ub = function (N_eff, ux_b, uy_b)
        NEFF_CALLS[] += 1
        uxy_b = yelmo.dyn.uxy_b   # scratch aa field: rebuilt by Yelmo's end-of-step diagnostics
        Yelmo.calc_magnitude_from_staggered!(uxy_b, ux_b, uy_b, yelmo.tpo.f_ice_dyn)
        sim.state.mask   .= _k24_mask(yelmo)
        sim.state.h      .= interior(yelmo.tpo.H_ice, :, :, 1)
        sim.model.A_visc .= _A_visc(yelmo)
        FastHydrology.N_from_ub!(sim.model, sim.grid, sim.state, perYear2perSecond.(interior(uxy_b, :, :, 1)))
        interior(N_eff, :, :, 1) .= sim.state.N
        _post_N!(view(interior(N_eff), :, :, 1), yelmo, sim)
        return nothing
    end
    return nothing
end

"""Copy FastHydrology outputs → Yelmo boundary fields (K24)."""
function FastHydrology_to_Yelmo_K24!(yelmo, sim)
    yelmo.dyn.N_eff .= sim.state.N   # effective pressure
    _post_N!(view(interior(yelmo.dyn.N_eff), :, :, 1), yelmo, sim)   # dry frozen bed, wetness blend, time relaxation
    # W is not handed over: no Yelmo physics reads it here (see FastHydrology_to_Yelmo_Shakti!)
    C_frz = FastHydrology.freeze_on_capacity!(zeros(size(interior(yelmo.dyn.N_eff, :, :, 1))), sim.model, sim.grid, sim.state)
    pass = _pass_through_cells(yelmo)
    pass === nothing || (C_frz[pass] .= 0)
    settings().k24_freeze_demand && (C_frz .= min.(C_frz, max.(perYear2perSecond.(_bmb_star(yelmo)), 0.0)))   # what K24 froze
    settings().k24_cfrz_off && (C_frz .= 0)   # diagnostic: Yelmo never refreezes K24 water (no latent heat from routed water)
    Q_diss = Array{Float64}(sim.model.Q_diss)
    K24_QWAT_PREV[] = Q_diss
    _push_exchange!(yelmo; C_frz = C_frz, Q_diss = Q_diss)
end

# ── Stepping ─────────────────────────────────────────────────────────────────

# Feedback-isolation diagnostics (K24_HOLD = comma list; default empty). After the first full K24 update of a run,
# hold one pathway of the K24 -> N dependence at that update's values, everything else live:
#  - source:  the routed water source. G, q_T and i_eb stay as the first update set them, and the frictional heat
#             heat stays at its first-update field: with StaggeredFriction the face velocities are held and tau_b is
#             rescaled as tau_ref |u_b| / |u_b|_ref (so beta and Q_b are the reference ones); with CellCentredFriction
#             tau_b = Q_b_ref / |u_b|. Only Q_diss (dissipation of the routed flux) still varies. Removes the melt feedback (u_b -> Q_b -> melt -> q -> N).
#  - fric / qT: only the frictional heat (as in source) / only q_T of the source (G and i_eb live).
#  - A:       the basal rate factor K24 sees (A_visc), in the full update and the DIVA hook. Removes the
#             softening feedback (warm base -> large A -> low N, N_inf ~ A^(-1/3)).
#  - geom:    the routing geometry: K24's flux solve sees the first update's ice thickness and bed (so the hydraulic
#             potential, flow directions and phi0 stay), then N is re-evaluated with the live overburden. Removes the
#             water-piracy feedback (H -> phi -> flow paths -> q -> N); the source stays live.
#  - routing: no full K24 update after the first: q, |grad phi0| and phi0 stay; each step only re-evaluates N
#             (update_N!) from the live u_b, overburden and A. Removes every routing/source/geometry feedback.
const K24_HOLD_REF = Ref{Any}(nothing)   # (; G, q_T, i_eb, Q_b, A) of the first full update
function _hold_capture!(sim)
    m = sim.model
    K24_HOLD_REF[] = (; G = Array(m.G), q_T = Array(m.q_T),
                        i_eb = Array(m.i_eb), Q_b = Array(m.Q_b),
                        A = Array(m.A_visc), tau = Array(m.sliding_law.tau_b),
                        ub = Array(m.abs_v_b),
                        fx = m.friction_discretization isa StaggeredFriction ? copy(m.friction_discretization.ux) : nothing,
                        fy = m.friction_discretization isa StaggeredFriction ? copy(m.friction_discretization.uy) : nothing,
                        h = Array(sim.state.h), b = Array(sim.state.b), z_sl = Array(sim.state.z_sl))
    @info "K24_HOLD reference captured" settings().k24_hold
end
function _hold_apply!(sim)
    (isempty(settings().k24_hold) || K24_HOLD_REF[] === nothing) && return nothing
    r = K24_HOLD_REF[]; m = sim.model
    "source" in settings().k24_hold && set_basal_terms!(m; G = r.G, q_T = r.q_T, i_eb = r.i_eb)
    "qT" in settings().k24_hold && set_basal_terms!(m; q_T = r.q_T)
    if "source" in settings().k24_hold || "fric" in settings().k24_hold
        ub = Array(m.abs_v_b)
        if m.friction_discretization isa StaggeredFriction
            m.friction_discretization.ux .= r.fx; m.friction_discretization.uy .= r.fy
            uf = m.friction_discretization.u_floor   # beta = tau_b / max(|u_b|, u_floor) = the reference beta
            m.sliding_law.tau_b .= r.tau .* max.(ub, uf) ./ max.(r.ub, uf)
        else
            m.sliding_law.tau_b .= ifelse.(ub .> 0, r.Q_b ./ max.(ub, 1e-20), 0.0)
        end
    end
    "A" in settings().k24_hold && (m.A_visc .= r.A)
    return nothing
end

"""One K24 update per Yelmo step: push Yelmo -> solve -> pull. `frozen_bed_threshold` is Shakti's and
Aguamenti's frozen bed; K24's own is `settings().k24_frozen_bed`."""
function couple_step!(::KazmierczakHydroModel, sim, yelmo, dt; frozen_bed_threshold = nothing)
    K24_DT[] = dt
    K24_N_PREV[] = Array{Float64}(interior(yelmo.dyn.N_eff, :, :, 1))   # the N Yelmo used last step (see K24_TAU_N)
    if "routing" in settings().k24_hold && K24_HOLD_REF[] !== nothing
        # N only, from the held routing: live overburden, mask and u_b; A live unless also held
        sim.state.h .= interior(yelmo.tpo.H_ice, :, :, 1)
        sim.model.A_visc .= _A_visc(yelmo)
        _hold_apply!(sim)
        FastHydrology.N_from_ub!(sim.model, sim.grid, sim.state, perYear2perSecond.(interior(yelmo.dyn.uxy_b, :, :, 1)))
        FastHydrology_to_Yelmo_K24!(yelmo, sim)
        return nothing
    end
    Yelmo_to_FastHydrology_K24!(sim, yelmo)
    _hold_apply!(sim)
    if "geom" in settings().k24_hold && K24_HOLD_REF[] !== nothing
        sim.state.h .= K24_HOLD_REF[].h; sim.state.b .= K24_HOLD_REF[].b; sim.state.z_sl .= K24_HOLD_REF[].z_sl
        FastHydrology.run!(sim)   # routing on the held geometry
        sim.state.h .= interior(yelmo.tpo.H_ice, :, :, 1); sim.state.b .= interior(yelmo.bnd.z_bed, :, :, 1)
        sim.state.z_sl .= interior(yelmo.bnd.z_sl, :, :, 1)
        FastHydrology.update_N!(sim.model, sim.grid, sim.state)   # live overburden
    else
        FastHydrology.run!(sim)
    end
    FastHydrology_to_Yelmo_K24!(yelmo, sim)
    isempty(settings().k24_hold) || K24_HOLD_REF[] !== nothing || _hold_capture!(sim)
end

# ── q_T options (K24 spin-up) ─────────────────────────────────────────────────

# Under-relaxation of the q_T K24 receives (K24_RELAX_QT = omega in (0, 1]; 1: off). q_T is lagged one
# coupling step and, under the capacity basal BC, carries the latent heat of the freeze-on Yelmo did with
# K24's previous water: K24 reads it as basal cooling and freezes its water away, Yelmo then has none to
# freeze, q_T drops, the water returns -- a period-2 oscillation (gain ~1) at cold-bed cells fed by a
# trickle. q_T <- q_T + omega (Q_ice_b - q_T) damps it (omega = 0.5 removes the period-2 mode in one step)
# and leaves the fixed point unchanged.
const K24_QT_PREV  = Ref{Union{Nothing, Matrix{Float64}}}(nothing)
function _q_T_relaxed(yelmo)
    qT = Float64.(_q_T(yelmo))
    (settings().k24_relax_qt >= 1 || K24_QT_PREV[] === nothing) && return (K24_QT_PREV[] = qT)
    return (K24_QT_PREV[] = K24_QT_PREV[] .+ settings().k24_relax_qt .* (qT .- K24_QT_PREV[]))
end
# Same-step freeze-on at cold bases (K24_COLD_ABSORB = T'_b tolerance [K]; default none). Under the capacity
# basal BC a base below T_pmp takes Yelmo's flux branch and freezes ALL the water routed into it (C_frz) in the
# step it is offered, putting the latent heat into Q_ice_b. Without this option K24 learns of that freezing only
# one step later, as a q_T sink, and removes the same water again from the next step's routing: a cold cell's
# outflow becomes ~max(0, inflow_now - inflow_before), and trickle-fed cold-bed networks flip wet/dry every
# coupling step. With it, the cells Yelmo will treat as cold this step (T'_b < -tol, its is_cold_base test)
# absorb all their inflow in K24's routing (a sink no inflow can exceed, so psi_out clamps to 0: the cell and
# everything it alone feeds are dry), and freeze_on_capacity! hands Yelmo exactly that absorbed inflow, which
# it freezes in the same step. The latent heat in their lagged q_T is then irrelevant to K24.
# STALE since yelmo 10634c9: Yelmo no longer has a fixed cold-base tolerance (cap_cold_tol is gone); a cold
# base is held at T_pmp only if the water also supplies the sensible heat to warm it within the step. The
# pass-through band below still assumes the old 0.01 K test, so leave K24_COLD_ABSORB unset until it is
# re-derived against the new rule.
const K24_ABSORB_QT   = 1.0e3   # [W/m^2] excess of q_T over G at absorbing cells (~100 m/yr of freezing)
# Yelmo's former cold-base test (ytherm cap_cold_tol, 0.01 K; removed in 10634c9). With K24_COLD_ABSORB above it, the slightly cold cells
# in between (-K24_COLD_ABSORB <= T'_b < -YELMO_COLD_TOL; sub-grid temperate patches) pass their water on: K24 routes
# it through, and Yelmo is handed no capacity there (C_frz = 0), so its flux branch freezes nothing and no water is
# removed twice. Freeze-on still happens once, in the step the water arrives, at the clearly cold cells.
const YELMO_COLD_TOL = 0.01
function _pass_through_cells(yelmo)
    (settings().k24_cold_absorb === nothing || settings().k24_cold_absorb <= YELMO_COLD_TOL) && return nothing
    T = interior(yelmo.thrm.T_prime_b, :, :, 1)
    return (T .< -YELMO_COLD_TOL) .& (T .>= -settings().k24_cold_absorb)
end
# Demand-limited same-step freeze-on (K24_FREEZE_DEMAND=1; takes precedence over K24_COLD_ABSORB). Yelmo's
# bmb_grnd_star is the freeze-on rate [m/yr ice, > 0 freezing] that would hold the base at T_pmp, from the start-of-step
# temperature profile: the most water the base can refreeze before its latent heat warms it to melting. K24's q_T is
# replaced by the conductive flux of that pmp-held base, q_T* = G + Q_b + Q_wat + rho_i L bmb_star (exactly Q_ice_b at
# a base Yelmo holds at T_pmp; free of the latent heat a cold base released last step), so each cell's routing sink
# is its freeze demand and K24 freezes min(inflow, demand) in this step. freeze_on_capacity! is capped at the same
# demand, so Yelmo's capacity rule freezes exactly that water in the same step, whichever branch it takes, and a
# cold base never takes more latent heat than warms it to T_pmp (absorb-all froze whole catchments in one cell).
const K24_QWAT_PREV     = Ref{Union{Nothing, Matrix{Float64}}}(nothing)   # water-side heat pushed to Yelmo last step [W/m^2]
_bmb_star(yelmo) = Float64.(interior(yelmo.thrm.bmb_grnd_star, :, :, 1))   # [m/yr ice], > 0 freeze-on
function _q_T_star(yelmo)
    Qwat = K24_QWAT_PREV[] === nothing ? 0.0 : K24_QWAT_PREV[]
    return _G(yelmo) .+ interior(yelmo.thrm.Q_b, :, :, 1) .* 1e-3 .+ Qwat .+
           perYear2perSecond.(RHO_I * L_ICE .* _bmb_star(yelmo))
end
# Thermal memory of the melt source (K24_TAU_SRC [yr] > 0; default 0: off). The net basal energy available for melt,
# S = G + Q_b - q_T [W/m^2] (Q_b: Yelmo's frictional heat), is relaxed in time, S <- S_prev + a (S - S_prev),
# a = dt / (tau + dt), and K24 gets q_T_eff = G + Q_b - S_filtered. Filtering S rather than q_T keeps the exact
# cancellation of Q_b and q_T at cold bases (each alone flips by orders of magnitude more than their sum).
# Targets the cold/temperate switching of cells fed by routed water, without filtering N's response to geometry.
# Diagnostic (K24_CFRZ_OFF=1): hand Yelmo no freeze-on capacity, cutting the routed water -> latent heat -> basal
# temperature link of the coupling (K24 still removes the water at cold beds in its own routing; not energy conserving).
const K24_SRC_PREV = Ref{Union{Nothing, Matrix{Float64}}}(nothing)
function _q_T_k24(yelmo)
    qT = _q_T_k24_raw(yelmo)
    settings().k24_tau_src > 0 || return qT
    base = _G(yelmo) .+ interior(yelmo.thrm.Q_b, :, :, 1) .* 1e-3
    S = base .- qT
    if K24_SRC_PREV[] !== nothing && isfinite(K24_DT[])
        a = K24_DT[] / (settings().k24_tau_src + K24_DT[])
        S = K24_SRC_PREV[] .+ a .* (S .- K24_SRC_PREV[])
    end
    K24_SRC_PREV[] = S
    return base .- S
end
function _q_T_k24_raw(yelmo)
    settings().k24_freeze_demand && return ifelse.(_grounded(yelmo), _q_T_star(yelmo), Float64.(_q_T(yelmo)))
    qT = _q_T_relaxed(yelmo)
    settings().k24_cold_absorb === nothing && return qT
    cold = (interior(yelmo.thrm.T_prime_b, :, :, 1) .< -settings().k24_cold_absorb) .& _grounded(yelmo)
    return ifelse.(cold, _G(yelmo) .+ K24_ABSORB_QT, qT)
end
