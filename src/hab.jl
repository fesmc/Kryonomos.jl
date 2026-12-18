# ── HAB (height above buoyancy) hydrology, FastHydrology's HABHydroModel ──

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
    state = HydroState(grid, HydroMask(mask), h, b; z_sl = _z_sl(yelmo))   # Yelmo's sea level, per cell
    return SteadyStateSimulation(model, grid, state)
end

"""Copy Yelmo fields → FastHydrology state (HAB)."""
function Yelmo_to_FastHydrology_HAB!(sim, yelmo)
    sim.state.mask .= _fh_mask(yelmo)
    sim.state.h    .= interior(yelmo.tpo.H_ice, :, :, 1)
    sim.state.b    .= interior(yelmo.bnd.z_bed, :, :, 1)
    sim.state.z_sl .= interior(yelmo.bnd.z_sl, :, :, 1)
end

"""Copy FastHydrology outputs → Yelmo boundary fields (HAB has no time-evolving water layer, only N)."""
function FastHydrology_to_Yelmo_HAB!(yelmo, sim)
    yelmo.dyn.N_eff .= sim.state.N
end

function couple_step!(::HABHydroModel, sim, yelmo, dt; frozen_bed_threshold = nothing)
    Yelmo_to_FastHydrology_HAB!(sim, yelmo)
    FastHydrology.run!(sim)
    FastHydrology_to_Yelmo_HAB!(yelmo, sim)
end
