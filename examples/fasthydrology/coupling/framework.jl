# ── Coupling framework: the coupling types and the time loop, model-agnostic ──
#
# Included by the ice-sheet drivers (Greenland_/Antarctica_yelmo-fasthydrology.jl). A hydrology model
# plugs in through `couple_step!(model, sim, yelmo, dt; frozen_bed_threshold)` (steady-state models:
# push Yelmo -> solve -> pull) or its own `_step!` (time-evolving models that subcycle, e.g. Shakti),
# defined in coupling/<model>.jl.

abstract type HydrologyCoupling end

"""Fully coupled: Yelmo ↔ FastHydrology exchange each timestep. `S` is whichever FastHydrology
simulation type (`SteadyStateSimulation{KazmierczakHydroModel}`, `SteadyStateSimulation{HABHydroModel}`, `SteadyStateSimulation{AguamentiHydroModel}`,
or `TimeSimulation{ShaktiHydroModel}`) `build_hydrology_sim_*` below produced -- `couple_step!`
dispatches on `sim.model`'s type to run the right coupling for whichever one is active.

`frozen_bed_threshold`: see [`FROZEN_BED_THRESHOLD`](@ref)'s own definition above (a `T_prime_b` threshold in K, or `nothing`) -- forwarded to
`couple_step!` every step (Shakti uses it for its frozen-bed mask; Aguamenti reads FROZEN_BED_THRESHOLD directly for its cold mask; K24/HAB ignore it)."""
struct CoupledHydrology{S, FB} <: HydrologyCoupling
    sim::S
    frozen_bed_threshold::FB
end
CoupledHydrology(sim; frozen_bed_threshold = nothing) = CoupledHydrology(sim, frozen_bed_threshold)

"""No hydrology: Yelmo advances alone."""
struct NoCoupling <: HydrologyCoupling end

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
