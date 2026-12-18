# ── Coupling framework: the coupling types and the time loop, model-agnostic ──
#
# A hydrology model plugs in through `couple_step!(model, sim, yelmo, dt; frozen_bed_threshold)`
# (steady-state models: push Yelmo -> solve -> pull) or its own `_step!` (time-evolving models that
# subcycle, e.g. Shakti), defined in src/<model>.jl (K24: in the example drivers).

abstract type HydrologyCoupling end

"""Fully coupled: Yelmo ↔ FastHydrology exchange each timestep. `S` is whichever FastHydrology
simulation type (`SteadyStateSimulation{KazmierczakHydroModel}`, `SteadyStateSimulation{HABHydroModel}`, `SteadyStateSimulation{AguamentiHydroModel}`,
or `TimeSimulation{ShaktiHydroModel}`) `build_hydrology_sim_*` below produced -- `couple_step!`
dispatches on `sim.model`'s type to run the right coupling for whichever one is active.

`frozen_bed_threshold`: a `T_prime_b` threshold [K] or `nothing` (`settings().frozen_bed_threshold`), forwarded to
`couple_step!` every step (Shakti uses it for its frozen-bed mask; Aguamenti reads the setting directly for its cold mask; K24/HAB ignore it)."""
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

# Yelmo NetCDF output, <rundir>/yelmo_<name>.nc (N_eff is dyn.N_eff): settings().output_dt_yr = nothing (default,
# OUTPUT_DT_YR=end) writes the start and the end of the run, a number writes every that many years (rounded to
# whole coupling steps), 0 writes nothing.
const OUTPUT_GROUPS = [:tpo, :dyn, :thrm, :bnd]
# Yelmo.-qualified: FastHydrology exports a write_output! of its own

"""Open the run's Yelmo output file `<yelmo.rundir>/yelmo_<name>.nc` (see `settings().output_dt_yr`), or
return `nothing`."""
open_output(yelmo, name) = settings().output_dt_yr == 0 ? nothing :
    Yelmo.init_output(yelmo, joinpath(yelmo.rundir, "yelmo_$(name).nc"); selection = Yelmo.OutputSelection(groups = OUTPUT_GROUPS))

"""Write one output slice, stamped with the coupled run's time `t` [yr]. Yelmo's own clock lags it inside a
Shakti run, where Yelmo steps only every `settings().dt_yelmo_yr`."""
function _write_slice!(output, yelmo, t)
    Yelmo.write_output!(output, yelmo)
    output.ds["time"][end] = t
end

"""Run the simulation to `time_end` using whatever coupling strategy is provided. With an `output` from
`open_output`, writes the start and then every `output_dt` years (default: the end only)."""
function run!(coupling::HydrologyCoupling, yelmo; dt=1.0, time_end=3.0, output=nothing,
              output_dt=something(settings().output_dt_yr, time_end))
    every = max(1, round(Int, output_dt / dt))
    output === nothing || _write_slice!(output, yelmo, 0.0)
    for (k, t) in enumerate(dt:dt:time_end)
        step!(coupling, yelmo, t, dt)
        output === nothing || (k % every == 0 && _write_slice!(output, yelmo, t))
        println("t = $t yr")
    end
    output === nothing || close(output)
end

"""Install a hook that re-evaluates N from the basal speed inside Yelmo's velocity solve (a method per
hydrology model whose N responds to u_b: Aguamenti here, K24 in the drivers); a no-op by default."""
install_ub_hook!(coupling, yelmo) = nothing
