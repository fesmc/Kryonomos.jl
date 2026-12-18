"""
    Kryonomos

Two-way coupling of the Yelmo ice-sheet model (YelmoMirror, Fortran Yelmo through its C API) with
subglacial hydrology models: K24, HAB and Aguamenti through FastHydrology.jl, and Shakti.

A coupling is a `HydrologyCoupling`: `NoCoupling()` or `CoupledHydrology(sim)` around a
FastHydrology simulation built by `build_hydrology_sim_K24`, `build_hydrology_sim_HAB`,
`build_hydrology_sim_Shakti` or `build_hydrology_sim_Aguamenti`. `Kryonomos.run!(coupling, yelmo; dt, time_end, output)` advances
both. A new hydrology model plugs in by adding a method to `couple_step!` (or to `_step!`, for a
model that subcycles).

Configuration is read from the environment when it is first needed, not when the package is
compiled (see `Settings`, `settings`, `settings!`).
"""
module Kryonomos

using Statistics: mean
using Oceananigans.Fields: Field, compute!, interior
using Yelmo
using FastHydrology
using Shakti

export Settings, settings, settings!
export RHO_I, RHO_W, L_ICE, SEC_YEAR
export HydrologyCoupling, CoupledHydrology, NoCoupling, couple_step!, install_ub_hook!, open_output
export init_yelmo, check_yelmo_build, is_mirror
export build_hydrology_sim_K24, build_hydrology_sim_HAB, build_hydrology_sim_Shakti, build_hydrology_sim_Aguamenti

include("settings.jl")
include("framework.jl")
include("yelmo.jl")
include("k24.jl")
include("shakti.jl")
include("hab.jl")
include("aguamenti.jl")

end # module
