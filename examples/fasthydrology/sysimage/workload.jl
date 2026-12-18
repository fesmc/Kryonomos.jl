# Precompile workload of build_sysimage.jl: a short coupled YelmoMirror + Shakti run (10 days, 1-day Shakti steps, a
# Yelmo step every 0.02 yr) through the Antarctica driver, so the calls the coupled runs make into the image's
# packages are compiled into it. Needs the driver's data (CODING_DIR, ANT_GRID) and a GPU (SHAKTI_SOLVER=cudss).
for (k, v) in ("FASTHYDRO_BRANCH" => "4", "TIME_END_SHAKTI_DAYS" => "10.0", "DT_SHAKTI_HOURS" => "24.0",
               "DT_YELMO_YR" => "0.02", "SHAKTI_SOLVER" => "cudss", "FASTHYDRO_BACKEND" => "mirror")
    haskey(ENV, k) || (ENV[k] = v)
end
include(joinpath(@__DIR__, "..", "Antarctica_yelmo-fasthydrology.jl"))
