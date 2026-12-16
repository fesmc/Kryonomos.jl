# Check that the Fortran library YelmoMirror ccalls (libyelmo_c_api.so) was built from the yelmo
# source it sits in. The namelists here are minimal-override files: every absent key takes the
# value of yelmo's input/yelmo_defaults.nml, which Fortran reads at run time. A library built from
# an older commit than that file silently runs other physics or stops on unknown keys, so the
# drivers refuse to start on a mismatch.
#
# The build writes `libyelmo_c_api.so.githash` next to the library (lines "<repo> <sha>", "built
# <date>"); this compares each recorded sha with the checkout's HEAD. Uncommitted changes under a
# repo's src/ are a warning. YELMO_SKIP_BUILD_CHECK=1 skips the check (say why in the run log).

"""
    check_yelmo_build(lib) -> Nothing

Error if the `libyelmo_c_api.so` at `lib` was built from a different commit than the yelmo
checkout it lives in (or one of its dependency checkouts: fesm-utils, FastHydrology, elsa, tracer).
"""
function check_yelmo_build(lib::AbstractString)
    get(ENV, "YELMO_SKIP_BUILD_CHECK", "0") == "1" &&
        (@warn "YELMO_SKIP_BUILD_CHECK=1: not checking that $lib matches its source"; return nothing)
    lib  = realpath(lib)
    root = realpath(joinpath(dirname(lib), "..", ".."))        # <yelmo>/libyelmo/include/lib.so
    hashfile = lib * ".githash"
    isfile(hashfile) || error("""no build record $hashfile: rebuild libyelmo_c_api.so with the
        build script, which records the commits it was built from""")
    recorded = Dict{String,String}()
    for l in eachline(hashfile)
        w = split(l)
        length(w) == 2 && w[1] != "built" && (recorded[w[1]] = w[2])
    end
    haskey(recorded, "yelmo") || error("$hashfile records no yelmo commit")
    bad = String[]
    for (repo, sha) in recorded
        dir = repo == "yelmo" ? root : joinpath(root, repo)
        isdir(joinpath(dir, ".git")) || (push!(bad, "$repo: no checkout at $dir"); continue)
        head = readchomp(`git -C $dir rev-parse HEAD`)
        head == sha || push!(bad, "$repo: library built from $(sha[1:9]), checkout is at $(head[1:9])")
        dirty = readchomp(`git -C $dir status --porcelain --untracked-files=no -- src`)
        isempty(dirty) || @warn "$repo has uncommitted changes under src/ (the library may not match them)" dirty
    end
    isempty(bad) || error("libyelmo_c_api.so does not match its source ($root):\n  " *
        join(bad, "\n  ") * "\nRebuild the library (yelmo-c, pic=1) or set YELMO_SKIP_BUILD_CHECK=1.")
    @info "Yelmo library matches its source" lib yelmo = recorded["yelmo"][1:9] built = filter(startswith("built"), readlines(hashfile))
    return nothing
end
