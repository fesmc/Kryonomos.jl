# ── Yelmo side of the coupling: model setup and the fields every hydrology model reads ──
#
# The Yelmo backend for coupled runs is YelmoMirror (Fortran Yelmo through the C API): the pure-Julia
# YelmoModel (FASTHYDRO_BACKEND=yelmo) is kept for comparison only, it is much slower on the coupled
# setups. Domain-specific construction (build_yelmo_mirror, the namelists, forcing) stays in the drivers.

# Heat from below [W/m^2] for the hydrology's melt balance: the flux at the top of Yelmo's bedrock
# column (Q_rock), which is what Yelmo's own basal balance uses -- not Q_geo at depth, which differs
# while the bedrock is still warming. With Q_geo, L*mdot = G + Q_b + Q_wat - q_T is off from Yelmo's
# balance by Q_geo - Q_rock. SHAKTI_G_SOURCE=geo restores the old behaviour.
const G_SOURCE = get(ENV, "SHAKTI_G_SOURCE", "rock")
_G(yelmo) = interior(G_SOURCE == "geo" ? yelmo.bnd.Q_geo : yelmo.thrm.Q_rock, :, :, 1) .* 1e-3

"""Englacial water drained to the bed [m/yr ice equivalent] (Yelmo's melt_int; zero where the
backend does not provide it)."""
_melt_int(yelmo) = hasproperty(yelmo.thrm, :melt_int) ? interior(yelmo.thrm.melt_int, :, :, 1) :
                   zeros(size(interior(yelmo.thrm.Q_ice_b, :, :, 1)))

"""Replace field `f` in struct `s` with value `v`, returning a new instance."""
function _override_field(s, f::Symbol, v)
    vals = (n === f ? v : getfield(s, n) for n in fieldnames(typeof(s)))
    return typeof(s)(vals...)
end

# Namelist editing for the Fortran side (YelmoMirror reads the namelist file verbatim).
_nml_val(v::Bool) = v ? ".true." : ".false."
_nml_val(v::AbstractString) = "'" * v * "'"
_nml_val(v) = string(v)
"""Set `key = value` in namelist group `&group` of `txt` (replacing the key or appending it)."""
function _nml_set(txt::AbstractString, group::AbstractString, key::AbstractString, val)
    m = match(Regex("^&$(group)[ \\t]*\\n(.*?)^/", "ms"), txt)
    m === nothing && error("namelist group &$group not found")
    lines = split(chomp(m.captures[1]), '\n')
    i = findfirst(l -> (k = match(r"^\s*(\w+)\s*=", l); k !== nothing && lowercase(k.captures[1]) == lowercase(key)), lines)
    newl = " $(key) = $(_nml_val(val))"
    i === nothing ? push!(lines, newl) : (lines[i] = newl)
    return txt[1:prevind(txt, m.offset)] * "&$(group)\n" * join(lines, "\n") * "\n/" * txt[m.offset + ncodeunits(m.match):end]
end

"""Build a fresh, initialized Yelmo model (same recipe every time, so runs start from the same t=0
state). `external_neff` must match whatever the coupling built from the returned model will do:
`true` for a branch that pushes hydrology-derived N_eff every step (K24/HAB/Shakti/Aguamenti), `false` for
"No coupling" (see `build_yelmo_parameters`/`build_yelmo_parameters_mirror`).

Dispatches on the global `BACKEND` ("yelmo" or "mirror"). The N_eff bootstrap seed below applies
identically to both: `init_state!` (called at the end, for either backend) runs an internal
predictor/corrector spin-up -- including one velocity solve -- before the main time loop has
ever called `couple_step!` to push a real hydrology-derived N_eff. For "mirror", `init_state!`
also does `yelmo_sync!` first thing, pushing whatever's currently in `yelmo.dyn.N_eff` (Julia
buffer) into Fortran before that spin-up runs -- so seeding it here works the same way for both
backends, just via a different underlying push mechanism."""
function setup_yelmo(; external_neff::Bool)
    if BACKEND == "mirror"
        p, yelmo = build_yelmo_mirror(; external_neff)
        rho_ice, g = p.phys.rho_ice, p.phys.g
    else
        p, yelmo = build_yelmo(; external_neff)
        yelmo.bnd.H_sed .= 100.0
        rho_ice, g = yelmo.c.rho_ice, yelmo.c.g
    end

    if external_neff
        # With N_eff set externally (yhyd.bkt_N_closure = -1 for
        # external_neff branches), calc_ydyn_neff! is a no-op, so without this N_eff would still
        # be sitting at its Field-allocation default (zero) for that first solve -- a
        # frictionless bed, which is what made the SSA solver diverge before this was added.
        # Seed it with an overburden estimate (same formula as bkt_N_closure == 1, overburden) as a
        # physically reasonable placeholder; the first real couple_step! call overwrites it
        # before the first actual *time* step.
        H_ice = interior(yelmo.tpo.H_ice, :, :, 1)
        interior(yelmo.dyn.N_eff, :, :, 1) .= rho_ice * g .* H_ice
    end

    init_state!(yelmo, 0.0; thrm_method="robin-cold")
    return yelmo
end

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
