# ── Yelmo side of the coupling: model setup and the fields every hydrology model reads ──
#
# The Yelmo backend for coupled runs is YelmoMirror (Fortran Yelmo through the C API): the pure-Julia
# YelmoModel is kept for comparison only, it is much slower on the coupled setups. Domain-specific
# construction (the namelists, data, forcing) stays in the drivers, which hand it to `init_yelmo`.

"""`true` for YelmoMirror (Fortran Yelmo), `false` for the pure-Julia YelmoModel."""
is_mirror(yelmo) = yelmo isa Yelmo.YelmoMirror

"""Compute a lazy `BinaryOperation` and return the interior 2-D slice."""
function _compute_interior(op)
    result = Field(op)
    compute!(result)
    return interior(result, :, :, 1)
end

"""Grounded ice: f_ice * f_grnd > 0."""
_grounded(yelmo) = _compute_interior(yelmo.tpo.f_ice * yelmo.tpo.f_grnd) .> 0

"""Yelmo's sea level [m], the datum of z_bed: the sea surface at the ocean outlets of every hydrology model (their
water pressure) and the flotation reference. Yelmo's varies in space (regional sea level of the restart)."""
_z_sl(yelmo) = Array{Float64}(interior(yelmo.bnd.z_sl, :, :, 1))

"""FastHydrology (>= 3) mask codes from Yelmo's own labels, as `load_yelmox` does: grounded ice GROUNDED, every
other cell an outlet (ice-free land, the bed at or above Yelmo's sea level, LAND; floating ice and open water
OCEAN). `closed` marks grounded ice that is not solved (OTHER_BASIN: closed, no water crosses)."""
function _fh_mask(yelmo, closed = nothing)
    g = _grounded(yelmo)
    h = Array(interior(yelmo.tpo.H_ice, :, :, 1))
    b = Array(interior(yelmo.bnd.z_bed, :, :, 1))
    z_sl = _z_sl(yelmo)
    return map(CartesianIndices(g)) do I
        g[I] ? ((closed !== nothing && closed[I]) ? FastHydrology.OTHER_BASIN : FastHydrology.GROUNDED) :
               (h[I] <= 0 && b[I] >= z_sl[I]) ? FastHydrology.LAND : FastHydrology.OCEAN
    end
end

# ── Basal source terms and the hydrology -> thermodynamics exchange ──────────
# The hydrology models build their water source from the terms of the basal melt rate: geothermal heat G,
# heat conducted into the ice q_T (Yelmo's Q_ice_b) and the frictional / dissipation heat they compute
# themselves, plus water reaching the bed from above, i_eb (Yelmo's melt_int, the englacial water drained
# to the bed). In return they hand Yelmo's capacity basal boundary condition the freeze-on capacity C_frz
# and the water-side heat Q_diss (+ Q_sens), pushed into hyd%now with ytherm.cap_source = "hyd" (Mirror
# backend only; the Julia backend has no capacity rule yet).

"""Heat conducted from the bed into the ice [W/m^2] (Yelmo's Q_ice_b, mW/m^2)."""
_q_T(yelmo) = interior(yelmo.thrm.Q_ice_b, :, :, 1) .* 1e-3

"""Push the hydrology's capacity and water-side heat into Yelmo (SI units); Mirror backend only, and only
while `settings().push_exchange`."""
_push_exchange!(yelmo; kwargs...) = is_mirror(yelmo) && settings().push_exchange ?
    Yelmo.yelmo_set_hydrology_exchange!(yelmo; kwargs...) : nothing

"""Rate factor the hydrology sees [Pa^-3 s^-1]: the basal layer (Fortran Yelmo's choice, mat%now%ATT(:,:,1))
with `settings().basal_rate_factor` (default), or the depth average. N_inf scales with A^(-1/n), and the basal
layer of a warm base is far softer than the depth mean."""
_A_visc(yelmo) = perYear2perSecond.(settings().basal_rate_factor ? interior(yelmo.mat.ATT)[:, :, 1] :
                                    mean(interior(yelmo.mat.ATT), dims=3)[:, :, 1])

# Heat from below [W/m^2] for the hydrology's melt balance: the flux at the top of Yelmo's bedrock
# column (Q_rock), which is what Yelmo's own basal balance uses -- not Q_geo at depth, which differs
# while the bedrock is still warming. With Q_geo, L*mdot = G + Q_b + Q_wat - q_T is off from Yelmo's
# balance by Q_geo - Q_rock. SHAKTI_G_SOURCE=geo (settings().g_source) restores the old behaviour.
_G(yelmo) = interior(settings().g_source == "geo" ? yelmo.bnd.Q_geo : yelmo.thrm.Q_rock, :, :, 1) .* 1e-3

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

"""
    init_yelmo(build; external_neff) -> yelmo

Build a Yelmo model with the driver's `build(; external_neff)`, which returns `(p, yelmo)`, and initialise it
(same recipe every time, so runs start from the same t=0 state). `external_neff` must match whatever the
coupling built from the returned model will do: `true` for a branch that pushes hydrology-derived N_eff every
step (K24/HAB/Shakti/Aguamenti), `false` for "No coupling" (see the drivers' `mirror_nml_ismip7`).

Works for YelmoMirror and the pure-Julia YelmoModel. The N_eff bootstrap seed below applies
identically to both: `init_state!` (called at the end, for either backend) runs an internal
predictor/corrector spin-up -- including one velocity solve -- before the main time loop has
ever called `couple_step!` to push a real hydrology-derived N_eff. For "mirror", `init_state!`
also does `yelmo_sync!` first thing, pushing whatever's currently in `yelmo.dyn.N_eff` (Julia
buffer) into Fortran before that spin-up runs -- so seeding it here works the same way for both
backends, just via a different underlying push mechanism."""
function init_yelmo(build; external_neff::Bool)
    p, yelmo = build(; external_neff)
    if is_mirror(yelmo)
        rho_ice, g = p.phys.rho_ice, p.phys.g
    else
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

    Yelmo.init_state!(yelmo, 0.0; thrm_method="robin-cold")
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
