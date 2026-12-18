# Builds a Julia system image with the heavy third-party packages of the coupled YelmoMirror runs (Oceananigans,
# CairoMakie, NetCDF, ...), so a run skips loading and much of the first-call compilation of them.
#
# Measured (albedo A100, AIS-16 YelmoMirror + Shakti, 5 days, warm caches, 2026-12-18): 123 s without the image, 86 s with
# it (package loading 22 -> 13 s, setup 86 -> 58 s), identical results. The build takes ~20 min and the image is ~1.3 GB.
# The first run with a new image recompiles the packages outside it once (~4 min). It does not help the recompilation
# after an edit to our own packages, which is the same with or without the image.
#
# Our own packages (Kryonomos' drivers, Shakti, FastHydrology, Yelmo) are left out on purpose: a package in the image
# is the image's copy, so an edit to it would silently not take effect. They load from their precompile caches as usual.
#
# Rebuild whenever the environment's Manifest changes (a package update), or Julia is updated: the image pins the
# versions it was built with.
#
# Usage (on a GPU node: the workload runs a short coupled Shakti run on the GPU; see build_sysimage.sh):
#   KRYO_PROJECT=<env> SYSIMAGE=<out.so> julia build_sysimage.jl
# then run with
#   julia -J <out.so> --project=<env> <driver>.jl
import Pkg

const ENV_DIR  = abspath(ENV["KRYO_PROJECT"])
const OUT      = abspath(get(ENV, "SYSIMAGE", joinpath(ENV_DIR, "kryo_sysimage.so")))
const WORKLOAD = joinpath(@__DIR__, "workload.jl")

# Third-party packages of Shakti, FastHydrology and Yelmo worth baking in; those not in the environment are skipped.
# Not CUDA, CUDSS, KernelAbstractions or ParallelStencil: with them the image does not build (Julia 1.13, PackageCompiler
# 2.4.5, CUDA 5.11: "invalid instruction mnemonic 'exit'", CUDA's GPU intrinsics compiled for the CPU). They load from
# their package images as usual.
const CANDIDATES = ["Oceananigans", "CairoMakie",
                    "NCDatasets", "NetCDF", "HDF5", "JLD2", "MAT", "CSV", "FileIO", "AlgebraicMultigrid", "Krylov",
                    "KrylovPreconditioners", "KLU", "Metis", "LoopVectorization", "FFTW", "ImageFiltering",
                    "OffsetArrays", "SpecialFunctions", "FastGaussQuadrature", "DocStringExtensions"]

# Build in a copy of the environment, with the candidates made direct dependencies at the versions the Manifest
# already has (PackageCompiler bakes in only direct dependencies) and PackageCompiler added: the environment itself
# is not touched, and a run with it then loads these packages from the image.
build = mktempdir()
for f in ("Project.toml", "Manifest.toml", "LocalPreferences.toml")
    isfile(joinpath(ENV_DIR, f)) && cp(joinpath(ENV_DIR, f), joinpath(build, f))
end
Pkg.activate(build)
have = Set(p.name for p in values(Pkg.dependencies()))
pkgs = filter(in(have), haskey(ENV, "SYSIMAGE_PKGS") ? split(ENV["SYSIMAGE_PKGS"]) : CANDIDATES) # SYSIMAGE_PKGS: a subset, to find a package that breaks the build
@info "Baking into the image" pkgs
Pkg.add(pkgs; preserve = Pkg.PRESERVE_ALL)
Pkg.add("PackageCompiler"; preserve = Pkg.PRESERVE_ALL)

using PackageCompiler
t = @elapsed create_sysimage(Symbol.(pkgs); sysimage_path = OUT, project = build,
                             (get(ENV, "SYSIMAGE_WORKLOAD", "1") == "1" ? (; precompile_execution_file = WORKLOAD) : (;))...)
@info "Sysimage written" OUT minutes = round(t / 60; digits = 1) size_MB = round(filesize(OUT) / 2^20)
