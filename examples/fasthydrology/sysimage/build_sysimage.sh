#!/bin/bash
# sbatch build of the system image on albedo (see build_sysimage.jl). Writes $SYSIMAGE
# (default: kryo_sysimage.so in $KRYO_PROJECT).
#SBATCH --job-name=kryo_sysimg
#SBATCH --account=envi.p_forclima
#SBATCH --partition=gpu
#SBATCH --qos=12h
#SBATCH --gpus=a100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=11:30:00
#SBATCH --output=kryo_sysimg_%j.out
nvidia-smi -L
export CODING_DIR=${CODING_DIR:-$HOME} KRYO_PROJECT=${KRYO_PROJECT:?set KRYO_PROJECT to the run environment}
export ANT_GRID=${ANT_GRID:-ANT-16KM} MIRROR_SETUP=${MIRROR_SETUP:-ismip7} JULIA_NUM_THREADS=8
# Submit from the Kryonomos.jl root (or set KRYONOMOS_DIR).
~/.juliaup/bin/julia "${KRYONOMOS_DIR:-$SLURM_SUBMIT_DIR}/examples/fasthydrology/sysimage/build_sysimage.jl"
