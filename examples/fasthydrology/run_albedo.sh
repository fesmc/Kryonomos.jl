#!/bin/bash
# Run one coupled Yelmo-hydrology simulation as a Slurm job on albedo. Submit from the Kryonomos.jl root:
#
#   FASTHYDRO_BRANCH=shakti ANT_GRID=ANT-16KM sbatch examples/fasthydrology/run_albedo.sh
#   DOMAIN=Greenland FASTHYDRO_BRANCH=k24 sbatch examples/fasthydrology/run_albedo.sh
#
# Every setting is an environment variable (sbatch passes them on): see README.md. The job log is
# kryo_<job id>.out in the submit folder; the run itself writes examples/fasthydrology/runs/<job id>/.
#SBATCH --job-name=kryo
#SBATCH --account=envi.p_forclima
#SBATCH --partition=gpu
#SBATCH --qos=12h
#SBATCH --gpus=a100:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=11:30:00
#SBATCH --output=kryo_%j.out
set -eo pipefail
K=${KRYONOMOS_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
DOMAIN=${DOMAIN:-Antarctica}
DRIVER=$K/examples/fasthydrology/${DOMAIN}_yelmo-fasthydrology.jl
[ -f "$DRIVER" ] || { echo "no driver $DRIVER: submit from the Kryonomos.jl root, or set KRYONOMOS_DIR" >&2; exit 1; }
: "${FASTHYDRO_BRANCH:?set FASTHYDRO_BRANCH: 1/none, 2/k24, 3/hab, 4/shakti or 5/aguamenti}"

export KRYO_PROJECT=${KRYO_PROJECT:-$K/examples}
export JULIA_NUM_THREADS=${JULIA_NUM_THREADS:-${SLURM_CPUS_PER_TASK:-8}}
# Shakti's head solve on the GPU when there is one (cuDSS), else on the CPU (LU)
nvidia-smi -L 2>/dev/null && export SHAKTI_SOLVER=${SHAKTI_SOLVER:-cudss} || export SHAKTI_SOLVER=${SHAKTI_SOLVER:-lu}
# the system image of sysimage/, when it has been built: package loading and setup ~30% faster
SYSIMAGE=${SYSIMAGE:-$KRYO_PROJECT/kryo_sysimage.so}
JFLAG=(); [ -f "$SYSIMAGE" ] && JFLAG=(-J "$SYSIMAGE")
JULIA=${JULIA:-$(command -v julia || echo "$HOME/.juliaup/bin/julia")}

echo "Kryonomos $(git -C "$K" rev-parse --short HEAD): $DOMAIN, branch $FASTHYDRO_BRANCH, env $KRYO_PROJECT," \
     "solver $SHAKTI_SOLVER, sysimage ${JFLAG[1]:-none}"
T0=$(date +%s)
"$JULIA" "${JFLAG[@]}" "$DRIVER"
echo "done in $(( $(date +%s) - T0 )) s"
