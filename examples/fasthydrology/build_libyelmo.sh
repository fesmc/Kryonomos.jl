#!/bin/bash
# Build Yelmo's Fortran library for YelmoMirror (libyelmo_c_api.so) and record the commits it was built
# from. The drivers compare that record with the checkout before every run (check_yelmo_build), so a
# library that no longer matches its source is caught instead of silently used.
#
#   examples/fasthydrology/build_libyelmo.sh            # Yelmo.jl next to Kryonomos.jl
#   YELMO_DIR=/path/to/Yelmo.jl examples/fasthydrology/build_libyelmo.sh
#
# Configure Yelmo's Fortran build for the machine first (Yelmo.jl README). The library must be
# position independent: if the objects were built without pic=1, run `make clean` in Yelmo.jl/yelmo first.
set -euo pipefail
YELMO_DIR=${YELMO_DIR:-${CODING_DIR:-$(cd "$(dirname "$0")/../../.." && pwd)}/Yelmo.jl}
cd "$YELMO_DIR/yelmo"
make yelmo-c pic=1 "$@"
lib=libyelmo/include/libyelmo_c_api.so
{
    echo "yelmo $(git rev-parse HEAD)"
    for d in */; do
        d=${d%/}
        if [ -e "$d/.git" ]; then echo "$d $(git -C "$d" rev-parse HEAD)"; fi
    done
    echo "built $(date -Iseconds)"
} > "$lib.githash"
echo "built $YELMO_DIR/yelmo/$lib"; cat "$lib.githash"
