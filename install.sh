#!/bin/bash
# Create the software environments inside the package (envs/asm, envs/busco and envs/oatk).
# usage: bash install.sh        (needs conda or mamba on PATH, or CONDA=/path/to/conda)
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
CONDA=${CONDA:-$(command -v mamba || command -v conda || true)}
[ -n "$CONDA" ] || { echo "conda or mamba not found; set CONDA=/path/to/conda" >&2; exit 1; }
# the older conda solver can need more than 12 GB of memory for BUSCO
export CONDA_SOLVER=libmamba
for e in asm busco oatk; do
    if [ -s envs/$e/.complete ] && [ "$(cat envs/$e/.complete)" != "$PWD/envs/$e" ]; then
        echo "envs/$e was installed in $(cat envs/$e/.complete); delete it and rerun" >&2; exit 1
    fi
    if [ -e envs/$e/.complete ]; then echo "envs/$e is already installed"; continue; fi
    [ ! -e envs/$e ] || { echo "envs/$e is incomplete; delete it and rerun" >&2; exit 1; }
    "$CONDA" env create -y -p "$PWD/envs/$e" -f envs/$e.yml
    echo "$PWD/envs/$e" > envs/$e/.complete     # to notice a later move
done
echo "installed. Next: bin/beetasm setup"
