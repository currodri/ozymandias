#!/bin/bash
# Test and time the NVIDIA backend. From the top folder of the repository:
#   benchmarks/glamdring_gpu.sh setup     on a login node (needs internet)
#   addqueue -s -q gpulong -n 1x2 -m 4 -t 00:20:00 --gpus 1 benchmarks/glamdring_gpu.sh
# PYTHON chooses the interpreter (3.11 or newer), VENV the environment's folder.
set -euo pipefail
[ -f pyproject.toml ] || cd "$(dirname "$0")/.."
VENV=${VENV:-$PWD/.venv-cuda}

if [ "${1:-}" = setup ]; then
    PYTHON=${PYTHON:-python3}
    "$PYTHON" -c 'import sys; sys.exit(sys.version_info < (3, 11))' ||
        { echo "$PYTHON is older than 3.11; set PYTHON=/path/to/python3.12" >&2; exit 1; }
    "$PYTHON" -m venv "$VENV"
    "$VENV/bin/pip" install -q -e ".[cuda,test]"
    echo "ready: now submit this script to a GPU queue"
    exit
fi

[ -w "${TMPDIR:-}" ] || export TMPDIR=/tmp
nvidia-smi
export OZY_CACHE_DIR=$TMPDIR/ozymandias-$$
data=$(mktemp -d)
trap 'rm -rf "$data" "$OZY_CACHE_DIR"' EXIT
"$VENV/bin/python" -c 'from ozymandias import gpu; m, why = gpu._load("cuda"); print("cuda:", why or "works")'
failed=0
"$VENV/bin/python" -m pytest -q tests/test_gpu.py -k "cuda or single" || failed=1
output=$(cd tests && "$VENV/bin/python" - "$data" <<'PY'
import sys
from pathlib import Path

import numpy as np
from synthetic import Spec, write_ramses


def refine(level, x):
    return np.linalg.norm(x - 0.5, axis=1) < 1.4 / 2 ** (level - 4)


spec = Spec(fields=["density", "pressure"], levelmin=5, levelmax=9, refine=refine)
print(write_ramses(Path(sys.argv[1]), spec)[0])
PY
)
"$VENV/bin/python" benchmarks/rays.py --gpu "$output"
exit $failed
