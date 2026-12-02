#!/bin/bash
set -euo pipefail

: "${SLURM_TMPDIR:?SLURM_TMPDIR must be set by Slurm}"

# Stop at once on a node without outbound network instead of failing every
# download. Any HTTP status counts as reachable; 000 means no connection.
# Set SKIP_NETWORK_CHECK=1 to skip it.
GES_DISC_CHECK_URL="${GES_DISC_CHECK_URL:-https://data.gesdisc.earthdata.nasa.gov/data/MERRA2/}"
if [[ "${SKIP_NETWORK_CHECK:-0}" != "1" ]]; then
    gesdisc_status="000"
    for gesdisc_attempt in 1 2 3; do
        gesdisc_status="$(curl -s -o /dev/null -w '%{http_code}' \
            --connect-timeout 10 --max-time 30 "$GES_DISC_CHECK_URL" 2>/dev/null)" ||
            true
        if [[ "$gesdisc_status" =~ ^[1-5][0-9][0-9]$ ]]; then
            break
        fi
        gesdisc_status="000"
        if [[ "$gesdisc_attempt" -lt 3 ]]; then
            sleep 20
        fi
    done
    if [[ "$gesdisc_status" == "000" ]]; then
        echo "ERROR: node $(hostname) cannot reach GES DISC (${GES_DISC_CHECK_URL})." >&2
        echo "The MERRA2 build needs outbound HTTPS from the compute node." >&2
        echo "Check with: curl -sS -o /dev/null -w '%{http_code}\\n' ${GES_DISC_CHECK_URL}" >&2
        exit 1
    fi
    echo "GES DISC reachable from $(hostname) (HTTP ${gesdisc_status})"
fi

module load StdEnv/2023
module load python/3.12.4
module load scipy-stack

VENV_PATH="${SLURM_TMPDIR}/sasktran2-merra2-venv"
virtualenv --no-download --system-site-packages "$VENV_PATH"
source "${VENV_PATH}/bin/activate"

python -m pip install --no-index --upgrade pip
python -m pip install --no-index \
    "fsspec[http]" \
    h5netcdf \
    h5py \
    requests \
    xarray

python -c "import aiohttp, fsspec, h5py, h5netcdf, numpy, requests, scipy, xarray; from fsspec.implementations.http import HTTPFileSystem; HTTPFileSystem(); print('MERRA2 job environment ready')"

export PYTHON="${VENV_PATH}/bin/python"
