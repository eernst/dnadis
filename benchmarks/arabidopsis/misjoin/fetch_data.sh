#!/usr/bin/env bash
# Download and verify the inputs of the Arabidopsis misjoin benchmark, and
# build the fragmented query.
#
#   benchmarks/arabidopsis/misjoin/fetch_data.sh DEST_DIR
#
# The HiFi reads are 14 GB; run it as a job (sbatch -c 1 --mem 4G -t 12:00:00).
# See benchmarks/fetch_data.sh for how files are checked and resumed.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -ne 1 ]]; then
    echo "usage: $0 DEST_DIR" >&2
    exit 2
fi
exec "$here/../../fetch_data.sh" "$here/sources.tsv" "$1"
