#!/usr/bin/env bash
# Download and verify the inputs of the Arabidopsis benchmark.
#
#   benchmarks/arabidopsis/fetch_data.sh DEST_DIR
#
# See benchmarks/fetch_data.sh for how files are checked and resumed.
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -ne 1 ]]; then
    echo "usage: $0 DEST_DIR" >&2
    exit 2
fi
exec "$here/../fetch_data.sh" "$here/sources.tsv" "$1"
