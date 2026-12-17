#!/usr/bin/env bash
# Decompression and sampling costs alone (no mapping). Usage: io_costs.sh OUTDIR READS GENOME_BP
set -uo pipefail
out=$1; reads=$2; gsize=$3
repo=${DNADIS_REPO:?set DNADIS_REPO to the dnadis checkout}
env_bin=${DNADIS_ENV_BIN:-${CONDA_PREFIX:?set DNADIS_ENV_BIN or activate the dnadis env}/bin}
export PATH=$env_bin:$PATH PYTHONPATH=$repo
mkdir -p "$out"; cd "$out"
rs="python -m dnadis.analysis.read_stream"
t15=$((15 * gsize))
run() { local n=$1; shift; /usr/bin/time -v -o "time.$n.txt" bash -c "$*"; echo "$n rc=$?"; }
$rs estimate "$reads" > estimate.json
frac=$(python -c "import json; print($t15 / json.load(open('estimate.json'))['total_bases'])")
run bgzip4_full    "bgzip -@ 4 -dc $reads | wc -c > bytes.bgzip4_full"
run bgzip8_full    "bgzip -@ 8 -dc $reads > /dev/null"
run gzip1_full     "gzip -dc $reads > /dev/null"
run bgzip4_head15  "bgzip -@ 4 -dc $reads | $rs sample --mode head --target-bases $t15 --stats s.head15.json > /dev/null"
run bgzip4_bern15  "bgzip -@ 4 -dc $reads | $rs sample --mode bernoulli --fraction $frac --stats s.bern15.json > /dev/null"
