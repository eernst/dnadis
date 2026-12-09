#!/usr/bin/env bash
# Run dnadis on the Arabidopsis benchmark inputs fetched by fetch_data.sh.
#
#   benchmarks/arabidopsis/run_dnadis.sh DATA_DIR OUT_DIR [extra dnadis args...]
#
# Nucleotide mode, all queries in one multi-assembly run against TAIR10.
# Each query is a ~130 Mb whole-genome alignment; on a SLURM cluster add
# --cluster to submit each phase as its own job, e.g.
#
#   sbatch -c 4 --mem 32G -t 12:00:00 --wrap \
#     "benchmarks/arabidopsis/run_dnadis.sh DATA OUT --cluster --partition cpuq \
#        --max-threads-dist 16 --max-mem-dist 64"
#
# The rDNA consensus stays on: it reclassifies contigs that are mostly 45S
# rDNA as `rDNA`, which the inventory scores. Skipped, since evaluate.py does
# not score them: compleasm and the HTML report (set DNADIS_BENCH_PLOT=1 to
# keep the report).
set -euo pipefail

if [[ $# -lt 2 ]]; then
    echo "usage: $0 DATA_DIR OUT_DIR [extra dnadis args...]" >&2
    exit 2
fi
data="$1"; out="$2"; shift 2

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
dnadis="${DNADIS:-$here/../../dnadis.py}"

for f in "$data/reference.fa.gz" "$data/assemblies.tsv"; do
    [[ -e "$f" ]] || { echo "[error] $f missing; run fetch_data.sh $data first" >&2; exit 1; }
done

plot=(--skip-plot)
[[ "${DNADIS_BENCH_PLOT:-0}" == "1" ]] && plot=()

mkdir -p "$out"
exec python "$dnadis" \
    -r "$data/reference.fa.gz" \
    --fofn "$data/assemblies.tsv" \
    -o "$out" \
    --synteny-mode nucleotide \
    --telomere-motif TTTAGGG \
    --rdna-ref arabidopsis \
    --skip-compleasm \
    ${plot[@]+"${plot[@]}"} \
    --log-file "$out/dnadis.log" \
    "$@"
