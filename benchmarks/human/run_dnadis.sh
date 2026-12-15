#!/usr/bin/env bash
# Run dnadis assess on the human-assembly benchmark inputs fetched by fetch_data.sh.
#
#   benchmarks/human/run_dnadis.sh DATA_DIR OUT_DIR [extra dnadis args...]
#
# Nucleotide mode, all queries in one multi-assembly run against
# T2T-CHM13v2.0. Each query is a 3-6 Gb whole-genome alignment, so run this
# on a compute node (e.g. inside an sbatch job) and, on a SLURM cluster,
# add --cluster to submit each phase as its own job, e.g.
#
#   sbatch -c 4 --mem 128G -t 2-0 --wrap \
#     "benchmarks/human/run_dnadis.sh DATA OUT --cluster --partition cpuq \
#        --max-threads-dist 32 --max-mem-dist 128"
#
# The coordinator itself holds query sequences for the phases it runs
# in-process (several assemblies at once in multi-assembly mode), hence the
# 128 GB.
#
# Skipped, since evaluate.py does not score them: compleasm, rDNA consensus
# and the HTML report (set DNADIS_BENCH_PLOT=1 to keep the report).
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
exec python "$dnadis" assess \
    -r "$data/reference.fa.gz" \
    --fofn "$data/assemblies.tsv" \
    -o "$out" \
    --synteny-mode nucleotide \
    --telomere-motif TTAGGG \
    --rdna-ref human \
    --skip-compleasm \
    --skip-rdna-consensus \
    ${plot[@]+"${plot[@]}"} \
    --log-file "$out/dnadis.log" \
    "$@"
