#!/usr/bin/env bash
# Run the Arabidopsis misjoin benchmark.
#
#   benchmarks/arabidopsis/misjoin/run_dnadis.sh DATA_DIR SISTERS_DIR MISJOIN_DIR OUT_DIR [extra dnadis args...]
#
# DATA_DIR: the main benchmark's inputs (benchmarks/arabidopsis/fetch_data.sh),
# for the reference. SISTERS_DIR: a results folder of the main benchmark
# (benchmarks/arabidopsis/run_dnadis.sh), whose assemblies are the sisters
# (TAIR10 left out: it is the reference). MISJOIN_DIR: this benchmark's
# inputs (fetch_data.sh and fetch_reads.sh here): the fragmented query and its reads.
#
# 1. dnadis assess --break on the fragmented query with its reads, sampled
#    to 40x, and the sisters (OUT_DIR/run): misjoin calls with sister and read
#    evidence, applied at the default confidence.
# 2. dnadis misjoin identify on the same results, once with the reads and no
#    sisters (OUT_DIR/reads_only) and once with the sisters and no reads
#    (OUT_DIR/sisters_only).
# 3. dnadis scaffold on the results (OUT_DIR/run/scaffold), from the broken
#    query.
#
# Extra arguments go to dnadis assess, e.g. on a SLURM cluster
#
#   sbatch -c 4 --mem 32G -t 1-0 --wrap \
#     "benchmarks/arabidopsis/misjoin/run_dnadis.sh DATA SISTERS MISJOIN OUT --cluster \
#        --partition cpuq --max-threads-dist 16 --max-mem-dist 64"
#
# Score with evaluate.py OUT_DIR MISJOIN_DIR.
set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "usage: $0 DATA_DIR SISTERS_DIR MISJOIN_DIR OUT_DIR [extra dnadis args...]" >&2
    exit 2
fi
data="$1"; sisters="$2"; misjoin="$3"; out="$4"; shift 4

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
dnadis="${DNADIS:-$here/../../../dnadis.py}"

for f in "$data/reference.fa.gz" "$sisters/dnadis_run.json" "$misjoin/col0_frag.fa" \
         "$misjoin/ERR8666127.fastq.gz"; do
    [[ -e "$f" ]] || { echo "[error] $f missing" >&2; exit 1; }
done

mkdir -p "$out"
data="$(cd "$data" && pwd)"; sisters="$(cd "$sisters" && pwd)"
misjoin="$(cd "$misjoin" && pwd)"; out="$(cd "$out" && pwd)"
query="$misjoin/col0_frag.fa"

python "$dnadis" assess \
    -r "$data/reference.fa.gz" \
    -q "$query" \
    --reads "$misjoin/ERR8666127.fastq.gz" \
    --depth-target-coverage 40 \
    -o "$out/run" \
    --synteny-mode nucleotide \
    --telomere-motif TTTAGGG \
    --rdna-ref arabidopsis \
    --skip-compleasm \
    --skip-plot \
    --break \
    --misjoin-sister-results "$sisters" \
    --misjoin-exclude-sister tair10 \
    --log-file "$out/run/dnadis.log" \
    "$@"

python "$dnadis" misjoin identify "$out/run" -a col0_frag --fasta "col0_frag=$query" \
    --no-sisters --out-dir "$out/reads_only" --work-dir "$out/reads_only/work"
python "$dnadis" misjoin identify "$out/run" -a col0_frag --fasta "col0_frag=$query" \
    --sister-results "$sisters" --exclude-sister tair10 --no-bam-discovery \
    --out-dir "$out/sisters_only"

python "$dnadis" scaffold "$out/run" --log-file "$out/run/scaffold.log"
