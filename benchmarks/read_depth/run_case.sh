#!/usr/bin/env bash
# One read-depth benchmark case: sample the reads (or not), map, compute
# 1 kb window depth. Usage: run_case.sh CASE OUTDIR ASSEMBLY READS
#   CASE: sam_head15 sam_head25 paf_full paf_head15 paf_head25
#         paf_bern15 paf_bern25 paf_head15_minimap2 rasusa15
#         (cases may end in _fastU200, _fastU100 or _hqaeFast for other
#         mapping settings)
# The sam_* cases are the current dnadis path (mapper -a | samtools sort |
# mosdepth) on head-sampled reads; paf_* use chaining-only PAF and
# benchmarks/read_depth/paf_depth.py.
set -uo pipefail
case_name=$1; outroot=$2; asm=$3; reads=$4
# sbatch runs a spooled copy of this script, so the repo comes from the env.
repo=${DNADIS_REPO:?set DNADIS_REPO to the dnadis checkout}
env_bin=${DNADIS_ENV_BIN:-${CONDA_PREFIX:?set DNADIS_ENV_BIN or activate the dnadis env}/bin}
export PATH=$env_bin:$PATH PYTHONPATH=$repo
threads=${THREADS:-32}
out=$outroot/$case_name
mkdir -p "$out"
cd "$out"
fai=$asm.fai
gsize=$(awk '{s+=$2} END {print s}' "$fai")
rs="python -m dnadis.analysis.read_stream"
log() { echo "[$(date '+%F %T')] $*"; }

mapper=mm2plus
case $case_name in *_minimap2) mapper=minimap2 ;; esac
# Mapping settings: the dnadis lrhq preset unless the case names another.
mapopt="-x lr:hqae"
case $case_name in
  # lr:hqae seeds (k25 w51) with map-hifi chaining (no RMQ) and a lower
  # minimizer occurrence cap than lr:hqae's -U50,500.
  *_fastU200) mapopt="-x map-hifi -k25 -w51 -U50,200" ;;
  *_fastU100) mapopt="-x map-hifi -k25 -w51 -U50,100" ;;
  # lr:hqae alignment settings with plain DP chaining and the lower cap.
  *_hqaeFast) mapopt="-x lr:hqae --rmq=no -U50,200" ;;
esac
cov=
case $case_name in *15*) cov=15 ;; *25*) cov=25 ;; esac
target=
[[ -n $cov ]] && target=$(( cov * gsize ))

sampler=(cat)
case $case_name in
  *_head*) sampler=($rs sample --mode head --target-bases "$target" --stats sample.json) ;;
  *_bern*)
    $rs estimate "$reads" > estimate.json
    frac=$(python -c "import json,sys; e=json.load(open('estimate.json')); print(min(1.0, $target / e['total_bases']))")
    sampler=($rs sample --mode bernoulli --fraction "$frac" --stats sample.json) ;;
esac

decomp=(bgzip -@ 4 -dc "$reads")
t0=$(date +%s.%N)
case $case_name in
  rasusa15)
    log "rasusa 15x"
    /usr/bin/time -v -o time.map.txt rasusa reads --coverage 15 --genome-size "$gsize" \
      --seed 42 -o rasusa.fq "$reads" 2> rasusa.err
    ls -l rasusa.fq > rasusa.size.txt
    rm -f rasusa.fq ;;
  sam_*)
    log "map (SAM) + sort: $mapper"
    mkdir -p sort_tmp
    /usr/bin/time -v -o time.map.txt bash -c "${decomp[*]} | ${sampler[*]} | $mapper -a $mapopt -t $threads $asm - 2> map.err | samtools sort -@ 8 -m 2G -T sort_tmp/srt -o aligned.bam - 2> sort.err; s=(\${PIPESTATUS[@]}); echo \${s[*]} > pipestatus.txt; [[ \${s[0]} == 0 || \${s[0]} == 141 ]] && [[ \${s[1]} == 0 && \${s[2]} == 0 && \${s[3]} == 0 ]]"
    rc=$?; [[ $rc == 0 ]] || { log "map failed rc=$rc"; exit 1; }
    t1=$(date +%s.%N)
    /usr/bin/time -v -o time.index.txt samtools index -@ "$threads" aligned.bam
    /usr/bin/time -v -o time.depth.txt mosdepth --by 1000 -t 4 --no-per-base depth aligned.bam
    ls -l aligned.bam > bam.size.txt
    /usr/bin/time -v -o time.clips.txt python "$repo/benchmarks/read_depth/bam_clips.py" aligned.bam clips.tsv.gz > bam_stats.json
    rm -rf aligned.bam aligned.bam.bai sort_tmp ;;
  paf_*)
    log "map (PAF): $mapper"
    /usr/bin/time -v -o time.map.txt bash -c "${decomp[*]} | ${sampler[*]} | $mapper $mapopt --secondary=no -t $threads $asm - 2> map.err | python $DNADIS_REPO/benchmarks/read_depth/paf_depth.py --fai $fai --window 1000 -o depth.regions.bed.gz 2> pafdepth.err; s=(\${PIPESTATUS[@]}); echo \${s[*]} > pipestatus.txt; [[ \${s[0]} == 0 || \${s[0]} == 141 ]] && [[ \${s[1]} == 0 && \${s[2]} == 0 && \${s[3]} == 0 ]]"
    rc=$?; [[ $rc == 0 ]] || { log "map failed rc=$rc"; exit 1; } ;;
  *) echo "unknown case $case_name" >&2; exit 2 ;;
esac
t2=$(date +%s.%N)
python - "$t0" "$t2" > wall.json <<'PY'
import json, sys
print(json.dumps({"wall_s": float(sys.argv[2]) - float(sys.argv[1])}))
PY
log "done"
