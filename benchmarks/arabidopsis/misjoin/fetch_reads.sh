#!/usr/bin/env bash
# Fetch the HiFi reads of the Arabidopsis misjoin benchmark (ERR8666127,
# 14 GB gzipped FASTQ) into DEST_DIR/ERR8666127.fastq.gz.
#
#   benchmarks/arabidopsis/misjoin/fetch_reads.sh DEST_DIR [ena|sra]
#
# ena (default): ENA's gzipped FASTQ, through benchmarks/fetch_data.sh
#   (reads.tsv: size and md5 checked, an interrupted download resumed). ENA's
#   FTP can serve it at about 1 MB/s.
# sra: the SRA file from its AWS mirror (12.7 GB, often 20x faster),
#   checked with vdb-validate, converted with fasterq-dump and compressed
#   with pigz (sra-tools and pigz on PATH), and checked for ENA's read count.
#   The result holds the same reads as ENA's file but not its bytes, so it
#   gets its own record (ERR8666127.fastq.gz.sra) instead of fetch_data.sh's
#   .ok, and the ena route leaves a file with that record alone.
#
# Either route takes hours; run it as a job, e.g.
#   sbatch -c 8 --mem 16G -t 12:00:00 --wrap "benchmarks/arabidopsis/misjoin/fetch_reads.sh DEST sra"
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "usage: $0 DEST_DIR [ena|sra]" >&2
    exit 2
fi
dest="$1"; route="${2:-ena}"
run=ERR8666127
reads="$dest/$run.fastq.gz"
sra_record="$reads.sra"
SRA_URL="https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"
SRA_BYTES=12658651441
N_READS=982810          # ENA's read count

file_size() { stat -c %s "$1" 2>/dev/null || stat -f %z "$1"; }
file_mtime() { stat -c %Y "$1" 2>/dev/null || stat -f %m "$1"; }

# A file built by the sra route, untouched since (same size and mtime).
sra_built() {
    [[ -s "$reads" && -s "$sra_record" ]] || return 1
    local size mtime
    IFS=$'\t' read -r size mtime < "$sra_record" || true
    [[ "$size" == "$(file_size "$reads")" && "$mtime" == "$(file_mtime "$reads")" ]]
}

mkdir -p "$dest"
if sra_built; then
    echo "[done] $run.fastq.gz (built from SRA earlier)"
    exit 0
fi

case "$route" in
ena)
    if [[ -s "$reads" && ! -s "$reads.ok" ]]; then
        # fetch_data.sh would take it for a partial download and resume it.
        echo "[error] $reads is not ENA's verified file (no $run.fastq.gz.ok);" \
             "move it away, or remove it to download it again" >&2
        exit 1
    fi
    # fetch_data.sh writes DEST_DIR/assemblies.tsv (no queries here): keep
    # the one fetch_data.sh wrote for the query.
    keep="$dest/assemblies.tsv"
    [[ -e "$keep" ]] && cp -p "$keep" "$keep.keep"
    status=0
    "$here/../../fetch_data.sh" "$here/reads.tsv" "$dest" || status=$?
    if [[ -e "$keep.keep" ]]; then mv "$keep.keep" "$keep"; else rm -f "$keep"; fi
    exit "$status"
    ;;
sra)
    for tool in curl vdb-validate fasterq-dump pigz; do
        command -v "$tool" >/dev/null || { echo "[error] $tool not on PATH" >&2; exit 1; }
    done
    if [[ -s "$reads" ]]; then
        echo "[error] $reads exists without an SRA record; move it away, or remove it" \
             "to build it from SRA" >&2
        exit 1
    fi
    sra="$dest/$run.sra"
    if [[ ! -s "$sra" ]]; then
        echo "[info] downloading $run.sra"
        curl -fL --retry 5 --retry-delay 10 -C - -o "$sra.part" "$SRA_URL"
        got="$(file_size "$sra.part")"
        if [[ "$got" != "$SRA_BYTES" ]]; then
            echo "[error] $run.sra: $got bytes, expected $SRA_BYTES; delete $sra.part and rerun" >&2
            exit 1
        fi
        mv "$sra.part" "$sra"
    fi
    vdb-validate "$sra"
    tmp="$dest/$run.fasterq_tmp"
    mkdir -p "$tmp"
    fasterq-dump --threads 8 -t "$tmp" -O "$tmp" "$sra"
    pigz -p 8 -c "$tmp/$run.fastq" > "$reads.part"
    rm -rf "$tmp"
    n=$(( $(pigz -dc "$reads.part" | wc -l) / 4 ))
    if [[ "$n" -ne "$N_READS" ]]; then
        echo "[error] $run: $n reads, expected $N_READS" >&2
        exit 1
    fi
    mv "$reads.part" "$reads"
    rm -f "$reads.ok" "$sra"
    printf '%s\t%s\n' "$(file_size "$reads")" "$(file_mtime "$reads")" > "$sra_record"
    echo "[done] $run.fastq.gz ($n reads, from SRA)"
    ;;
*)
    echo "usage: $0 DEST_DIR [ena|sra]" >&2
    exit 2
    ;;
esac
