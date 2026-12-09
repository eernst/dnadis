#!/usr/bin/env bash
# Download and verify the inputs of an assembly benchmark.
#
#   benchmarks/fetch_data.sh SOURCES_TSV DEST_DIR
#
# Called by each benchmark's own fetch_data.sh with its sources.tsv. Each file is downloaded to
# DEST_DIR/<file>.part (resumed if present), checked against its size and,
# where one is published, its md5, then renamed into place. A verified file
# leaves DEST_DIR/<file>.ok holding its size, md5 and mtime, so reruns skip
# it while it is unchanged and sources.tsv still gives that size and md5.
# Rows with role `derived` are built from downloaded rows by the script named
# in their url column (next to sources.tsv), run as
# `python3 -I SCRIPT DEST_DIR FILE`, once every download is verified; the
# script skips the build while its output is current.
# Writes DEST_DIR/assemblies.tsv (FOFN for dnadis --fofn) from the query and
# derived rows, and links DEST_DIR/reference.fa.gz to the reference row.
set -euo pipefail

if [[ $# -ne 2 ]]; then
    echo "usage: $0 SOURCES_TSV DEST_DIR" >&2
    exit 2
fi

sources="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
here="$(dirname "$sources")"
dest="$2"
mkdir -p "$dest"
dest="$(cd "$dest" && pwd)"

file_size() { stat -c %s "$1" 2>/dev/null || stat -f %z "$1"; }
file_mtime() { stat -c %Y "$1" 2>/dev/null || stat -f %m "$1"; }
file_md5() {
    if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1
    else md5 -q "$1"; fi
}

fetch() {
    local file="$1" url="$2" md5="$3" size="$4"
    local out="$dest/$file" ok="$dest/$file.ok"
    # Verified earlier against this size and md5, and untouched since (same
    # size and mtime); otherwise check it again.
    if [[ -s "$out" && -s "$ok" ]]; then
        local ok_size ok_md5 ok_mtime
        IFS=$'\t' read -r ok_size ok_md5 ok_mtime < "$ok" || true
        if [[ "$ok_size" == "$size" && ( "$md5" == "-" || "$ok_md5" == "$md5" ) \
              && "$ok_size" == "$(file_size "$out")" && "$ok_mtime" == "$(file_mtime "$out")" ]]; then
            echo "[done] $file (verified earlier)"
            return 0
        fi
    fi
    rm -f "$ok"
    if [[ -s "$out" ]]; then
        mv "$out" "$out.part"   # unverified: check (and resume) it below
    fi
    local got
    got="$(file_size "$out.part" 2>/dev/null || echo 0)"
    if [[ "$got" -lt "$size" ]]; then
        echo "[info] downloading $file"
        # fetch runs as an `if` condition, where set -e does not apply.
        if ! curl -fL --retry 5 --retry-delay 10 -C - -o "$out.part" "$url"; then
            echo "[error] $file: download interrupted; rerun to resume it" >&2
            return 1
        fi
    fi
    got="$(file_size "$out.part")"
    if [[ "$got" != "$size" ]]; then
        echo "[error] $file: $got bytes, expected $size; delete $out.part and rerun" >&2
        return 1
    fi
    local sum
    sum="$(file_md5 "$out.part")"
    if [[ "$md5" != "-" && "$sum" != "$md5" ]]; then
        echo "[error] $file: md5 $sum, expected $md5; delete $out.part and rerun" >&2
        return 1
    fi
    mv "$out.part" "$out"
    printf '%s\t%s\t%s\n' "$size" "$sum" "$(file_mtime "$out")" > "$ok"
    echo "[done] $file ($size bytes, md5 $sum)"
}

fofn="$dest/assemblies.tsv.part"
printf 'path\tname\n' > "$fofn"
failed=0
derived=()
while IFS=$'\t' read -r name role file url md5 size _desc || [[ -n "${name:-}" ]]; do
    [[ -z "$name" || "$name" == \#* || "$name" == "name" ]] && continue
    if [[ "$role" == "derived" ]]; then
        derived+=("$name"$'\t'"$file"$'\t'"$url")
        continue
    fi
    if ! fetch "$file" "$url" "$md5" "$size"; then
        failed=1
        continue
    fi
    case "$role" in
        reference) ln -sfn "$file" "$dest/reference.fa.gz" ;;
        query) printf '%s\t%s\n' "$dest/$file" "$name" >> "$fofn" ;;
    esac
done < "$sources"

if [[ "$failed" -ne 0 ]]; then
    rm -f "$fofn"
    echo "[error] some downloads failed; rerun to resume" >&2
    exit 1
fi
for row in ${derived[@]+"${derived[@]}"}; do
    IFS=$'\t' read -r name file builder <<< "$row"
    if ! python3 -I "$here/$builder" "$dest" "$file"; then
        rm -f "$fofn"
        echo "[error] $file: $builder failed" >&2
        exit 1
    fi
    printf '%s\t%s\n' "$dest/$file" "$name" >> "$fofn"
done
mv "$fofn" "$dest/assemblies.tsv"
[[ -e "$dest/reference.fa.gz" ]] && echo "[done] reference: $dest/reference.fa.gz"
echo "[done] queries:   $dest/assemblies.tsv"
