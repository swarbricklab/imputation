#!/usr/bin/env bash
# Impute one chromosome with Minimac4 1.0.2, its chunks side by side. Minimac
# writes a chromosome's chunks one after another on one CPU. Here each chunk of
# the whole run's own table is imputed as a region over the chunk's buffers, the
# records of its core are kept, and the cores are joined: the whole run's
# records, .info and header lines but for ##minimac4_Command and ##filedate. A
# chromosome of one chunk runs whole.
set -euo pipefail
minimac4=$1 refs=$2 haps=$3 prefix=$4 format=$5 chunk_length=$6 chr=$7 threads=$8
tmp=$(mktemp -d "$(dirname "$prefix")/.minimac-chunks.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
# Minimac with the rule's options; each call adds its own.
minimac() { "$minimac4" --refHaps "$refs" --haps "$1" --prefix "$2" --format "$format" --noPhoneHome "${@:3}"; }
# Number, LeftBuffer, LeftEnd, RightPoint, RightBuffer and target sites of each
# chunk in a Minimac log.
chunk_table() {
    awk '/CHUNKING INFORMATION/ {t = 1} /MAIN IMPUTATION ANALYSIS/ {t = 0}
        t && $1 ~ /^[0-9]+$/ && NF >= 6 {print $1, $2, $3, $4, $5, $6}' "$1"
}
# Wait while as many jobs run as may run at once.
throttle() { while [ "$(jobs -pr | wc -l)" -ge "$1" ]; do sleep 1; done; }

# The first array alone gives the whole run's chunk table, in a minute or two.
echo "Chunk table: the whole chromosome for the first array alone"
bgzip -dc "$haps" | cut -f 1-10 | bgzip -c >"$tmp/one.vcf.gz"
minimac "$tmp/one.vcf.gz" "$tmp/one" --cpus 1 --ChunkLengthMb "$chunk_length" 2>&1 | tee "$tmp/table.log"
chunk_table "$tmp/table.log" >"$tmp/chunks"
n=$(sed -n 's/^ *Chunking region into \([0-9]*\) chunk(s).*/\1/p' "$tmp/table.log")
# Rows 1 to n, each core starting one base after the one before.
if [ -z "$n" ] || ! awk -v n="$n" '$1 != NR || (NR > 1 && $3 != end + 1) {bad = 1} {end = $4} END {exit bad || NR != n}' "$tmp/chunks"; then
    echo "minimac_chunks.sh: cannot read the chunk table in the log above" >&2
    exit 1
fi
if [ "$n" = 1 ]; then
    minimac "$haps" "$prefix" --cpus "$threads" --ChunkLengthMb "$chunk_length"
    exit
fi

# Each chunk as a region over its buffers. --window 1 adds no buffer of its own
# (Minimac reads 0 as 500,000 bases), and a chunk length of 300 Mb, the largest
# Minimac takes, keeps the region one chunk.
at_once=$((n < threads ? n : threads))
cpus=$((threads / at_once))
pids=()
while read -r i left _ _ right _; do
    throttle "$at_once"
    minimac "$haps" "$tmp/chunk$i" --cpus "$cpus" --ChunkLengthMb 300 \
        --chr "$chr" --start "$left" --end "$right" --window 1 >"$tmp/chunk$i.log" 2>&1 &
    pids+=($!)
done <"$tmp/chunks"
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
while read -r i left _ _ right sites; do
    echo "Chunk $i of $n: the region $chr:$left-$right"
    cat "$tmp/chunk$i.log"
    # A region gives the whole run's chunk when it reads the same target sites.
    if [ "$(chunk_table "$tmp/chunk$i.log" | cut -d ' ' -f 6)" != "$sites" ]; then
        echo "minimac_chunks.sh: chunk $i is not one chunk of $sites target sites" >&2
        failed=1
    fi
done <"$tmp/chunks"
[ "$failed" = 0 ] || { echo "minimac_chunks.sh: a chunk failed; its log is above" >&2; exit 1; }

# Each core's records and .info rows; the first chunk also gives the header.
pids=()
while read -r i _ core_left core_right _ _; do
    throttle "$at_once"
    {
        bgzip -dc "$tmp/chunk$i.dose.vcf.gz" |
            awk -F '\t' -v head="$((i == 1))" -v l="$core_left" -v r="$core_right" \
                '/^#/ {if (head) print; next} $2 + 0 >= l && $2 + 0 <= r' |
            bgzip -@ "$cpus" -c >"$tmp/core$i.vcf.gz"
        awk -v head="$((i == 1))" -v l="$core_left" -v r="$core_right" \
            'NR == 1 {if (head) print; next} {split($1, p, ":")} p[2] + 0 >= l && p[2] + 0 <= r' \
            "$tmp/chunk$i.info" >"$tmp/core$i.info"
    } &
    pids+=($!)
done <"$tmp/chunks"
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
[ "$failed" = 0 ] || { echo "minimac_chunks.sh: a chunk's core could not be cut" >&2; exit 1; }
# BGZF files joined end to end read as one file.
for i in $(seq 1 "$n"); do cat "$tmp/core$i.vcf.gz"; done >"$prefix.dose.vcf.gz"
for i in $(seq 1 "$n"); do cat "$tmp/core$i.info"; done >"$prefix.info"
