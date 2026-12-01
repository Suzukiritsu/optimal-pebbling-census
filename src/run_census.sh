#!/bin/sh
# usage: run_census.sh INPUT.g6 OUTDIR PARTS PART   (resumable: skips graphs already in OUTDIR/part_PART.tsv)
in=$1; out=$2; P=$3; p=$4
mkdir -p "$out"; f="$out/part_$p.tsv"; touch "$f"
cut -f1 "$f" > "$f.done"
awk -v P="$P" -v p="$p" 'NR % P == p' "$in" | grep -v -x -F -f "$f.done" | "$(dirname "$0")/../build/pebsearch" >> "$f"
rm -f "$f.done"
