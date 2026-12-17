#!/usr/bin/env bash
# mCpG of the reads of each group in one region, from methylartist locus.
#   methylartist_locus.sh OUT.pdf INTERVAL GENOME.fa TES.bed HIGHLIGHT GTF BAM...
# HIGHLIGHT (start-end) and GTF (tabix-indexed) may be empty strings.
# Methylartist 1.6.0 fails on a BAM without reads, so groups without reads in
# the region are left out; if no group has reads, OUT.pdf is a page that says so.
set -euo pipefail

out=$1
interval=$2
ref=$3
tes=$4
highlight=$5
gtf=$6
shift 6

# Methylartist plots the only modification in a BAM whatever --mod asks for, so
# a BAM without 5mC calls must fail rather than be plotted as mCpG.
# Searches primary alignments until the first C+m tag (the whole BAM if none).
has_5mc() {
    (set +o pipefail
    samtools view -F 0x900 "$1" | grep -m 1 -qP '\tM[Mm]:Z:[^\t]*C\+[a-z]*m')
}

bams=""
for bam in "$@"; do
    n=$(samtools view -c "$bam")
    if [[ $n -eq 0 ]]; then
        echo "WARNING: no reads in $bam, group left out" >&2
    elif ! has_5mc "$bam"; then
        echo "ERROR: no 5mC calls (MM tag C+m) in $bam" >&2
        exit 1
    else
        bams+="${bams:+,}$bam"
    fi
done

if [[ -z "$bams" ]]; then
    echo "WARNING: no group has reads in $interval" >&2
    python - "$out" "$interval" <<'EOF'
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig = plt.figure(figsize=(6, 2))
fig.text(0.5, 0.5, f"No reads in {sys.argv[2]}", ha="center", va="center")
fig.savefig(sys.argv[1])
EOF
    exit 0
fi

opts=(-n CG -m m --bed "$tes" --samplebox)
[[ -n "$highlight" ]] && opts+=(-l "$highlight")
[[ -n "$gtf" ]] && opts+=(-g "$gtf")
methylartist locus -b "$bams" -i "$interval" -r "$ref" "${opts[@]}" -o "$out"
