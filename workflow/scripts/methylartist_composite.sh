#!/usr/bin/env bash
# Methylartist composite plot of one TE family: methylation along the consensus
# for each copy, and the mean per group (Gerdes et al. 2022, Fig. 4b).
#   methylartist_composite.sh OUT.pdf FAMILY COPIES.bed CONSENSUS.fa GENOME.fa \
#       THREADS MOD MIN_CONSENSUS_FRACTION MAX_ELEMENTS MIN_CALLS MEANPLOT_CUTOFF BAM...
# MEANPLOT_CUTOFF 0 = Methylartist's own (the median call count per copy).
# If the family has no copy to plot, or methylartist finds too few calls
# ("no successful alignments!"), a page saying so is written instead, so that
# one family with too little coverage does not stop the run. Any other error
# fails the job.
set -euo pipefail

out=$1
family=$2
bed=$3
fa=$4
ref=$5
threads=$6
mod=$7
fraction=$8
maxelts=$9
mincalls=${10}
cutoff=${11}
shift 11
bams=$(
    IFS=,
    echo "$*"
)

placeholder() {
    echo "WARNING: $family: $1; writing a placeholder page" >&2
    python - "$out" "$family" "$1" <<'EOF'
import sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

out, family, why = sys.argv[1:]
fig = plt.figure(figsize=(8, 3))
fig.text(0.5, 0.6, family, ha="center", fontsize=14)
fig.text(0.5, 0.4, why, ha="center", fontsize=10)
fig.savefig(out)
EOF
}

if [[ ! -s "$bed" ]]; then
    placeholder "no full-length copy (min_consensus_fraction $fraction)"
    exit 0
fi

opts=(-s "$bed" -t "$fa" -r "$ref" -b "$bams" --mod "$mod" -p "$threads"
    -l "$fraction" --maxelts "$maxelts" --mincalls "$mincalls" --primary_only)
if [[ "$cutoff" -gt 0 ]]; then
    opts+=(--meanplot_cutoff "$cutoff")
fi

log=$(mktemp)
trap 'rm -f "$log"' EXIT
if methylartist composite "${opts[@]}" -o "$out" > "$log" 2>&1; then
    cat "$log"
    exit 0
fi
cat "$log"
if grep -q "no successful alignments!" "$log"; then
    placeholder "too few methylation calls (min_calls $mincalls, meanplot_cutoff $cutoff)"
    exit 0
fi
exit 1
