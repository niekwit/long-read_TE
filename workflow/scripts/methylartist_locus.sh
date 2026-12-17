#!/usr/bin/env bash
# mCpG of the reads of each group in one region, from methylartist locus.
#   methylartist_locus.sh OUT.pdf INTERVAL GENOME.fa TES.bed HIGHLIGHT GTF BAM...
# HIGHLIGHT (start-end) and GTF (tabix-indexed) may be empty strings.
# Methylartist 1.6.0 fails on a BAM without (tagged) reads, so groups without
# reads with MM tags in the region are left out. If no group is left, or
# Methylartist finds too few CpG calls ("insufficient coverage for plot"),
# OUT.pdf is a page that says so.
set -euo pipefail

out=$1
interval=$2
ref=$3
tes=$4
highlight=$5
gtf=$6
shift 6

placeholder() {
    python - "$out" "$1" <<'EOF'
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig = plt.figure(figsize=(6, 2))
fig.text(0.5, 0.5, sys.argv[2], ha="center", va="center")
fig.savefig(sys.argv[1])
EOF
}

# Methylartist takes the modifications from the first record with an MM tag (of
# all records) and uses the only one there is, whatever --mod asks for. A group
# is used only if that record has a 5mC (C+m) entry, so that another
# modification is never plotted as mCpG.
# cat reads on after the first match, so samtools is never cut off and a read
# failure fails the job (pipefail) instead of looking like a BAM without tags.
first_mm() {
    samtools view "$1" | { grep -m 1 -oP '\tM[Mm]:Z:\K[^\t]*' || true; cat > /dev/null; }
}

bams=""
for bam in "$@"; do
    n=$(samtools view -c "$bam")
    if [[ $n -eq 0 ]]; then
        echo "WARNING: no reads in $bam, group left out" >&2
        continue
    fi
    mm=$(first_mm "$bam")
    if [[ -z "$mm" ]]; then
        echo "WARNING: no read with MM tags in $bam, group left out" >&2
        continue
    fi
    if ! grep -qP '(^|;)C\+[a-z]*m' <<< "$mm"; then
        mods=$(grep -oP '(^|;)\K[A-Z][+-][^,;]+' <<< "$mm" | paste -sd ' ')
        echo "ERROR: the first read with MM tags in $bam has no 5mC (C+m) entry" \
            "(only: $mods); Methylartist would plot that modification instead" >&2
        exit 1
    fi
    bams+="${bams:+,}$bam"
done

if [[ -z "$bams" ]]; then
    echo "WARNING: no group has reads in $interval" >&2
    placeholder "No reads in $interval"
    exit 0
fi

opts=(-n CG -m m --bed "$tes" --samplebox)
[[ -n "$highlight" ]] && opts+=(-l "$highlight")
[[ -n "$gtf" ]] && opts+=(-g "$gtf")
log=$(mktemp)
trap 'rm -f "$log"' EXIT
status=0
methylartist locus -b "$bams" -i "$interval" -r "$ref" "${opts[@]}" -o "$out" \
    > "$log" 2>&1 || status=$?
cat "$log"
if [[ $status -ne 0 ]]; then
    if grep -q "insufficient coverage for plot" "$log"; then
        echo "WARNING: too few CpG calls in $interval for a plot" >&2
        placeholder "Too few CpG calls in $interval"
        exit 0
    fi
    exit "$status"
fi
