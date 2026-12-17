#!/usr/bin/env bash
# Per-copy mCpG profiles of one TE subfamily along its consensus, from
# methylartist composite (its --output_table), for the composite figure
# (methylartist_composite_figure.py).
#   methylartist_composite.sh OUT.tsv.gz COPIES.bed CONSENSUS.fa GENOME.fa \
#       THREADS MIN_CONSENSUS_FRACTION MIN_CALLS BAM...
# Only 5mC calls at reference CpGs are used (--mod m --motif CG): the mCpG
# fraction, where Methylartist counts a CpG called 5hmC as not methylated.
# --meanplot_cutoff 1 keeps every position of every copy in the table; the
# figure applies the cutoff for the mean. Methylartist's own figure is not kept.
# Methylartist 1.6.0 fails on a BAM without reads, so groups without reads at
# the copies are left out (their panels in the figure are empty). If no copy has
# enough calls ("no successful alignments!"), there is no full-length copy, or
# no group has reads, the table has only its header. Any other error before the
# table is written fails the job.
set -euo pipefail

out=$(realpath "$1")
bed=$(realpath "$2")
fa=$(realpath "$3")
ref=$(realpath "$4")
threads=$5
fraction=$6
mincalls=$7
shift 7
header=$'chrom\tstart\tend\tstrand\tsample\tcoord\tmeth'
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
        bams+="${bams:+,}$(realpath "$bam")"
    fi
done
if [[ -z "$bams" ]]; then
    echo "WARNING: no group has reads at the copies" >&2
    echo "$header" | gzip > "$out"
    exit 0
fi

if [[ ! -s "$bed" ]]; then
    echo "WARNING: no full-length copy (min_consensus_fraction $fraction)" >&2
    echo "$header" | gzip > "$out"
    exit 0
fi

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# methylartist writes the table to the working directory, named after its inputs
status=0
(cd "$tmp" && methylartist composite -s "$bed" -t "$fa" -r "$ref" -b "$bams" \
    --mod m --motif CG -p "$threads" -l "$fraction" --mincalls "$mincalls" \
    --meanplot_cutoff 1 --primary_only --output_table -o composite.png) \
    > "$tmp/log" 2>&1 || status=$?
cat "$tmp/log"

table=$(find "$tmp" -name '*.composite.table.tsv' | head -n 1)
# methylartist logs this line once the table is completely written
if [[ -n "$table" ]] && grep -q "wrote per-site table to" "$tmp/log"; then
    # a group without usable copies can make methylartist fail after writing
    # the table; the figure shows that group as empty
    if [[ $status -ne 0 ]]; then
        echo "WARNING: methylartist exited with $status after writing the table" >&2
    fi
    gzip -c "$table" > "$out"
    exit 0
fi
if grep -q "no successful alignments!" "$tmp/log"; then
    echo "WARNING: no copy with enough calls (min_calls $mincalls)" >&2
    echo "$header" | gzip > "$out"
    exit 0
fi
exit 1
