#!/usr/bin/env bash
# Called after LOCATE has failed. LOCATE 1.0.0 crashes when a sample has no
# high-quality candidate cluster to assemble (e.g. very low coverage or a tiny
# genome): ParallelTaskExecutor.allocate_threads divides by the number of task
# blocks, which is then 0. Only for that crash, write a LOCATE result with no
# calls (header-only TSV with LOCATE's columns, header-only VCF) and exit 0;
# for any other failure, exit 1.
#
# Usage: locate_no_clusters.sh LOG TSV VCF SAMPLE
set -euo pipefail
log=$1 tsv=$2 vcf=$3 sample=$4

if ! grep -q "LOCATE.ParallelTaskExecutor.allocate_threads" "$log" ||
    ! grep -q "^ZeroDivisionError" "$log"; then
    exit 1
fi

# Columns of LOCATE 1.0.0's result.tsv (FileIO.merge_output)
printf '%s\t' chrom start end family frequency strand genotype passed \
    query_region target_region total_support tsd_seq insertion_seq \
    upstream_seq downstream_seq | sed 's/\t$//' > "$tsv"
printf '\textra_info\n' >> "$tsv"

{
    printf '##fileformat=VCFv4.3\n##source=LOCATE\n'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n' "$sample"
} > "$vcf"

echo "WARNING (workflow): LOCATE found no high-quality candidate cluster in" \
    "$sample and stopped (ZeroDivisionError above, a LOCATE 1.0.0 bug)." \
    "Wrote an empty result: 0 calls." >> "$log"
echo "WARNING: LOCATE found no candidate insertion cluster in $sample; 0 calls" >&2
