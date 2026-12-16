#!/usr/bin/env bash
# NanoPlot read QC of all inputs of one sample, streamed as for the alignment
# (stream_reads.sh: BAM primary records only, FASTQ as is).
#   nanoplot_reads.sh OUTDIR SAMPLE THREADS TMPDIR FILE...
# Reads with qualities go to NanoPlot as an unaligned BAM on stdin, so nothing
# is written to disk. If a BAM has no base qualities (QUAL=*, checked on its
# first primary record), samtools fastq would invent them, so the reads of the
# whole sample are given to NanoPlot as FASTA instead and only read lengths are
# reported. NanoPlot reads FASTA only from a regular file (temporary, in TMPDIR),
# and crashes on a quality-free unaligned BAM.
set -euo pipefail

outdir=$1
sample=$2
threads=$3
tmpdir=$4
shift 4
stream="$(dirname "$0")/stream_reads.sh"

noqual=()
for f in "$@"; do
    if [[ "$f" == *.bam ]]; then
        # head stops samtools early; tolerate its SIGPIPE
        q=$( (samtools view -F 0x900 "$f" || true) | head -n 1 | cut -f 11)
        if [[ "$q" == "*" ]]; then
            noqual+=("$f")
        fi
    fi
done

opts=(-t "$threads" --no_static --tsv_stats --store --title "$sample"
    -o "$outdir" -p "${sample}_")

if [[ ${#noqual[@]} -eq 0 ]]; then
    bash "$stream" "$@" | samtools import -u -0 - | NanoPlot --ubam /dev/stdin "${opts[@]}"
else
    echo "WARNING: no base qualities (QUAL=*) in ${noqual[*]}" >&2
    echo "WARNING: read QC of $sample reports read lengths only" >&2
    fa=$(mktemp -p "$tmpdir" "nanoplot_${sample}.XXXXXX.fa.gz")
    trap 'rm -f "$fa"' EXIT
    bash "$stream" "$@" | samtools import -u -0 - | samtools fasta - | gzip -1 > "$fa"
    NanoPlot --fasta "$fa" "${opts[@]}"
fi
