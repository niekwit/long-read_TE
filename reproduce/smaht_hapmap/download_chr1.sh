#!/usr/bin/env bash
# Download the reads of one or more chromosomes (default chr1) of the SMaHT
# HapMap-mixture ONT data, without downloading the whole BAM.
#
# The source is a merged, GRCh38-aligned BAM in the SMaHT open-data bucket
# (s3://smaht-open-data-public, read over HTTPS; no account needed). Reads are
# R10.4.1, basecalled with Dorado dna_r10.4.1_e8.2_400bps_sup@v4.2.0 (BCM).
#   -s 100x  SMAARMQ7YZDX.bam  323 GB   chr1 about 26 GB  (default)
#   -s 67x   SMAARANR8KTK.bam  216 GB   chr1 about 17 GB
#   -s 33x   SMAARNCLZQLF.bam  108 GB   chr1 about 9 GB
# The 100x label is in the BAM header; 67x and 33x are estimated from the file
# sizes (same three libraries, downsampled).
#
# Output, in <outdir>/bam/:
#   HapMapMix_<chroms>.bam    the primary record of every read with an
#                             alignment starting on the chromosome(s): its
#                             primary alignment, or only a supplementary one.
#                             For the latter the primary record is fetched from
#                             its own locus (SA tag), so reads that are mostly
#                             inserted TE (primary on a reference copy
#                             elsewhere, flank on chr1) are kept.
#   HapMapMix_<chroms>.done   source, read counts and date
# The workflow realigns these reads to its own GRCh38 (minimap2 -a -Y).
#
# The chromosome is read in chunks (-c Mb), each retried after a dropped
# connection; a rerun continues with the chunks that are missing.
#
# Usage: download_chr1.sh [-o OUTDIR] [-s 100x|67x|33x] [-r CHROMS] [-c MB] [-j JOBS] [-k]
#   -o DIR     output directory (default: data)
#   -s DEPTH   source BAM, see above (default: 100x)
#   -r CHROMS  comma-separated chromosomes (default: chr1)
#   -c MB      chunk size in Mb (default: 10)
#   -j JOBS    chunks downloaded in parallel (default: 2)
#   -k         keep the chunk files in <outdir>/tmp
#
# Needs samtools >= 1.12 built with HTTPS support (envs/smaht.yaml) and curl.
set -euo pipefail
export LC_ALL=C # sort, comm and join must agree on the order of read names

BUCKET=https://smaht-open-data-public.s3.amazonaws.com/smaht-production/files
declare -A SOURCES=(
    [100x]=af4410f1-0e31-4b76-8253-26086ef91c1e/SMAARMQ7YZDX.bam
    [67x]=4ce97173-fdc4-44e8-ac16-c84fc0bfa602/SMAARANR8KTK.bam
    [33x]=b6026db0-814c-40da-bf31-74b970b8d80b/SMAARNCLZQLF.bam
)
TRIES=${TRIES:-6}

OUT=data
DEPTH=100x
CHROMS=chr1
CHUNK_MB=10
JOBS=2
KEEP=0
usage() { sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit "${1:-0}"; }
while getopts "o:s:r:c:j:kh" opt; do
    case $opt in
        o) OUT=$OPTARG ;;
        s) DEPTH=$OPTARG ;;
        r) CHROMS=$OPTARG ;;
        c) CHUNK_MB=$OPTARG ;;
        j) JOBS=$OPTARG ;;
        k) KEEP=1 ;;
        h) usage 0 ;;
        *) usage 1 ;;
    esac
done
[[ -n ${SOURCES[$DEPTH]:-} ]] || { echo "-s must be 100x, 67x or 33x" >&2; exit 1; }
[[ $CHUNK_MB =~ ^[1-9][0-9]*$ ]] || { echo "-c must be a positive whole number of Mb" >&2; exit 1; }
[[ $JOBS =~ ^[1-9][0-9]*$ ]] || { echo "-j must be a positive whole number" >&2; exit 1; }
for tool in samtools curl; do
    command -v "$tool" >/dev/null || { echo "$tool not found (see envs/smaht.yaml)" >&2; exit 1; }
done

URL="$BUCKET/${SOURCES[$DEPTH]}"
NAME="HapMapMix_${CHROMS//,/_}"
mkdir -p "$OUT/bam" "$OUT/tmp/$NAME" "$OUT/logs"
OUT=$(cd "$OUT" && pwd)
TMP="$OUT/tmp/$NAME"
FINAL="$OUT/bam/$NAME.bam"
DONE="$OUT/bam/$NAME.done"
LOG="$OUT/logs/$NAME.log"
if [[ -e $DONE ]]; then
    # the output name has no depth: only reuse a download of the same source BAM
    done_src=$(awk -F'\t' '$1 == "source" {print $2}' "$DONE")
    if [[ $done_src != "$URL" ]]; then
        echo "$FINAL was downloaded from ${done_src:-an unknown source}; use another -o or remove $DONE to switch to -s $DEPTH" >&2
        exit 1
    fi
    if [[ -s $FINAL ]]; then
        echo "$FINAL: already done ($DONE)"
        exit 0
    fi
    echo "$DONE exists but $FINAL is missing; downloading again" >&2
    rm -f "$DONE"
fi
# the chunks of an earlier run must come from the same source BAM
if [[ -e $TMP/source ]] && [[ $(cat "$TMP/source") != "$URL" ]]; then
    echo "$TMP holds chunks of $(cat "$TMP/source"); remove it to switch to -s $DEPTH" >&2
    exit 1
fi
echo "$URL" > "$TMP/source"

retry() {
    # retry CMD...: run CMD up to TRIES times, waiting longer after each failure
    local i
    for ((i = 1; i <= TRIES; i++)); do
        if "$@"; then return 0; fi
        echo "attempt $i/$TRIES failed: $*" >> "$LOG"
        ((i < TRIES)) && sleep $((60 * i))
    done
    return 1
}

echo "Source: $URL ($DEPTH)" | tee -a "$LOG"
# one local copy of the index, so parallel chunk jobs do not each fetch it
if [[ ! -s $TMP/source.bam.bai ]]; then
    retry curl -fsSL -o "$TMP/source.bam.bai.part" "$URL.bai"
    mv "$TMP/source.bam.bai.part" "$TMP/source.bam.bai"
fi
retry samtools view -H "$URL" > "$TMP/header.sam"

# chunks: chrom start end (1-based, inclusive)
: > "$TMP/chunks.txt"
for chrom in ${CHROMS//,/ }; do
    len=$(awk -v c="$chrom" '$1 == "@SQ" {
            n = ""; l = ""
            for (i = 2; i <= NF; i++) {
                if ($i ~ /^SN:/) n = substr($i, 4)
                if ($i ~ /^LN:/) l = substr($i, 4)
            }
            if (n == c) print l
        }' "$TMP/header.sam")
    [[ -n $len ]] || { echo "$chrom is not in the BAM header" >&2; exit 1; }
    step=$((CHUNK_MB * 1000000))
    for ((s = 1; s <= len; s += step)); do
        e=$((s + step - 1))
        ((e > len)) && e=$len
        echo "$chrom $s $e" >> "$TMP/chunks.txt"
    done
done
echo "$(wc -l < "$TMP/chunks.txt") chunks of $CHUNK_MB Mb ($(date))" | tee -a "$LOG"

fetch_chunk() {
    # every mapped, non-secondary record that STARTS in the chunk (pos filter):
    # a record overlapping two chunks is then kept once. The file name holds
    # both ends, so a rerun with another -c never reuses a chunk of other size
    local chrom=$1 s=$2 e=$3 part="$TMP/$1_$2_$3.bam"
    [[ -e $part.done ]] && return 0
    if retry samtools view -b -F 0x104 -e "pos >= $s && pos <= $e" \
        -o "$part.tmp" -X "$URL" "$TMP/source.bam.bai" "$chrom:$s-$e" 2>> "$LOG" \
        && samtools quickcheck "$part.tmp"; then
        mv "$part.tmp" "$part"
        touch "$part.done"
        echo "$chrom:$s-$e done ($(date))" >> "$LOG"
    else
        rm -f "$part.tmp"
        echo "FAILED: $chrom:$s-$e (see $LOG); rerun to continue" | tee -a "$LOG" >&2
        return 1
    fi
}
export -f fetch_chunk retry
export URL TMP LOG TRIES

# exit status 255 stops xargs from starting new chunks after a failure
if ! xargs -P "$JOBS" -L 1 bash -c 'fetch_chunk "$@" || exit 255' _ < "$TMP/chunks.txt"; then
    echo "Stopped after a failed chunk; rerun the same command to continue." >&2
    exit 1
fi

parts=()
while read -r chrom s e; do parts+=("$TMP/${chrom}_${s}_$e.bam"); done < "$TMP/chunks.txt"
samtools cat -o "$TMP/all.bam" "${parts[@]}"

# primary records on the chromosome(s), and the reads that have only a
# supplementary alignment there
samtools view -b -F 0x904 -o "$TMP/primary.bam" "$TMP/all.bam"
samtools view -F 0x904 "$TMP/all.bam" | cut -f1 | sort -u > "$TMP/primary.names"
samtools view -f 0x800 -F 0x104 "$TMP/all.bam" \
    | awk -F'\t' '{for (i = 12; i <= NF; i++) if ($i ~ /^SA:Z:/) print $1 "\t" substr($i, 6)}' \
    | sort -k1,1 > "$TMP/supp_sa.tsv"
cut -f1 "$TMP/supp_sa.tsv" | sort -u | comm -23 - "$TMP/primary.names" > "$TMP/extra.names"
n_extra=$(wc -l < "$TMP/extra.names")
echo "$n_extra reads with only a supplementary alignment here; fetching their primary records" \
    | tee -a "$LOG"

if ((n_extra > 0)); then
    # the SA tag lists the read's other alignments as rname,pos,strand,CIGAR,mapQ,NM;
    # the primary is one of them, and pos is its start
    join -t $'\t' "$TMP/extra.names" "$TMP/supp_sa.tsv" | cut -f2 | tr ';' '\n' \
        | awk -F, 'NF >= 2 && $2 > 0 {print $1 "\t" $2 - 1 "\t" $2}' \
        | sort -k1,1 -k2,2n -u > "$TMP/extra_sa.bed"
    if ! retry samtools view -b -F 0x904 -M -L "$TMP/extra_sa.bed" -N "$TMP/extra.names" \
        -o "$TMP/extra.bam" -X "$URL" "$TMP/source.bam.bai" 2>> "$LOG"; then
        echo "FAILED to fetch the primary records of supplementary-only reads; rerun" >&2
        exit 1
    fi
    samtools cat -o "$FINAL.part" "$TMP/primary.bam" "$TMP/extra.bam"
else
    cp "$TMP/primary.bam" "$FINAL.part"
fi
samtools quickcheck "$FINAL.part"
n_primary=$(wc -l < "$TMP/primary.names")
n_total=$(samtools view -c "$FINAL.part")
n_found=$((n_total - n_primary))
if ((n_found < n_extra)); then
    echo "WARNING: found the primary record of $n_found of $n_extra supplementary-only reads" \
        | tee -a "$LOG"
fi
mv "$FINAL.part" "$FINAL"
printf 'source\t%s\ndepth\t%s\nchromosomes\t%s\nprimary_reads\t%s\nextra_reads\t%s\ndate\t%s\n' \
    "$URL" "$DEPTH" "$CHROMS" "$n_primary" "$n_found" "$(date -Iseconds)" > "$DONE"
[[ $KEEP == 1 ]] || rm -rf "$TMP"
echo "Done: $FINAL ($n_total reads, $(du -h "$FINAL" | cut -f1))" | tee -a "$LOG"
