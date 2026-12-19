#!/usr/bin/env bash
# Optional: re-basecall the fast5 files with Dorado and 5mCG calling, so the
# workflow's methylation step can run (the guppy FASTQ on ENA has no MM/ML tags).
# Needs the fast5 files (download_reads.sh --fast5, about 9 TB on disk), an
# NVIDIA GPU, pod5 (pip install pod5) and a Dorado release that still has the
# R9.4.1 models: check with
#     dorado download --list 2>&1 | grep r9.4.1
# Dorado 1.0 and later no longer read fast5, so the reads are first converted
# to pod5.
#
#   <data>/pod5/<sample>/          converted reads (deleted with --clean)
#   <data>/bam/<sample>/<sample>.bam  unaligned BAM with MM/ML tags
#
# Then point config/samples.csv at <data>/bam/<sample> and set methylation:
# run: true (and diff: run: true) in config/config.yaml. The reads are then
# Dorado's, not the paper's guppy reads, so insertion calls can differ slightly.
#
# Usage: basecall_5mC.sh [-d DATA_DIR] [-m MODEL] [-x DEVICE] [--clean] SAMPLE ...
#   -d DIR    as given to download_reads.sh -o (default: data)
#   -m MODEL  R9.4.1 model (default: dna_r9.4.1_e8_sup@v3.3; hac is faster)
#   -x DEV    Dorado device (default: cuda:all)
#   --clean   delete the pod5 files after basecalling
set -euo pipefail

DATA=data
MODEL=dna_r9.4.1_e8_sup@v3.3
DEVICE=cuda:all
CLEAN=0
DORADO=${DORADO:-dorado}

while [[ $# -gt 0 ]]; do
    case $1 in
        -d) DATA=$2; shift 2 ;;
        -m) MODEL=$2; shift 2 ;;
        -x) DEVICE=$2; shift 2 ;;
        --clean) CLEAN=1; shift ;;
        -h|--help) sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        -*) echo "Unknown option $1" >&2; exit 1 ;;
        *) break ;;
    esac
done
[[ $# -gt 0 ]] || { echo "Give one or more samples (e.g. MEF miPSC_CTRL_1)" >&2; exit 1; }
for tool in "$DORADO" pod5 samtools; do
    command -v "$tool" >/dev/null || { echo "$tool not found" >&2; exit 1; }
done

for s in "$@"; do
    f5="$DATA/fast5/$s" p5="$DATA/pod5/$s" bam="$DATA/bam/$s/$s.bam"
    if [[ -s $bam ]]; then echo "$s: $bam exists, skipped"; continue; fi
    [[ -d $f5 ]] || { echo "$s: no $f5 (download_reads.sh --fast5)" >&2; exit 1; }
    mkdir -p "$p5" "$(dirname "$bam")" "$DATA/logs"
    if [[ ! -e $p5/.done ]]; then
        echo "$s: fast5 -> pod5"
        pod5 convert fast5 --recursive --threads 16 --force-overwrite \
            --output "$p5/" "$f5" > "$DATA/logs/$s.pod5.log" 2>&1
        touch "$p5/.done"
    fi
    echo "$s: basecalling with $MODEL + 5mCG"
    # --min-qscore 9: guppy's hac "pass" threshold, as for the reads on ENA
    "$DORADO" basecaller "$MODEL" "$p5" --recursive --device "$DEVICE" \
        --modified-bases 5mCG --min-qscore 9 \
        > "$bam.part" 2> "$DATA/logs/$s.dorado.log"
    samtools quickcheck -u "$bam.part"   # -u: unaligned, no @SQ lines
    mv "$bam.part" "$bam"
    [[ $CLEAN == 1 ]] && rm -rf "$p5"
    echo "$s: $bam ($(samtools view -c "$bam") reads)"
done
