#!/usr/bin/env bash
# Test data: LOCATE's simulated dm6 ONT alignments (tests/data/dm6.test.bam of
# https://github.com/red-t/LOCATE), made into two samples:
#   data/sampleA.bam       all reads, given to the workflow as a BAM
#   data/sampleB.fastq.gz  two thirds of the reads, given as FASTQ
# Needs samtools. Run from the analysis directory (it writes data/).
set -euo pipefail
mkdir -p data
url=https://raw.githubusercontent.com/red-t/LOCATE/d666a3b/tests/data/dm6.test.bam
curl -fsSL -o data/dm6.test.bam "$url"
samtools view -b -F 0x900 -o data/sampleA.bam data/dm6.test.bam
samtools fastq -F 0x900 data/sampleA.bam | paste - - - - \
    | awk 'NR % 3 != 0' | tr '\t' '\n' | gzip > data/sampleB.fastq.gz
rm data/dm6.test.bam
ls -l data
