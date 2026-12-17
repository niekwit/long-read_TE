#!/usr/bin/env bash
# Test data: LOCATE's simulated dm6 ONT alignments (tests/data/dm6.test.bam of
# https://github.com/red-t/LOCATE), made into three samples:
#   data/sampleA.bam       control: all reads, as an aligned BAM with made-up
#                          CpG 5mC/5hmC calls (MM/ML tags, add_mod_tags.py)
#   data/sampleB.fastq.gz  treated: two thirds of the reads, as FASTQ (no
#                          methylation)
#   data/sampleC.bam       treated: another two thirds of the reads, as an
#                          unaligned BAM with made-up 5mC/5hmC calls; CpGs on
#                          chr2L are less methylated than in sampleA
# The methylation calls are random, only to exercise the methylation rules.
# Needs samtools and python3. Run from the analysis directory (it writes data/).
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mkdir -p data
url=https://raw.githubusercontent.com/red-t/LOCATE/d666a3b/tests/data/dm6.test.bam
curl -fsSL -o data/dm6.test.bam "$url"
samtools view -b -F 0x900 -o data/reads.bam data/dm6.test.bam

samtools view -h data/reads.bam \
    | python3 "$here/add_mod_tags.py" --seed 1 --methylated 0.75 --hydroxy 0.05 \
    | samtools view -b -o data/sampleA.bam -

samtools fastq data/reads.bam | paste - - - - \
    | awk 'NR % 3 != 0' | tr '\t' '\n' | gzip > data/sampleB.fastq.gz

samtools view -h data/reads.bam | awk '/^@/ || ++n % 3 != 1' \
    | python3 "$here/add_mod_tags.py" --seed 2 --methylated 0.75 --hydroxy 0.05 \
        --level chr2L=0.25 --unaligned \
    | samtools view -b -o data/sampleC.bam -

rm data/dm6.test.bam data/reads.bam
ls -l data
