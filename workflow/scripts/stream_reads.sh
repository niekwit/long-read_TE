#!/usr/bin/env bash
# Write the reads of all given files to stdout as FASTQ.
#   BAM   -> samtools fastq, primary records only (-F 0x900), with the MM/ML/MN
#            modified-base tags in the read comment (for minimap2 -y)
#   FASTQ -> as is (gzipped or not)
# --require-mm: fail if the first BAM has no read with MM tags (the search stops
#                at the first tagged read).
set -euo pipefail

require_mm=0
if [[ "${1:-}" == "--require-mm" ]]; then
    require_mm=1
    shift
fi

checked=0
for f in "$@"; do
    case "$f" in
        *.bam)
            if [[ $require_mm -eq 1 && $checked -eq 0 ]]; then
                # grep -q stops at the first tagged read; tolerate the SIGPIPE
                # that samtools then gets
                if ! (samtools view "$f" || true) | grep -qE $'\t(MM|Mm):Z:'; then
                    echo "ERROR: $f has no MM/ML modified-base tags." >&2
                    echo "Basecall with a modified-base model, or set methylation: run: false." >&2
                    exit 1
                fi
                checked=1
            fi
            samtools fastq -F 0x900 -T MM,ML,MN,Mm,Ml "$f"
            ;;
        *)
            gzip -cdf "$f"
            ;;
    esac
done
