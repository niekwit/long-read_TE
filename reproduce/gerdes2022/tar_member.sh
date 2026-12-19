#!/usr/bin/env bash
# Called by download_reads.sh through tar --to-command, once per archive member,
# with the member on stdin and its path in TAR_FILENAME. Reads PART, F5DIR,
# FAST5, FAIL, LIST and (head mode) STOP from the environment.
#
# This is a separate script, not an exported bash function: GNU tar runs
# --to-command through /bin/sh, and a /bin/sh that is dash (Debian, Ubuntu)
# drops exported bash functions from the environment.
#
# Always reads stdin to the end, so tar never sees a broken pipe.
set -uo pipefail

# file names of the archive (with size), for checking an unexpected layout
[[ -n ${LIST:-} ]] && printf '%s\t%s\n' "${TAR_SIZE:-}" "$TAR_FILENAME" >> "$LIST"

# head mode: the first fast5 file after fastq_pass reads were written ends the
# download (download_reads.sh watches for $STOP)
if [[ -n ${STOP:-} && $TAR_FILENAME == *.fast5 && ! -e $STOP && -s $PART ]]; then
    echo "fast5 after fastq: $TAR_FILENAME" > "$STOP"
fi

case $TAR_FILENAME in
    */fastq_pass/*.fastq | */fastq_pass/*.fq)
        pigz -p 4 -c >> "$PART" ;;
    */fastq_pass/*.fastq.gz | */fastq_pass/*.fq.gz)
        cat >> "$PART" ;;
    */fastq_fail/*.fastq | */fastq_fail/*.fq)
        if [[ $FAIL == 1 ]]; then pigz -p 4 -c >> "$PART"; else cat > /dev/null; fi ;;
    */fastq_fail/*.fastq.gz | */fastq_fail/*.fq.gz)
        if [[ $FAIL == 1 ]]; then cat >> "$PART"; else cat > /dev/null; fi ;;
    */fast5_pass/*.fast5)
        if [[ $FAST5 == 1 ]]; then
            rel=${TAR_FILENAME#*/fast5_pass/}
            mkdir -p "$F5DIR/$(dirname "$rel")"
            cat > "$F5DIR/$rel"
        else
            cat > /dev/null
        fi ;;
    *.fastq.gz | *.fq.gz | *.fastq | *.fq)
        # the later submission (ERR995... runs): one merged <sample>.fastq.gz at
        # the top of the tarball instead of fastq_pass/
        if [[ ${TAR_FILENAME#./} == */* ]]; then
            cat > /dev/null
        elif [[ $TAR_FILENAME == *gz ]]; then
            cat >> "$PART"
        else
            pigz -p 4 -c >> "$PART"
        fi ;;
    *) cat > /dev/null ;;
esac
