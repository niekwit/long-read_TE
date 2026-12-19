#!/usr/bin/env bash
# Download the ONT reads of Gerdes et al. 2022 (ENA PRJEB20569).
#
# ENA holds these runs only as the submitters' tarballs (0.5-1.1 TB each, 9.85 TB
# for the 13 mouse runs), not as FASTQ. Each tarball holds the guppy 5.0.13
# output of one PromethION flow cell: fastq_pass/ and (presumably) the fast5
# files. This script keeps only what the workflow needs:
#
#   <outdir>/fastq/<sample>.fastq.gz       all fastq_pass reads of the run
#   <outdir>/fast5/<sample>/...            only with --fast5 (for re-basecalling
#                                          with methylation; see basecall_5mC.sh)
#   <outdir>/fastq/<sample>.done           written once the md5 has been checked
#
# Samples with a .done file are skipped, so the script can simply be rerun after
# a failure. A sample done without --fast5 (or --fail) is downloaded again when
# the option is given later. The first failed sample stops the script: no new downloads are
# started (those already running finish), so a blocked or throttled server does
# not get a burst of failing requests for the remaining samples. The md5 of
# every complete tarball is checked against ENA's. EBI sometimes serves wrong
# bytes inside a transfer, so in disk and head mode a tarball with the wrong
# md5 is repaired with repair_tarball.sh (chunk-wise re-fetch and comparison)
# and the reads are then extracted again; if the repair fails, the tarball is
# kept and a rerun continues the repair. In stream mode a wrong md5 deletes the
# sample's output and fails the sample.
#
# Modes:
#   stream (default)  curl | tar: nothing but the kept files touches the disk,
#                     but a broken connection means restarting that run.
#   disk              download the tarball to --tmp first, resuming after every
#                     dropped connection (5 minutes apart; gives up after 2 h
#                     without any progress), check the md5, extract, then
#                     delete it. Needs up to 1.1 TB free per concurrent job.
#   head              like disk, but extract while downloading and stop the
#                     download at the first fast5 file after the fastq_pass
#                     reads. In these tarballs fastq_pass/ comes first (about
#                     the first 10%), so this skips most of the transfer.
#                     The tarball's md5 cannot be checked then (TLS and tar
#                     still catch transfer errors and truncated files); .done
#                     records "md5 not checked". It assumes that no fastq_pass
#                     file follows the fast5 files. If a tarball has no fast5
#                     after the reads, or extraction fails, it is downloaded in
#                     full and md5-checked (and repaired if needed).
#                     Not with --fast5 or --fail.
#
# Usage: download_reads.sh [options] [SAMPLE ...]   (default: all of runs.tsv)
#   -o DIR    output directory (default: data)
#   -j N      runs downloaded at the same time (default: 2)
#   -m MODE   stream, disk or head (default: stream)
#   -t DIR    tarball directory for -m disk/head (default: <outdir>/tmp)
#   --fast5   also keep fast5_pass files
#   --fail    also keep fastq_fail reads (the paper's analysis used pass reads)
#   -n        dry run: list what would be downloaded
#
# Needs: bash, curl, GNU tar, GNU tail (head mode), pigz, md5sum.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
RUNS=${RUNS_TSV:-$HERE/runs.tsv}   # RUNS_TSV: another run table (testing)
MEMBER=$HERE/tar_member.sh        # tar --to-command helper
REPAIR=$HERE/repair_tarball.sh    # -m disk/head: repairs a tarball with the wrong md5
RETRY_WAIT=${RETRY_WAIT:-300}     # -m disk/head: seconds between resumes
STALL_MAX=${STALL_MAX:-24}        # -m disk/head: give up after this many attempts without progress
OUT=data
JOBS=2
MODE=stream
TMP=""
FAST5=0
FAIL=0
DRY=0

usage() { sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit "${1:-0}"; }

while [[ $# -gt 0 ]]; do
    case $1 in
        -o) OUT=$2; shift 2 ;;
        -j) JOBS=$2; shift 2 ;;
        -m) MODE=$2; shift 2 ;;
        -t) TMP=$2; shift 2 ;;
        --fast5) FAST5=1; shift ;;
        --fail) FAIL=1; shift ;;
        -n) DRY=1; shift ;;
        -h|--help) usage 0 ;;
        -*) echo "Unknown option: $1" >&2; usage 1 ;;
        *) break ;;
    esac
done
[[ $MODE == stream || $MODE == disk || $MODE == head ]] \
    || { echo "-m must be stream, disk or head" >&2; exit 1; }
if [[ $MODE == head ]] && ((FAST5 || FAIL)); then
    echo "-m head stops before the fast5 and fastq_fail files: not with --fast5 or --fail" >&2
    exit 1
fi
for tool in curl tar pigz md5sum; do
    command -v "$tool" >/dev/null || { echo "$tool not found" >&2; exit 1; }
done
tar --version | grep -q 'GNU tar' || { echo "GNU tar is needed (--to-command)" >&2; exit 1; }

[[ $DRY == 1 ]] || mkdir -p "$OUT/fastq" "$OUT/logs"
[[ -d $OUT ]] && OUT=$(cd "$OUT" && pwd)
TMP=${TMP:-$OUT/tmp}

if [[ $# -gt 0 ]]; then
    SAMPLES=("$@")
else
    mapfile -t SAMPLES < <(awk -F'\t' 'NR > 1 {print $1}' "$RUNS")
fi
for s in "${SAMPLES[@]}"; do
    awk -F'\t' -v s="$s" '$1 == s {f = 1} END {exit !f}' "$RUNS" \
        || { echo "Unknown sample $s (see $RUNS)" >&2; exit 1; }
done

# A sample is done if its .done file exists and records the extraction options
# asked for now: a FASTQ-only download does not count for --fast5 or --fail.
# A .done file without the options (older runs) counts as neither.
is_done() {
    local opts
    [[ -e $1 ]] || return 1
    opts=$(cut -f4 "$1")
    [[ $FAST5 == 0 || $opts == *fast5=1* ]] && [[ $FAIL == 0 || $opts == *fail=1* ]]
}

if [[ $DRY == 1 ]]; then
    donelist=""
    for s in "${SAMPLES[@]}"; do
        if is_done "$OUT/fastq/$s.done"; then donelist+="$s "; fi
    done
    awk -F'\t' -v list="${SAMPLES[*]}" -v donelist="$donelist" '
        BEGIN {
            n = split(list, a, " "); for (i = 1; i <= n; i++) want[a[i]] = 1
            n = split(donelist, a, " "); for (i = 1; i <= n; i++) isdone[a[i]] = 1
        }
        NR > 1 && ($1 in want) {
            done = ($1 in isdone)
            printf "%-14s %s %7.1f GB %s\n", $1, $3, $5 / 1e9, done ? "(done)" : ""
            if (!done) t += $5
        }
        END {printf "to download: %.2f TB\n", t / 1e12}' "$RUNS"
    exit 0
fi

# Download url to tarball, resuming after every dropped connection, until it is
# complete (return 0), $STOP exists (head mode; return 0) or STALL_MAX attempts
# in a row add nothing (return 1).
download() {
    local sample=$1 url=$2 bytes=$3 tarball=$4 log=$5
    local size prev stalled=0 cpid i
    stop() { [[ -n ${STOP:-} && -e $STOP ]]; }
    size=$(stat -c %s "$tarball" 2>/dev/null || echo 0)
    while ((size < bytes)); do
        stop && return 0
        prev=$size
        curl -sSfL -C - --speed-limit 100000 --speed-time 600 \
            -o "$tarball" "$url" 2>> "$log" &
        cpid=$!
        while kill -0 "$cpid" 2>/dev/null; do
            if stop; then
                kill "$cpid" 2>/dev/null
                wait "$cpid" 2>/dev/null
                return 0
            fi
            sleep 2
        done
        wait "$cpid" 2>/dev/null
        size=$(stat -c %s "$tarball" 2>/dev/null || echo 0)
        ((size >= bytes)) && break
        stop && return 0
        if ((size > prev)); then stalled=0; else stalled=$((stalled + 1)); fi
        if ((stalled >= STALL_MAX)); then
            echo "$sample: FAILED download: no progress in $STALL_MAX attempts (see $log)" \
                | tee -a "$log"
            return 1
        fi
        echo "$sample: $((size / 1000000000))/$((bytes / 1000000000)) GB," \
            "connection lost; resuming in $((RETRY_WAIT / 60)) min ($(date))" | tee -a "$log"
        for ((i = 0; i < RETRY_WAIT; i++)); do
            stop && return 0
            sleep 1
        done
    done
    return 0
}

# Repair a complete tarball whose md5 is wrong (or whose repair was
# interrupted) with repair_tarball.sh, then extract the reads from it again.
# Sets got (fetch's local) to the verified md5.
repair_extract() {
    local sample=$1 md5=$2 tarball=$3 log=$4
    echo "$sample: repairing the tarball with repair_tarball.sh" \
        "(see $OUT/logs/$sample.repair.log) ($(date))" | tee -a "$log"
    if ! bash "$REPAIR" -o "$OUT" -t "$TMP" "$sample"; then
        echo "$sample: FAILED repair; tarball kept, rerun to continue the repair" | tee -a "$log"
        return 1
    fi
    echo "$sample: tarball repaired; extracting the reads ($(date))" | tee -a "$log"
    rm -f "$PART" "$LIST"
    if ! pigz -dc "$tarball" | tar -xf - --to-command="bash '$MEMBER'" 2>> "$log"; then
        rm -f "$PART"
        echo "$sample: FAILED extraction after the repair (see $log); tarball kept" | tee -a "$log"
        return 1
    fi
    got=$md5
}

fetch() {
    # fetch runs in a fresh `bash -c` (xargs), which does not inherit pipefail;
    # without it a failing pigz (e.g. a CRC error) would not fail the extraction
    set -o pipefail
    local sample=$1 run url bytes md5
    read -r run url bytes md5 < <(awk -F'\t' -v s="$sample" '$1 == s {print $3, $4, $5, $6}' "$RUNS")
    local final="$OUT/fastq/$sample.fastq.gz" done="$OUT/fastq/$sample.done"
    local log="$OUT/logs/$sample.log"
    if is_done "$done"; then
        echo "$sample: already done"
        return 0
    elif [[ -e $done ]]; then
        echo "$sample: the earlier download lacked --fast5 or --fail; downloading again" \
            | tee -a "$log"
        # the old outputs are about to be replaced: a failed rerun must not count as done
        rm -f "$done"
    fi
    export PART="$final.part" F5DIR="$OUT/fast5/$sample" FAST5 FAIL
    export LIST="$OUT/logs/$sample.members.txt"   # tar_member.sh logs every file name here
    rm -f "$PART" "$LIST"
    [[ $FAST5 == 1 ]] && rm -rf "$F5DIR"
    echo "$sample: $run, $((bytes / 1000000000)) GB, mode $MODE ($(date))" | tee -a "$log"

    local got
    if [[ $MODE != stream && -e $TMP/$run.repair.progress \
        && $(stat -c %s "$TMP/$run.tar.gz" 2>/dev/null || echo 0) == "$bytes" ]]; then
        # an earlier repair of this tarball was interrupted: continue it
        repair_extract "$sample" "$md5" "$TMP/$run.tar.gz" "$log" || return 1
    elif [[ $MODE == stream ]]; then
        local fifo sumfile
        fifo=$(mktemp -u "$OUT/tmp.$sample.XXXX.fifo")
        sumfile="$OUT/tmp.$sample.md5"
        mkfifo "$fifo"
        md5sum < "$fifo" | cut -d' ' -f1 > "$sumfile" &
        local md5pid=$!
        # no curl --retry here: a retried transfer would restart mid-stream
        if ! curl -fsSL --speed-limit 1000000 --speed-time 900 "$url" 2>> "$log" \
            | tee "$fifo" \
            | pigz -dc \
            | tar -xf - --to-command="bash '$MEMBER'" 2>> "$log"; then
            wait "$md5pid" || true
            rm -f "$fifo" "$sumfile" "$PART"
            echo "$sample: FAILED (transfer or extraction; see $log)" | tee -a "$log"
            return 1
        fi
        # an empty checksum would pass as head mode's "md5 not checked" below
        if ! wait "$md5pid" || ! got=$(cat "$sumfile") || [[ ! $got =~ ^[0-9a-f]{32}$ ]]; then
            rm -f "$fifo" "$sumfile" "$PART"
            echo "$sample: FAILED: no md5 of the transfer (see $log)" | tee -a "$log"
            return 1
        fi
        rm -f "$fifo" "$sumfile"
    elif [[ $MODE == head ]]; then
        mkdir -p "$TMP"
        local tarball="$TMP/$run.tar.gz" dlpid dlstatus=0 xstatus=0 reason
        # tar_member.sh writes $STOP at the first fast5 file after the reads;
        # download() then stops, and tail, which follows the growing tarball,
        # ends once download() has exited.
        export STOP="$TMP/$run.stop"
        rm -f "$STOP"
        touch "$tarball"
        download "$sample" "$url" "$bytes" "$tarball" "$log" &
        dlpid=$!
        tail -c +1 --pid="$dlpid" -f "$tarball" 2>> "$log" \
            | pigz -dc 2>> "$log" \
            | tar -xf - --to-command="bash '$MEMBER'" 2>> "$log" || xstatus=$?
        reason=$(cat "$STOP" 2>/dev/null || true)
        touch "$STOP"          # extraction ended: stop the download if it still runs
        wait "$dlpid" || dlstatus=$?
        rm -f "$STOP"
        unset STOP             # later full download and extraction must not stop early
        # without the tarball's md5, check the reads' own gzip CRCs instead (for
        # a merged .fastq.gz copied as is, the only check of its bytes)
        if [[ -n $reason ]] && ! pigz -t "$PART" 2>> "$log"; then
            echo "$sample: the extracted reads fail the gzip check" | tee -a "$log"
            reason=""
            xstatus=1
        fi
        if [[ -n $reason ]]; then
            # stopped early: tar and pigz report the cut-off archive; that is expected
            local have
            have=$(stat -c %s "$tarball" 2>/dev/null || echo 0)
            rm -f "$tarball"
            got=""
            echo "$sample: fastq_pass reads extracted; download stopped at" \
                "$((have / 1000000000))/$((bytes / 1000000000)) GB, at the first fast5 file" \
                "(${reason#fast5 after fastq: })" | tee -a "$log"
        else
            if ((dlstatus != 0)); then
                rm -f "$PART"
                return 1
            fi
            if ((xstatus != 0)); then
                # possibly bad bytes from EBI: get the whole tarball, then check
                # (and repair) it; extraction stopped the download early
                rm -f "$PART"
                echo "$sample: extraction failed (see $log); downloading the whole" \
                    "tarball to check its md5 ($(date))" | tee -a "$log"
                download "$sample" "$url" "$bytes" "$tarball" "$log" || return 1
            else
                echo "$sample: no fast5 after the reads; full tarball downloaded, checking md5" \
                    | tee -a "$log"
            fi
            got=$(md5sum "$tarball" | cut -d' ' -f1)
            if [[ $got != "$md5" ]]; then
                echo "$sample: md5 wrong ($got, expected $md5)" | tee -a "$log"
                repair_extract "$sample" "$md5" "$tarball" "$log" || return 1
            elif ((xstatus != 0)); then
                echo "$sample: FAILED extraction of a tarball with the right md5" \
                    "(see $log); tarball kept" | tee -a "$log"
                return 1
            fi
        fi
    else
        mkdir -p "$TMP"
        local tarball="$TMP/$run.tar.gz"
        # EBI drops long transfers every few minutes to tens of minutes, so a
        # fixed curl --retry count runs out on a 1 TB file. Resume instead for
        # as long as attempts make progress.
        download "$sample" "$url" "$bytes" "$tarball" "$log" || return 1
        got=$(md5sum "$tarball" | cut -d' ' -f1)
        if [[ $got != "$md5" ]]; then
            echo "$sample: md5 wrong ($got, expected $md5)" | tee -a "$log"
            repair_extract "$sample" "$md5" "$tarball" "$log" || return 1
        else
            if ! pigz -dc "$tarball" | tar -xf - --to-command="bash '$MEMBER'" 2>> "$log"; then
                rm -f "$PART"
                echo "$sample: FAILED extraction (see $log)" | tee -a "$log"
                return 1
            fi
        fi
    fi

    if [[ -n $got && $got != "$md5" ]]; then
        rm -f "$PART"
        [[ $FAST5 == 1 ]] && rm -rf "$F5DIR"
        echo "$sample: FAILED md5 ($got, expected $md5); output deleted" | tee -a "$log"
        return 1
    fi
    if [[ ! -s $PART ]]; then
        echo "$sample: FAILED: no fastq_pass reads in the tarball; the tarball's file names" \
            "are in $LIST$([[ $MODE != stream ]] && echo "; tarball kept in $TMP")" | tee -a "$log"
        return 1
    fi
    if [[ $FAST5 == 1 ]] && [[ -z $(find "$F5DIR" -name '*.fast5' -print -quit 2>/dev/null) ]]; then
        echo "$sample: WARNING: --fast5 given but no fast5_pass files found" | tee -a "$log"
    fi
    if ! mv "$PART" "$final"; then
        echo "$sample: FAILED to move the reads to $final" | tee -a "$log"
        return 1
    fi
    # a complete (md5-checked) tarball is deleted only now that the reads are in place
    if [[ $MODE != stream ]]; then rm -f "$TMP/$run.tar.gz"; fi
    printf '%s\t%s\t%s\t%s\n' "$run" "${got:-md5 not checked (head mode)}" "$(date -Iseconds)" \
        "fast5=$FAST5,fail=$FAIL" > "$done"
    echo "$sample: done, $(du -h "$final" | cut -f1) FASTQ ($(date))" | tee -a "$log"
}

export -f download repair_extract fetch is_done
export RUNS OUT MODE TMP FAST5 FAIL MEMBER REPAIR RETRY_WAIT STALL_MAX

# Exit status 255 makes xargs start no new samples after the first failure.
failed=0
printf '%s\n' "${SAMPLES[@]}" \
    | xargs -P "$JOBS" -I{} bash -c 'fetch "$1" || exit 255' _ {} || failed=1
if [[ $failed == 1 ]]; then
    echo "Stopped after a failed sample (see $OUT/logs/). If the server refused or" >&2
    echo "cut off connections, wait a few hours, then rerun the same command." >&2
    exit 1
fi
echo "All samples done."
