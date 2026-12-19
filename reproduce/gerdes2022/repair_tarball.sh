#!/usr/bin/env bash
# Repair a fully downloaded tarball whose md5 does not match ENA's.
#
# Some downloads from ftp.sra.ebi.ac.uk arrive at the right size but with wrong
# bytes inside a continuous transfer (not at resume points). This script reads
# the file again in one stream (reconnecting where EBI drops it) and compares it
# chunk by chunk with the local copy. Where a chunk differs, it fetches that
# chunk again with range requests until one version has been seen twice (the
# local copy counts as one vote), writes that version into the tarball, and
# logs the chunk. At the end it checks the md5 of the whole
# tarball against ENA's.
#
# The transfer is as large as a new download, but the result is verified and the
# log shows where the bad bytes were and whether EBI served inconsistent data.
# Progress is saved after every chunk: rerun the same command to continue.
#
# download_reads.sh (-m disk or head) runs this script itself after a failed md5
# check and then extracts the reads. Run by hand, rerun download_reads.sh
# afterwards: it finds the complete tarball, extracts the reads and checks the
# md5 again.
#
# Usage: repair_tarball.sh [-o DIR] [-t DIR] [-c MIB] SAMPLE
#   -o DIR    download_reads.sh output directory (default: data)
#   -t DIR    tarball directory (default: <outdir>/tmp); the tarball is
#             <tarball dir>/<run>.tar.gz
#   -c MIB    chunk size in MiB (default: 1024)
#
# Environment: RETRY_WAIT (seconds between attempts, default 120), STALL_MAX
# (failed attempts in a row before giving up, default 24), RUNS_TSV (another
# run table, for testing). Needs: bash, curl, dd, md5sum.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
RUNS=${RUNS_TSV:-$HERE/runs.tsv}
RETRY_WAIT=${RETRY_WAIT:-120}
STALL_MAX=${STALL_MAX:-24}
OUT=data
TMP=""
CHUNK_MIB=1024

while getopts "o:t:c:h" opt; do
    case $opt in
        o) OUT=$OPTARG ;;
        t) TMP=$OPTARG ;;
        c) CHUNK_MIB=$OPTARG ;;
        h) sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        *) exit 1 ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 1 ]] || { echo "Usage: $0 [-o DIR] [-t DIR] [-c MIB] SAMPLE" >&2; exit 1; }
sample=$1

read -r run url bytes md5 < <(awk -F'\t' -v s="$sample" '$1 == s {print $3, $4, $5, $6}' "$RUNS") \
    || { echo "Unknown sample $sample (see $RUNS)" >&2; exit 1; }
TMP=${TMP:-$OUT/tmp}
tarball="$TMP/$run.tar.gz"
log="$OUT/logs/$sample.repair.log"
progress="$TMP/$run.repair.progress"
work="$TMP/$run.repair"
[[ -f $tarball ]] || { echo "No tarball $tarball" >&2; exit 1; }
size=$(stat -c %s "$tarball")
((size == bytes)) || { echo "$tarball has $size bytes, expected $bytes: not complete" >&2; exit 1; }
mkdir -p "$work" "$OUT/logs"

say() { echo "$sample: $* ($(date))" | tee -a "$log"; }

# fetch bytes s..e (inclusive) into file $3; retries until it has all bytes
fetch() {
    local s=$1 e=$2 dest=$3 failed=0 got
    while :; do
        rm -f "$dest"
        if curl -sSfL --speed-limit 100000 --speed-time 300 -r "$s-$e" -o "$dest" "$url" 2>> "$log"; then
            got=$(stat -c %s "$dest" 2>/dev/null || echo 0)
            ((got == e - s + 1)) && return 0
            echo "range $s-$e: got $got bytes" >> "$log"
        fi
        failed=$((failed + 1))
        if ((failed >= STALL_MAX)); then
            say "FAILED: $STALL_MAX failed attempts in a row for bytes $s-$e"
            exit 1
        fi
        sleep "$RETRY_WAIT"
    done
}

chunk=$((CHUNK_MIB * 1048576))
n=$(((bytes + chunk - 1) / chunk))

# Compare chunk $1 (remote copy in $work/r1) with the local copy; on a mismatch,
# vote with more range requests and write the winner into the tarball.
check_chunk() {
    local i=$1 s e len local_md5 r1 rk k votes winner
    s=$((i * chunk))
    e=$((s + chunk - 1))
    ((e >= bytes)) && e=$((bytes - 1))
    len=$((e - s + 1))
    local_md5=$(dd if="$tarball" bs=4M iflag=skip_bytes,count_bytes skip="$s" count="$len" \
        status=none | md5sum | cut -d' ' -f1)
    r1=$(md5sum < "$work/r1" | cut -d' ' -f1)
    [[ $r1 == "$local_md5" ]] && return 0
    # vote: keep fetching until one version has been seen twice
    local -A seen=(["$local_md5"]=local ["$r1"]=r1)
    votes="local=$local_md5 r1=$r1"
    winner=""
    for k in 2 3 4 5 6; do
        fetch "$s" "$e" "$work/r$k"
        rk=$(md5sum < "$work/r$k" | cut -d' ' -f1)
        votes="$votes r$k=$rk"
        if [[ -n ${seen[$rk]:-} ]]; then
            winner=$rk
            break
        fi
        seen[$rk]=r$k
    done
    if [[ -z $winner ]]; then
        say "FAILED: chunk $i (bytes $s-$e): no version seen twice ($votes)"
        exit 1
    fi
    if [[ $winner == "$local_md5" ]]; then
        say "chunk $i (bytes $s-$e): EBI served a different version once; local copy confirmed ($votes)"
    else
        # errexit is off here (scan runs in a pipeline under set +e): check dd
        dd if="$work/r$k" of="$tarball" bs=4M oflag=seek_bytes seek="$s" conv=notrunc,fsync \
            status=none || { say "FAILED: cannot write chunk $i (bytes $s-$e) to $tarball"; exit 1; }
        echo "$i" >> "$work/repaired"
        say "chunk $i (bytes $s-$e): REPAIRED, local copy was wrong ($votes)"
    fi
    rm -f "$work"/r[2-6]
}

# Read the remote file from chunk $1 on stdin, one chunk at a time, and check
# each; returns when the stream ends (connection lost) or the file is done.
scan() {
    local i=$1 len got
    while ((i < n)); do
        len=$chunk
        ((i == n - 1)) && len=$((bytes - i * chunk))
        head -c "$len" > "$work/r1"
        got=$(stat -c %s "$work/r1")
        ((got == len)) || return 0
        check_chunk "$i" < /dev/null
        i=$((i + 1))
        echo "$i" > "$progress"
        if ((i % 50 == 0)); then say "checked $i/$n chunks"; fi
    done
}

# One streaming request from the first unchecked chunk on, reconnecting only
# when EBI drops the connection: far fewer connections than a range request per
# chunk (EBI's connection refusals seem to follow many new connections).
i=0
[[ -s $progress ]] && i=$(cat "$progress")
say "checking chunks $i-$((n - 1)) of $n ($CHUNK_MIB MiB each) against $url"
stalled=0
while ((i < n)); do
    prev=$i
    set +e
    curl -sSfL --speed-limit 100000 --speed-time 300 -r "$((i * chunk))-" "$url" 2>> "$log" \
        | scan "$i"
    st=("${PIPESTATUS[@]}")
    set -e
    ((st[1] == 0)) || exit 1          # scan failed (vote or range requests)
    [[ -s $progress ]] && i=$(cat "$progress")
    ((i >= n)) && break
    if ((i > prev)); then
        stalled=0
        sleep 10
    else
        stalled=$((stalled + 1))
        if ((stalled >= STALL_MAX)); then
            say "FAILED: $STALL_MAX connection attempts in a row without progress at chunk $i"
            exit 1
        fi
        sleep "$RETRY_WAIT"
    fi
done
repaired=0
[[ -e $work/repaired ]] && repaired=$(wc -l < "$work/repaired")
rm -f "$work"/r1 "$work/repaired"
rmdir "$work" 2>/dev/null || true

say "all chunks checked ($repaired repaired); checking the md5 of the whole tarball"
got=$(md5sum "$tarball" | cut -d' ' -f1)
if [[ $got == "$md5" ]]; then
    rm -f "$progress"
    say "md5 OK"
else
    # rescan from the start on the next run instead of skipping every chunk
    echo 0 > "$progress"
    say "md5 still wrong ($got, expected $md5); rerun to scan all chunks again"
    exit 1
fi
