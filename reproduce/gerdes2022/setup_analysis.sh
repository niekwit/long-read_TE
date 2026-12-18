#!/usr/bin/env bash
# Make an analysis directory for the re-analysis of Gerdes et al. 2022.
#
#   <analysis>/workflow                     symlink to this repository's workflow/
#   <analysis>/config/config.yaml           copy of config/config.yaml here
#   <analysis>/config/samples.csv           13 samples, reading <data>/fastq/<sample>.fastq.gz
#   <analysis>/resources/gerdes2022/teref.mouse.fa
#                                           the paper's TE library (TLDR), headers
#                                           rewritten to name#Class/Family for LOCATE
#   <analysis>/resources/gerdes2022/paper/  the paper's Supplementary Data 1, 3 and 4
#                                           (for compare_to_paper.py)
#
# Usage: setup_analysis.sh [-d DATA_DIR] [-f] ANALYSIS_DIR
#   -d DIR   where download_reads.sh puts (or put) the reads (default: ANALYSIS_DIR/data)
#   -f       overwrite existing config files
#
# Use a directory outside Dropbox or any other synced folder. Needs curl.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
TLDR=https://raw.githubusercontent.com/adamewing/tldr/46d9718591505f66dad4a76c8419549c9b054fed
ESM="https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-35180-x/MediaObjects/41467_2022_35180_MOESM"

DATA=""
FORCE=0
while getopts "d:fh" opt; do
    case $opt in
        d) DATA=$OPTARG ;;
        f) FORCE=1 ;;
        h) sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        *) exit 1 ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 1 ]] || { echo "Usage: $0 [-d DATA_DIR] [-f] ANALYSIS_DIR" >&2; exit 1; }

mkdir -p "$1"
A=$(cd "$1" && pwd)
case $A in
    *Dropbox*) echo "WARNING: $A looks like a synced folder; use a local disk" >&2 ;;
esac
DATA=${DATA:-$A/data}
mkdir -p "$DATA"
DATA=$(cd "$DATA" && pwd)
mkdir -p "$A/config" "$A/resources/gerdes2022/paper"

# workflow
if [[ -L $A/workflow || ! -e $A/workflow ]]; then
    ln -sfn "$REPO/workflow" "$A/workflow"
else
    echo "WARNING: $A/workflow exists and is not a symlink; left as it is" >&2
fi

# config
if [[ -e $A/config/config.yaml && $FORCE == 0 ]]; then
    echo "config/config.yaml exists; kept (use -f to overwrite)"
else
    cp "$HERE/config/config.yaml" "$A/config/config.yaml"
fi
if [[ -e $A/config/samples.csv && $FORCE == 0 ]]; then
    echo "config/samples.csv exists; kept (use -f to overwrite)"
else
    {
        echo "sample,condition,platform,input"
        awk -F'\t' -v d="$DATA" 'NR > 1 {print $1 "," $2 ",ont," d "/fastq/" $1 ".fastq.gz"}' \
            "$HERE/runs.tsv"
    } > "$A/config/samples.csv"
fi

# TE library: TLDR's teref.mouse.fa has headers like ">L1:L1MdTf_I"; LOCATE
# (via prepare_te_library.py) wants ">L1MdTf_I#LINE/L1".
curl -fsSL --retry 5 "$TLDR/ref/teref.mouse.fa" \
    | awk '
        /^>/ {
            split(substr($1, 2), p, ":")
            cls = p[1]; name = p[2]
            if (cls == "L1") c = "LINE/L1"
            else if (cls == "SINE") c = "SINE/" name
            else if (cls == "LTR") c = "LTR/ERVK"
            else { print "unknown TE class " cls > "/dev/stderr"; exit 1 }
            print ">" name "#" c
            next
        }
        {print}' > "$A/resources/gerdes2022/teref.mouse.fa"
n=$(grep -c '^>' "$A/resources/gerdes2022/teref.mouse.fa")
[[ $n -eq 12 ]] || { echo "Expected 12 TE sequences in teref.mouse.fa, got $n" >&2; exit 1; }

# The paper's tables: Supplementary Data 1 (samples), 3 (de novo insertions),
# 4 (non-reference insertions of the parental MEFs)
for x in "4 SD1_samples" "6 SD3_denovo_insertions" "7 SD4_nonref_insertions"; do
    set -- $x
    curl -fsSL --retry 5 -o "$A/resources/gerdes2022/paper/$2.xlsx" "${ESM}$1_ESM.xlsx"
done

cat <<EOF

Analysis directory ready: $A
Reads expected in:        $DATA/fastq/

Next steps:
  1. Reads (about 9.85 TB to transfer, about 0.7 TB kept):
       bash $HERE/download_reads.sh -o $DATA -j 2
  2. Workflow:
       cd $A
       conda activate snakemake
       snakemake -n --sdm conda                         # dry run
       snakemake --sdm conda --conda-prefix /path/to/conda_envs --cores 32 --resources download=2
  3. Compare with the paper:
       python $HERE/compare_to_paper.py --analysis $A
EOF
