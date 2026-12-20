#!/usr/bin/env bash
# Make an analysis directory for the SMaHT HapMap-mixture benchmark (chr1).
#
#   <analysis>/workflow                    symlink to this repository's workflow/
#   <analysis>/config/config.yaml          copy of config/config.yaml here
#   <analysis>/config/samples.csv          one sample, reading
#                                          <data>/bam/HapMapMix_chr1.bam
#   <analysis>/resources/smaht/truth/GRCh38/
#                                          the SMaHT somatic benchmark (Zenodo
#                                          10.5281/zenodo.19636324, v1.1.0, CC BY
#                                          4.0): MEI VCFs (L1, Alu, SVA), SV VCF
#                                          and benchmark regions (BED)
#
# Usage: setup_analysis.sh [-d DATA_DIR] [-r CHROMS] [-f] ANALYSIS_DIR
#   -d DIR     where download_chr1.sh puts (or put) the reads (default: ANALYSIS_DIR/data)
#   -r CHROMS  chromosomes downloaded with download_chr1.sh -r (default: chr1)
#   -f         overwrite existing config files
#
# Use a directory outside Dropbox or any other synced folder. Needs curl, unzip
# and md5sum.
set -euo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
ZENODO=https://zenodo.org/records/19636324/files
ZIP=HapMapMixture_GRCh38.zip
ZIP_MD5=6415127baf0e766ba098d9a695fe087a

DATA=""
CHROMS=chr1
FORCE=0
while getopts "d:r:fh" opt; do
    case $opt in
        d) DATA=$OPTARG ;;
        r) CHROMS=$OPTARG ;;
        f) FORCE=1 ;;
        h) sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0 ;;
        *) exit 1 ;;
    esac
done
shift $((OPTIND - 1))
[[ $# -eq 1 ]] || { echo "Usage: $0 [-d DATA_DIR] [-r CHROMS] [-f] ANALYSIS_DIR" >&2; exit 1; }
for tool in curl unzip md5sum; do
    command -v "$tool" >/dev/null || { echo "$tool not found" >&2; exit 1; }
done

mkdir -p "$1"
A=$(cd "$1" && pwd)
case $A in
    *Dropbox*) echo "WARNING: $A looks like a synced folder; use a local disk" >&2 ;;
esac
DATA=${DATA:-$A/data}
mkdir -p "$DATA"
DATA=$(cd "$DATA" && pwd)
TRUTH="$A/resources/smaht/truth"
mkdir -p "$A/config" "$TRUTH"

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
        echo "HapMapMix,mixture,ont_hq,$DATA/bam/HapMapMix_${CHROMS//,/_}.bam"
    } > "$A/config/samples.csv"
fi

# truth set (221 MB), checked against Zenodo's md5
if [[ ! -e $TRUTH/GRCh38/.done ]]; then
    curl -fsSL --retry 5 -o "$TRUTH/$ZIP" "$ZENODO/$ZIP?download=1"
    got=$(md5sum "$TRUTH/$ZIP" | cut -d' ' -f1)
    if [[ $got != "$ZIP_MD5" ]]; then
        echo "md5 of $ZIP is $got, expected $ZIP_MD5" >&2
        exit 1
    fi
    unzip -oq "$TRUTH/$ZIP" -d "$TRUTH" 'GRCh38/*mei*' 'GRCh38/*svs*' 'GRCh38/*.bed'
    curl -fsSL --retry 5 -o "$TRUTH/README_v1.1.0.txt" "$ZENODO/README_v1.1.0.txt?download=1"
    rm -f "$TRUTH/$ZIP"
    touch "$TRUTH/GRCh38/.done"
fi

cat <<EOF

Analysis directory ready: $A
Reads expected in:        $DATA/bam/HapMapMix_${CHROMS//,/_}.bam

Next steps:
  1. Reads (chr1 of the 100x BAM: about 26 GB; -s 33x: about 9 GB):
       bash $HERE/download_chr1.sh -o $DATA -r $CHROMS
  2. Workflow:
       cd $A
       conda activate snakemake
       snakemake -n --sdm conda                         # dry run
       snakemake --sdm conda --conda-prefix /path/to/conda_envs --cores 32
  3. Compare with the truth set:
       python $HERE/compare_to_truth.py --analysis $A --chroms $CHROMS
EOF
