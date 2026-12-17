#!/usr/bin/env bash
# Install TLDR 1.2.2 (tag 1.2.2 = commit 26743ba) into this conda env.
#
# Snakemake copies this script to <env>.post-deploy.sh and runs it after
# "source activate <env>". The install is bound to that env, found from this
# script's path (CONDA_PREFIX only if that is not an env), and uses the env's
# own python without user site-packages: a pip earlier on PATH (e.g.
# ~/.local/bin/pip) would install TLDR elsewhere, or skip it as "already
# satisfied".
set -euo pipefail
ENV=$(cd "$(dirname "$0")" && pwd)/$(basename "$0" .post-deploy.sh)
if [[ ! -x $ENV/bin/python ]]; then
    ENV=${CONDA_PREFIX:-}
fi
[[ -n $ENV && -x $ENV/bin/python && -x $ENV/bin/exonerate ]] || {
    echo "tldr.post-deploy.sh: cannot find the TLDR conda env (${ENV:-none})" >&2
    exit 1
}
# setup.py checks for minimap2, samtools, mafft and exonerate on PATH
export PATH=$ENV/bin:$PATH PYTHONNOUSERSITE=1
"$ENV/bin/python" -m pip install --no-deps --no-build-isolation --no-user \
    "git+https://github.com/adamewing/tldr.git@26743bad5c336b5b6a1b9ae4ff8c959abd28f83c"
[[ -x $ENV/bin/tldr ]] || {
    echo "tldr.post-deploy.sh: tldr was not installed into $ENV" >&2
    exit 1
}
