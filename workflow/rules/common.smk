import glob
import os
import shlex
import re

import pandas as pd
from snakemake.logging import logger
from snakemake.utils import validate

validate(config, "../schemas/config.schema.yaml")

SCRIPTS = os.path.join(workflow.basedir, "scripts")

# -----------------------------------------------------------------------------
# LOCATE resource bundles
# -----------------------------------------------------------------------------
BUNDLES = ["GRCh38", "Dm6", "IRGSPv1"]
BUNDLE_URL = "https://users.wenglab.org/boxu/LOCATE/data/model/{bundle}.model.tar.gz"
BUNDLE_DIR = "resources/locate_bundles"
BUNDLE_FILES = {
    "fasta": "{b}_no_alt.fa",
    "te_fasta": "{b}.transposon.fa",
    "te_class": "{b}.transposon.class",
    "rmsk": "{b}.rmsk.bed",
    "gap": "{b}.gap.bed",
    "blacklist": "{b}.blacklist.bed",
    "high_freq_model": "{b}_HighFreq",
    "low_freq_model": "{b}_LowFreq",
}
REMOTE = re.compile(r"^(https?|ftp)://")


def bundle_path(bundle, kind):
    return os.path.join(BUNDLE_DIR, bundle, BUNDLE_FILES[kind].format(b=bundle))


def is_remote(src):
    return bool(REMOTE.match(src))


GENOME = config["genome"]
BUNDLE = GENOME["bundle"]


def genome_source(kind):
    """Configured file for kind, else the bundle's, else None."""
    value = str(GENOME.get(kind) or "").strip()
    if kind == "rmsk" and value == "build":
        return None
    if value:
        return value
    if BUNDLE:
        return bundle_path(BUNDLE, kind)
    return None


if not BUNDLE:
    for kind in ("fasta", "te_fasta"):
        if not genome_source(kind):
            raise ValueError(f"genome: bundle is empty, so genome: {kind} is required")

# Files copied (or downloaded/decompressed) into resources/genome/, by source
STAGED = {}  # staged file name -> source path or URL
for name, kind in [
    ("genome.fa", "fasta"),
    ("te_source.fa", "te_fasta"),
    ("te_source.class", "te_class"),
    ("rmsk.bed", "rmsk"),
    ("gap.bed", "gap"),
    ("blacklist.bed", "blacklist"),
]:
    src = genome_source(kind)
    if src:
        STAGED[name] = src
if config["annotation"]["run"]:
    if not config["annotation"].get("gtf"):
        raise ValueError("annotation: run is true, so annotation: gtf is required")
    STAGED["genes.gtf"] = config["annotation"]["gtf"]
if config["compare"].get("known_insertions"):
    STAGED["known_insertions.bed"] = config["compare"]["known_insertions"]
# --- optional second caller: TLDR (its own TE library, if given) -------------
TLDR = {
    "run": False,
    "te_fasta": "",
    "min_reads": 3,
    "embed_min_reads": 1,
    "min_te_len": 200,
    "max_te_len": 10000,
    "max_cluster_size": 0,
    "keep": "pass",
    "threads": 16,
    "mem_mb": 64000,
    "extra": "",
    **(config.get("tldr") or {}),
}
TLDR_RUN = bool(TLDR["run"])
if TLDR_RUN and str(TLDR["te_fasta"]).strip():
    STAGED["tldr_te_source.fa"] = str(TLDR["te_fasta"]).strip()

GENOME_FA = "resources/genome/genome.fa"
GENOME_FAI = f"{GENOME_FA}.fai"
TE_FA = "resources/genome/te.fa"
TE_CLASS = "resources/genome/te.class"
GAP_BED = "resources/genome/gap.bed"  # staged, or built from N runs
RMSK_BED = (
    "resources/genome/rmsk.bed"
    if ("rmsk.bed" in STAGED or GENOME.get("rmsk") == "build")
    else None
)
BLACKLIST_BED = "resources/genome/blacklist.bed" if "blacklist.bed" in STAGED else None
GENES_GTF = "resources/genome/genes.gtf" if "genes.gtf" in STAGED else None
KNOWN_BED = (
    "resources/genome/known_insertions.bed"
    if "known_insertions.bed" in STAGED
    else None
)


def model_path(kind):
    if GENOME.get(kind):
        return GENOME[kind]
    bundle = GENOME.get("models_bundle") or BUNDLE
    if not bundle:
        raise ValueError(
            "No LOCATE models: set genome: models_bundle (e.g. GRCh38) or "
            "genome: high_freq_model and low_freq_model"
        )
    return bundle_path(bundle, kind)


HIGH_MODEL = model_path("high_freq_model")
LOW_MODEL = model_path("low_freq_model")

# -----------------------------------------------------------------------------
# Samples
# -----------------------------------------------------------------------------
ACCESSION = re.compile(r"^[EDS]RR\d+$")
BAM_SUFFIXES = (".bam",)
FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")

CSV = pd.read_csv(config["samples"], dtype=str, comment="#").fillna("")
CSV = CSV.apply(lambda c: c.str.strip())
validate(CSV, "../schemas/samples.schema.yaml")
if CSV["sample"].duplicated().any():
    dups = sorted(set(CSV.loc[CSV["sample"].duplicated(), "sample"]))
    raise ValueError(f"Duplicate sample names in {config['samples']}: {dups}")
_bad = set(CSV["platform"]) - set(config["align"]["presets"])
if _bad:
    raise ValueError(
        f"Unknown platform(s) {sorted(_bad)} in {config['samples']}; "
        f"allowed: {sorted(config['align']['presets'])} (config align: presets)"
    )
CSV = CSV.set_index("sample", drop=False)
SAMPLES = CSV["sample"].tolist()
CONDITIONS = sorted(set(CSV["condition"]))

# --- optional second caller: sTELLeR -----------------------------------------
STELLER = {
    "run": False,
    "sr": 3,
    "max_reads": 100,
    "mapq": 20,
    "mem_mb": 8000,
    "style": {},
    **(config.get("steller") or {}),
}
STELLER_RUN = bool(STELLER.get("run", False))
STELLER_REPO = "https://github.com/kristinebilgrav/sTELLeR.git"
# 248b95a skips the end of each contig and contigs <= 1 Mb: see KNOWN_ISSUES.md
STELLER_COMMIT = "248b95a"
# sTELLeR's --style is used as minimap2 -x map-<style> for the inserted sequence
_STYLE_BY_PRESET = {
    "map-ont": "ont",
    "lr:hq": "ont",
    "map-hifi": "hifi",
    "map-pb": "pb",
}
STELLER_STYLE = {}
if STELLER_RUN:
    for _p in set(CSV["platform"]):
        _preset = config["align"]["presets"][_p]
        _style = STELLER.get("style", {}).get(_p) or _STYLE_BY_PRESET.get(_preset)
        if _style not in ("ont", "hifi", "pb"):
            raise ValueError(
                f"steller: no style for platform {_p} (minimap2 preset {_preset}); "
                f"set steller: style: {{{_p}: ont|hifi|pb}}"
            )
        STELLER_STYLE[_p] = _style


SECOND_CALLERS = (["steller"] if STELLER_RUN else []) + (["tldr"] if TLDR_RUN else [])


def _expand_source(token, sample):
    """One samples.csv input token -> list of (kind, path)."""
    if ACCESSION.match(token):
        return [("accession", f"resources/reads/{token}.fastq.gz")]
    if os.path.isdir(token):
        bams = sorted(glob.glob(os.path.join(token, "**", "*.bam"), recursive=True))
        if bams:
            return [("bam", b) for b in bams]
        fqs = sorted(
            f
            for f in glob.glob(os.path.join(token, "**", "*"), recursive=True)
            if f.endswith(FASTQ_SUFFIXES)
        )
        if fqs:
            return [("fastq", f) for f in fqs]
        raise ValueError(f"{sample}: no BAM or FASTQ files under {token}")
    if token.endswith(BAM_SUFFIXES):
        kind = "bam"
    elif token.endswith(FASTQ_SUFFIXES):
        kind = "fastq"
    else:
        raise ValueError(
            f"{sample}: cannot tell what {token} is (expected a .bam, .fastq/.fq[.gz], "
            "a directory or an ENA/SRA run accession)"
        )
    if not os.path.exists(token):
        raise ValueError(f"{sample}: input file not found: {token}")
    return [(kind, token)]


SOURCES = {
    s: [
        src
        for token in CSV.loc[s, "input"].split(";")
        if token.strip()
        for src in _expand_source(token.strip(), s)
    ]
    for s in SAMPLES
}


def read_files(wildcards):
    return [path for _, path in SOURCES[wildcards.sample]]


def bam_only(sample):
    return all(kind == "bam" for kind, _ in SOURCES[sample])


# -----------------------------------------------------------------------------
# Methylation: only samples given as BAM can carry MM/ML tags
# -----------------------------------------------------------------------------
METH = config["methylation"]
METH_SAMPLES = []
if METH["run"]:
    METH_SAMPLES = [s for s in SAMPLES if bam_only(s)]
    skipped = [s for s in SAMPLES if s not in METH_SAMPLES]
    if skipped:
        logger.warning(
            "methylation: these samples are not (only) BAM input and are left out of "
            f"the methylation analyses: {', '.join(skipped)}"
        )
    if not METH_SAMPLES:
        logger.warning("methylation: no BAM input samples; methylation is switched off")
    if METH_SAMPLES and RMSK_BED is None:
        raise ValueError(
            "methylation: run needs a RepeatMasker BED (genome: rmsk, or a bundle)"
        )
METH_RUN = bool(METH_SAMPLES)

DIFF_RUN = METH_RUN and METH["diff"]["run"]
if DIFF_RUN:
    if METH["diff"]["condition_a"] == METH["diff"]["condition_b"]:
        raise ValueError(
            "methylation: diff: condition_a and condition_b must differ "
            f"(both '{METH['diff']['condition_a']}')"
        )
    for key in ("condition_a", "condition_b"):
        cond = METH["diff"][key]
        if not any(CSV.loc[s, "condition"] == cond for s in METH_SAMPLES):
            raise ValueError(
                f"methylation: diff: {key} '{cond}' has no methylation sample"
            )

# --- Methylartist plots: composite profiles per TE family, locus plots -------
MA = METH["methylartist"]
MA_FAMILIES = list(dict.fromkeys(MA["families"])) if METH_RUN else []
_INTERVAL = re.compile(r"^([^:\s]+):([\d,]+)-([\d,]+)$")
_SPAN = re.compile(r"^(?:[^:\s]+:)?([\d,]+)-([\d,]+)$")
MA_REGIONS = {}  # name -> {"interval": chrom:start-end, "highlight": start-end or ""}
for _name, _r in (MA["regions"] if METH_RUN else {}).items():
    _name = str(_name)
    if not re.match(r"^[A-Za-z0-9_.-]+$", _name):
        raise ValueError(
            f"methylation: methylartist: regions: name '{_name}' may only contain "
            "letters, digits, '_', '.' and '-' (it is used in file names)"
        )
    _r = _r if isinstance(_r, dict) else {"interval": _r}
    _m = _INTERVAL.match(str(_r.get("interval", "")).strip())
    if not _m or int(_m[2].replace(",", "")) >= int(_m[3].replace(",", "")):
        raise ValueError(
            f"methylation: methylartist: regions: {_name}: '{_r.get('interval')}' is "
            "not chrom:start-end"
        )
    _hl = str(_r.get("highlight") or "").strip()
    _h = _SPAN.match(_hl)
    if _hl and not _h:
        raise ValueError(
            f"methylation: methylartist: regions: {_name}: highlight '{_hl}' is not "
            "start-end"
        )
    MA_REGIONS[_name] = {
        "interval": f"{_m[1]}:{_m[2].replace(',', '')}-{_m[3].replace(',', '')}",
        "highlight": (
            f"{_h[1].replace(',', '')}-{_h[2].replace(',', '')}" if _hl else ""
        ),
    }
# Methylartist plots one profile per BAM: pool the replicates of each condition
# (as Gerdes et al. 2022 did) or keep the samples apart
MA_GROUPS = {}
for _s in METH_SAMPLES:
    _g = CSV.loc[_s, "condition"] if MA["group_by"] == "condition" else _s
    MA_GROUPS.setdefault(_g, []).append(_s)


def keep_mod_tags(sample):
    return sample in METH_SAMPLES


for cond in config["compare"].get("reference_conditions", []):
    if cond not in CONDITIONS:
        raise ValueError(
            f"compare: reference_conditions: '{cond}' is not a condition in "
            f"{config['samples']} ({', '.join(CONDITIONS)})"
        )


def locate_optional(wildcards, input):
    """LOCATE's optional annotation BEDs, as absolute paths."""
    opts = []
    if input.get("rmsk"):
        opts.append(f"-r {shlex.quote(os.path.abspath(input.rmsk))}")
    if input.get("gap"):
        opts.append(f"-g {shlex.quote(os.path.abspath(input.gap))}")
    if input.get("blacklist"):
        opts.append(f"-B {shlex.quote(os.path.abspath(input.blacklist))}")
    return " ".join(opts)


# -----------------------------------------------------------------------------
# Targets
# -----------------------------------------------------------------------------
def targets():
    t = [
        "results/qc/alignment_summary.tsv",
        "results/qc/nanocomp/NanoComp-report.html",
        "results/qc/multiqc_report.html",
        expand("results/locate/{sample}/result.tsv", sample=SAMPLES),
        "results/insertions/all_calls.tsv",
        "results/insertions/sites.tsv",
        "results/insertions/sample_specific.tsv",
        "results/insertions/summary_by_class.tsv",
        "results/plots/insertions.pdf",
    ]
    if TLDR_RUN:
        t.append("results/tldr/calls.tsv")
    if SECOND_CALLERS:
        t += [
            "results/insertions/caller_consensus.tsv",
            "results/insertions/caller_concordance.tsv",
        ]
    if config["annotation"]["run"]:
        t += [
            "results/insertions/sites_annotated.tsv",
            "results/plots/genomic_context.pdf",
            "results/igv",
        ]
    if METH_RUN:
        t += [
            "results/methylation/te_family_methylation.tsv",
            "results/methylation/flank_profiles.tsv",
            "results/plots/methylation.pdf",
        ]
        if DIFF_RUN:
            t.append("results/methylation/diff_methylated_TEs.tsv")
        if MA_FAMILIES:
            t.append("results/plots/methylartist/composite.pdf")
        t += expand("results/plots/methylartist/locus_{region}.pdf", region=MA_REGIONS)
    return t
