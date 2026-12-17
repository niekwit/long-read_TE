rule locate:
    """Detect, assemble and genotype TE insertions in one sample."""
    input:
        **({"rmsk": RMSK_BED} if RMSK_BED else {}),
        **({"blacklist": BLACKLIST_BED} if BLACKLIST_BED else {}),
        bam="results/align/{sample}.bam",
        bai="results/align/{sample}.bam.bai",
        ref=GENOME_FA,
        fai=GENOME_FAI,
        te=TE_FA,
        te_class=TE_CLASS,
        high=HIGH_MODEL,
        low=LOW_MODEL,
        gap=GAP_BED,
    output:
        tsv="results/locate/{sample}/result.tsv",
        vcf="results/locate/{sample}/result.vcf",
    log:
        "logs/locate/{sample}.log",
    benchmark:
        "benchmarks/locate/{sample}.tsv"
    conda:
        "../envs/locate.yaml"
    threads: config["locate"]["threads"]
    resources:
        mem_mb=config["locate"]["mem_mb"],
    params:
        outdir=lambda w: f"results/locate/{w.sample}",
        optional=locate_optional,
        genotyper=config["locate"]["genotyper"],
        extra=config["locate"]["extra"],
        cleanup=lambda w: (
            ""
            if config["locate"]["keep_tmp"]
            else f"rm -rf results/locate/{w.sample}/tmp_build "
            f"results/locate/{w.sample}/tmp_assm results/locate/{w.sample}/tmp_anno"
        ),
    shell:
        # LOCATE changes into its output directory, so all paths are absolute.
        # The torch build pinned by autogluon 1.0 needs an executable stack,
        # which glibc >= 2.41 refuses unless this tunable is set (older glibc
        # ignores it). A sample without any candidate cluster crashes LOCATE
        # 1.0.0; locate_no_clusters.sh then writes an empty result (any other
        # error still fails the job).
        "export GLIBC_TUNABLES=glibc.rtld.execstack=2; "
        'locate -b "$(realpath {input.bam:q})" -R "$(realpath {input.ref:q})" '
        '-T "$(realpath {input.te:q})" -C "$(realpath {input.te_class:q})" '
        '-H "$(realpath {input.high:q})" -L "$(realpath {input.low:q})" '
        "{params.optional} -G {params.genotyper} -F both -t {threads} {params.extra} "
        "-o {params.outdir} > {log} 2>&1 || "
        f"bash {SCRIPTS}/locate_no_clusters.sh "
        "{log} {output.tsv:q} {output.vcf:q} {wildcards.sample}; "
        "{params.cleanup}"
