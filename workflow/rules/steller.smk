rule steller_install:
    """sTELLeR is not packaged: clone it at a fixed commit."""
    output:
        "resources/steller/steller/steller.py",
    log:
        "logs/steller/install.log",
    conda:
        "../envs/steller.yaml"
    params:
        repo=STELLER_REPO,
        commit=STELLER_COMMIT,
    shell:
        "(rm -rf resources/steller && "
        "git clone -q {params.repo} resources/steller && "
        "git -C resources/steller checkout -q {params.commit}) > {log} 2>&1"


rule steller:
    """
    Second, independent caller: sTELLeR (split reads and insertions in the
    alignment, DBSCAN clusters, minimap2 of the inserted sequence to the TE
    library). It writes its intermediate files into the current directory, so
    it runs inside its own output directory.
    """
    input:
        tool="resources/steller/steller/steller.py",
        bam="results/align/{sample}.bam",
        bai="results/align/{sample}.bam.bai",
        ref=GENOME_FA,
        fai=GENOME_FAI,
        te=TE_FA,
    output:
        vcf="results/steller/{sample}/{sample}.vcf",
    log:
        "logs/steller/{sample}.log",
    benchmark:
        "benchmarks/steller/{sample}.tsv"
    conda:
        "../envs/steller.yaml"
    threads: 3  # minimap2's default; sTELLeR itself is single-threaded
    resources:
        mem_mb=STELLER["mem_mb"],
    params:
        style=lambda w: STELLER_STYLE[CSV.loc[w.sample, "platform"]],
        cfg=STELLER,
    shell:
        "log=$(realpath -m {log}); tool=$(realpath {input.tool}); "
        "bam=$(realpath {input.bam}); ref=$(realpath {input.ref}); "
        "te=$(realpath {input.te}); "
        "cd results/steller/{wildcards.sample} && "
        "python $tool --ref $ref --TE_fasta $te --bam $bam --style {params.style} "
        "--sr {params.cfg[sr]} --maxreads {params.cfg[max_reads]} "
        "--mq {params.cfg[mapq]} -o {wildcards.sample} > $log 2>&1 && "
        "mv {wildcards.sample}_repeats.vcf {wildcards.sample}.vcf"
