rule align:
    """
    Stream the reads of all inputs of a sample into minimap2 -a -Y (soft-clipped
    supplementary alignments, as LOCATE requires). With methylation, MM/ML tags
    of BAM input are kept (samtools fastq -T + minimap2 -y).
    """
    input:
        reads=read_files,
        ref=GENOME_FA,
        fai=GENOME_FAI,
    output:
        bam="results/align/{sample}.bam",
        bai="results/align/{sample}.bam.bai",
    log:
        "logs/align/{sample}.log",
    benchmark:
        "benchmarks/align/{sample}.tsv"
    conda:
        "../envs/align.yaml"
    threads: config["align"]["threads"]
    resources:
        mem_mb=lambda w, threads: 16000 + 2000 * threads,
    params:
        preset=lambda w: config["align"]["presets"][CSV.loc[w.sample, "platform"]],
        tags=lambda w: "-y --secondary=no" if keep_mod_tags(w.sample) else "",
        check=lambda w: "--require-mm" if keep_mod_tags(w.sample) else "",
        extra=config["align"]["extra"],
        sort_mem=config["align"]["sort_mem"],
        stream=f"{SCRIPTS}/stream_reads.sh",
    shell:
        "(bash {params.stream} {params.check} {input.reads:q} "
        "| minimap2 -a -Y -x {params.preset} {params.tags} {params.extra} "
        "-t {threads} {input.ref} - "
        "| samtools sort -@ {threads} -m {params.sort_mem} -T {output.bam}.tmp "
        "-o {output.bam} - "
        "&& samtools index -@ {threads} {output.bam}) > {log} 2>&1"


rule samtools_stats:
    input:
        bam="results/align/{sample}.bam",
        bai="results/align/{sample}.bam.bai",
    output:
        stats="results/qc/{sample}.stats.txt",
        coverage="results/qc/{sample}.coverage.txt",
    log:
        "logs/qc/{sample}.log",
    conda:
        "../envs/align.yaml"
    threads: 4
    shell:
        "(samtools stats -@ {threads} {input.bam} > {output.stats} && "
        "samtools coverage {input.bam} > {output.coverage}) 2> {log}"


rule alignment_summary:
    input:
        stats=expand("results/qc/{sample}.stats.txt", sample=SAMPLES),
        coverage=expand("results/qc/{sample}.coverage.txt", sample=SAMPLES),
    output:
        "results/qc/alignment_summary.tsv",
    log:
        "logs/qc/alignment_summary.log",
    conda:
        "../envs/python.yaml"
    params:
        script=f"{SCRIPTS}/alignment_summary.py",
        samples=SAMPLES,
    shell:
        "python {params.script} --samples {params.samples} --stats {input.stats} "
        "--coverage {input.coverage} --out {output} > {log} 2>&1"
