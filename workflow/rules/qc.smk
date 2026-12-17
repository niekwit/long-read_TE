rule nanoplot:
    """
    Read QC of all inputs of a sample, before alignment (see
    nanoplot_reads.sh: reads streamed as for the alignment, length-only QC
    for BAMs without base qualities).
    --no_static: static PNGs need Chrome (kaleido >= 1), so only the HTML plots
    are made. --tsv_stats: the plain-text stats file breaks NanoPlot's own report
    when read names contain ':'.
    """
    input:
        reads=read_files,
    output:
        report="results/qc/nanoplot/{sample}/{sample}_NanoPlot-report.html",
        stats="results/qc/nanoplot/{sample}/{sample}_NanoStats.txt",
        data="results/qc/nanoplot/{sample}/{sample}_NanoPlot-data.pickle",
    log:
        "logs/qc/nanoplot_{sample}.log",
    benchmark:
        "benchmarks/qc/nanoplot/{sample}.tsv"
    conda:
        "../envs/nanoqc.yaml"
    threads: 2
    resources:
        # NanoPlot holds every read's length and quality in memory
        mem_mb=16000,
    params:
        outdir=lambda w, output: os.path.dirname(output.report),
        script=f"{SCRIPTS}/nanoplot_reads.sh",
    shell:
        "bash {params.script} {params.outdir} {wildcards.sample} {threads} "
        "{resources.tmpdir} {input.reads:q} > {log} 2>&1"


rule nanocomp:
    """Read length and quality of all samples side by side, from NanoPlot's data."""
    input:
        expand(
            "results/qc/nanoplot/{sample}/{sample}_NanoPlot-data.pickle",
            sample=SAMPLES,
        ),
    output:
        report="results/qc/nanocomp/NanoComp-report.html",
        stats="results/qc/nanocomp/NanoStats.txt",
    log:
        "logs/qc/nanocomp.log",
    benchmark:
        "benchmarks/qc/nanocomp.tsv"
    conda:
        "../envs/nanoqc.yaml"
    threads: 2
    resources:
        mem_mb=lambda w, input: 4000 + 2000 * len(input),
    params:
        outdir=lambda w, output: os.path.dirname(output.report),
        names=SAMPLES,
    shell:
        "NanoComp --pickle {input:q} -n {params.names:q} -t {threads} "
        "--make_no_static --tsv_stats -o {params.outdir} > {log} 2>&1"


rule multiqc:
    """Read QC (NanoPlot) and alignment QC (samtools stats) of all samples."""
    input:
        nanostats=expand(
            "results/qc/nanoplot/{sample}/{sample}_NanoStats.txt", sample=SAMPLES
        ),
        stats=expand("results/qc/{sample}.stats.txt", sample=SAMPLES),
    output:
        "results/qc/multiqc_report.html",
    log:
        "logs/qc/multiqc.log",
    conda:
        "../envs/multiqc.yaml"
    params:
        outdir=lambda w, output: os.path.dirname(output[0]),
        config=os.path.join(workflow.basedir, "config", "multiqc_config.yaml"),
    shell:
        "multiqc --force --no-ai -c {params.config} --filename multiqc_report.html "
        "-o {params.outdir} "
        "{input.nanostats:q} {input.stats:q} > {log} 2>&1"
