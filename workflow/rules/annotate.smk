if config["annotation"]["run"]:

    rule annotate_sites:
        """Genomic context (promoter/exon/intron/intergenic) and genes of each site."""
        input:
            sites="results/insertions/sites.tsv",
            gtf=GENES_GTF,
        output:
            tsv="results/insertions/sites_annotated.tsv",
            pdf="results/plots/genomic_context.pdf",
        log:
            "logs/insertions/annotate_sites.log",
        conda:
            "../envs/python.yaml"
        params:
            script=f"{SCRIPTS}/annotate_sites.py",
            up=config["annotation"]["promoter"][0],
            down=config["annotation"]["promoter"][1],
        shell:
            "python {params.script} --sites {input.sites} --gtf {input.gtf} "
            "--upstream {params.up} --downstream {params.down} "
            "--out {output.tsv} --pdf {output.pdf} > {log} 2>&1"

    rule igv_slices:
        """BAM slices of every sample around each sample-specific insertion."""
        input:
            specific="results/insertions/sample_specific.tsv",
            bam=expand("results/align/{sample}.bam", sample=SAMPLES),
            bai=expand("results/align/{sample}.bam.bai", sample=SAMPLES),
        output:
            directory("results/igv"),
        log:
            "logs/insertions/igv_slices.log",
        conda:
            "../envs/python.yaml"
        params:
            script=f"{SCRIPTS}/igv_slices.py",
            flank=config["annotation"]["igv_flank"],
        shell:
            "python {params.script} --specific {input.specific} --bams {input.bam} "
            "--flank {params.flank} --outdir {output} > {log} 2>&1"
