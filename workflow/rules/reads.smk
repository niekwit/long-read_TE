rule download_run:
    """All FASTQ files of one ENA/SRA/DDBJ run, via the ENA API."""
    output:
        "resources/reads/{accession}.fastq.gz",
    log:
        "logs/reads/download_{accession}.log",
    conda:
        "../envs/python.yaml"
    resources:
        download=1,
    params:
        script=f"{SCRIPTS}/ena_fastq.py",
    shell:
        "python {params.script} {wildcards.accession} {output} > {log} 2>&1"
