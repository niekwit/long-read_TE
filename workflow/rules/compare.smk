rule merge_calls:
    """
    Pool the LOCATE calls of all samples, merge them into sites and find
    sample-specific insertions.
    """
    input:
        tsv=expand("results/locate/{sample}/result.tsv", sample=SAMPLES),
        bam=expand("results/align/{sample}.bam", sample=SAMPLES),
        bai=expand("results/align/{sample}.bam.bai", sample=SAMPLES),
        known=KNOWN_BED or [],
    output:
        calls="results/insertions/all_calls.tsv",
        sites="results/insertions/sites.tsv",
        specific="results/insertions/sample_specific.tsv",
    log:
        "logs/insertions/merge_calls.log",
    conda:
        "../envs/python.yaml"
    params:
        script=f"{SCRIPTS}/merge_calls.py",
        samples=" ".join(
            f"{s}:{CSV.loc[s, 'condition']}:results/locate/{s}/result.tsv:results/align/{s}.bam"
            for s in SAMPLES
        ),
        reference=" ".join(config["compare"].get("reference_conditions", [])),
        known=lambda w, input: f"--known {input.known}" if input.known else "",
        cfg=config["compare"],
    shell:
        "python {params.script} --samples {params.samples} "
        "--max-dist {params.cfg[max_dist]} --match {params.cfg[match]} "
        "--min-depth {params.cfg[min_depth]} --min-mapq {params.cfg[min_mapq]} "
        "--reference-conditions {params.reference} "
        "{params.known} --known-window {params.cfg[known_window]} "
        "--out-calls {output.calls} --out-sites {output.sites} "
        "--out-specific {output.specific} > {log} 2>&1"


rule summarise_insertions:
    input:
        calls="results/insertions/all_calls.tsv",
        specific="results/insertions/sample_specific.tsv",
    output:
        by_class="results/insertions/summary_by_class.tsv",
        by_family="results/insertions/summary_by_family.tsv",
        specific="results/insertions/summary_sample_specific.tsv",
        pdf="results/plots/insertions.pdf",
    log:
        "logs/insertions/summarise_insertions.log",
    conda:
        "../envs/python.yaml"
    params:
        script=f"{SCRIPTS}/summarise_insertions.py",
        top=config.get("plots", {}).get("top_families", 20),
        title=GENOME["name"],
        samples=[f"{s}:{CSV.loc[s, 'condition']}" for s in SAMPLES],
    shell:
        "python {params.script} --calls {input.calls} --specific {input.specific} "
        "--samples {params.samples} "
        "--top-families {params.top} --title {params.title:q} "
        "--out-class {output.by_class} --out-family {output.by_family} "
        "--out-specific {output.specific} --pdf {output.pdf} > {log} 2>&1"
