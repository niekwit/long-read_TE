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


rule caller_consensus:
    """Match each sample's LOCATE PASS calls with the second callers' calls."""
    input:
        calls="results/insertions/all_calls.tsv",
        vcf=(
            expand("results/steller/{sample}/{sample}.vcf", sample=SAMPLES)
            if STELLER_RUN
            else []
        ),
        tldr="results/tldr/calls.tsv" if TLDR_RUN else [],
        te_class=TE_CLASS,
    output:
        calls="results/insertions/caller_consensus.tsv",
        summary="results/insertions/caller_concordance.tsv",
    log:
        "logs/insertions/caller_consensus.log",
    conda:
        "../envs/python.yaml"
    params:
        script=f"{SCRIPTS}/caller_consensus.py",
        samples=[f"{s}:{CSV.loc[s, 'condition']}" for s in SAMPLES],
        steller=(
            "--steller "
            + " ".join(f"{s}:results/steller/{s}/{s}.vcf" for s in SAMPLES)
            if STELLER_RUN
            else ""
        ),
        tldr=lambda w, input: f"--tldr {input.tldr}" if input.tldr else "",
        cfg=config["compare"],
        sr=STELLER["sr"],
        tldr_min_reads=TLDR["min_reads"],
    shell:
        "python {params.script} --locate {input.calls} --samples {params.samples} "
        "{params.steller} {params.tldr} --te-class {input.te_class} "
        "--max-dist {params.cfg[max_dist]} --match {params.cfg[match]} "
        "--steller-sr {params.sr} --tldr-min-reads {params.tldr_min_reads} "
        "--out-calls {output.calls} --out-summary {output.summary} > {log} 2>&1"
