if METH_RUN:

    rule modkit_pileup:
        """Per-CpG methylation (both strands combined) from the MM/ML tags."""
        input:
            bam="results/align/{sample}.bam",
            bai="results/align/{sample}.bam.bai",
            ref=GENOME_FA,
            fai=GENOME_FAI,
        output:
            bed="results/methylation/{sample}.cpg.bed.gz",
            tbi="results/methylation/{sample}.cpg.bed.gz.tbi",
        log:
            "logs/methylation/modkit_pileup_{sample}.log",
        conda:
            "../envs/methylation.yaml"
        threads: METH["threads"]
        params:
            mods="--combine-mods" if METH["combine_5hmc"] else "",
            # without --combine-mods, keep only the 5mC rows (5hmC rows have
            # the same valid coverage, so summing both would double it)
            code="" if METH["combine_5hmc"] else "m",
            extra=METH["pileup_extra"],
            tmp=lambda w: f"results/methylation/{w.sample}.cpg.tmp.bed",
        shell:
            "(modkit pileup {input.bam} {params.tmp} --ref {input.ref} --cpg "
            "--combine-strands {params.mods} -t {threads} {params.extra} && "
            "awk -v code='{params.code}' -F '\\t' 'code == \"\" || $4 == code' {params.tmp} "
            "| LC_ALL=C sort -k1,1 -k2,2n -S 2G | bgzip -@ {threads} > {output.bed} && "
            "tabix -p bed {output.bed} && rm {params.tmp}) > {log} 2>&1"

    rule rmsk_sorted:
        input:
            RMSK_BED,
        output:
            "resources/genome/rmsk.sorted.bed",
        log:
            "logs/resources/rmsk_sorted.log",
        conda:
            "../envs/methylation.yaml"
        shell:
            "(cut -f 1-6 {input} | LC_ALL=C sort -k1,1 -k2,2n -S 2G > {output}) 2> {log}"

    rule te_element_methylation:
        """Methylated and valid CpG calls summed over each reference TE copy."""
        input:
            rmsk="resources/genome/rmsk.sorted.bed",
            bed="results/methylation/{sample}.cpg.bed.gz",
        output:
            "results/methylation/{sample}.te_elements.tsv.gz",
        log:
            "logs/methylation/te_element_methylation_{sample}.log",
        conda:
            "../envs/methylation.yaml"
        shell:
            # columns: chrom start end name score strand n_cpg n_valid n_mod.
            # bedtools map fails on an empty pileup (e.g. only 5hmC calls with
            # combine_5hmc: false), so then write what it gives for no overlap.
            "(if [ -n \"$(zcat {input.bed} | head -c 1)\" ]; then "
            "bedtools map -a {input.rmsk} -b {input.bed} -c 10,10,12 -o count,sum,sum; "
            "else awk -v OFS='\\t' '{{print $0, 0, \".\", \".\"}}' {input.rmsk}; fi "
            "| gzip > {output}) 2> {log}"

    rule methylation_summary:
        input:
            elements=expand(
                "results/methylation/{sample}.te_elements.tsv.gz", sample=METH_SAMPLES
            ),
            beds=expand("results/methylation/{sample}.cpg.bed.gz", sample=METH_SAMPLES),
            tbis=expand(
                "results/methylation/{sample}.cpg.bed.gz.tbi", sample=METH_SAMPLES
            ),
            te_class=TE_CLASS,
            sites="results/insertions/sites.tsv",
        output:
            family="results/methylation/te_family_methylation.tsv",
            flank="results/methylation/flank_profiles.tsv",
            pdf="results/plots/methylation.pdf",
            diff=(["results/methylation/diff_methylated_TEs.tsv"] if DIFF_RUN else []),
        log:
            "logs/methylation/methylation_summary.log",
        conda:
            "../envs/python.yaml"
        params:
            script=f"{SCRIPTS}/methylation_summary.py",
            samples=" ".join(f"{s}:{CSV.loc[s, 'condition']}" for s in METH_SAMPLES),
            diff=lambda w, output: (
                f"--diff-out {output.diff[0]} "
                f"--condition-a {METH['diff']['condition_a']} "
                f"--condition-b {METH['diff']['condition_b']} "
                f"--diff-min-cov {METH['diff']['min_cov']} "
                f"--alpha {METH['diff']['alpha']}"
                if DIFF_RUN
                else ""
            ),
            m=METH,
        shell:
            "python {params.script} --samples {params.samples} "
            "--elements {input.elements} --beds {input.beds} "
            "--te-class {input.te_class} --sites {input.sites} "
            "--min-cov {params.m[min_cov]} --flank {params.m[flank]} "
            "--bin {params.m[bin]} --top-families {params.m[top_families]} "
            "{params.diff} --family-out {output.family} --flank-out {output.flank} "
            "--pdf {output.pdf} > {log} 2>&1"
