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
            '(if [ -n "$(zcat {input.bed} | head -c 1)" ]; then '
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

    # -------------------------------------------------------------------------
    # Methylartist (Cheetham et al. 2022) plots, as in Gerdes et al. 2022
    # Fig. 4b (composite profiles of a TE family) and 4c (locus plots). Each
    # group (condition or sample, methylation: methylartist: group_by) gets one
    # BAM with only the reads needed for the plot.
    # -------------------------------------------------------------------------
    rule methylartist_family:
        """
        Full-length copies of a TE subfamily, or of the subfamilies <entry>_*
        (at least min_consensus_fraction of their consensus covered), and the
        consensus to align them to: see te_full_length_copies.py.
        """
        input:
            rmsk=RMSK_BED,
            out=(
                ["resources/genome/repeatmasker/genome.fa.out"]
                if GENOME.get("rmsk") == "build"
                else []
            ),
            te=TE_FA,
            fai=f"{TE_FA}.fai",
        output:
            bed="results/methylation/methylartist/composite/{family}/copies.bed",
            tsv="results/methylation/methylartist/composite/{family}/copies.tsv",
            fa="results/methylation/methylartist/composite/{family}/consensus.fa",
        log:
            "logs/methylation/methylartist_family_{family}.log",
        wildcard_constraints:
            family="|".join(re.escape(f) for f in MA_FAMILIES),
        conda:
            "../envs/python.yaml"
        params:
            script=f"{SCRIPTS}/te_full_length_copies.py",
            out=lambda w, input: f"--rmsk-out {input.out[0]}" if input.out else "",
            fraction=MA["min_consensus_fraction"],
        shell:
            "python {params.script} --entry {wildcards.family:q} "
            "--te-fasta {input.te} --rmsk-bed {input.rmsk} {params.out} "
            "--min-consensus-fraction {params.fraction} --bed {output.bed} "
            "--tsv {output.tsv} --fasta {output.fa} > {log} 2>&1"

    rule methylartist_composite_bam:
        """Reads of one group over the copies of one TE family."""
        input:
            bams=lambda w: expand("results/align/{s}.bam", s=MA_GROUPS[w.group]),
            bais=lambda w: expand("results/align/{s}.bam.bai", s=MA_GROUPS[w.group]),
            bed="results/methylation/methylartist/composite/{family}/copies.bed",
        output:
            bam="results/methylation/methylartist/composite/{family}/bams/{group}.bam",
            bai="results/methylation/methylartist/composite/{family}/bams/{group}.bam.bai",
        log:
            "logs/methylation/methylartist_composite_bam_{family}_{group}.log",
        wildcard_constraints:
            family="|".join(re.escape(f) for f in MA_FAMILIES),
            group="|".join(re.escape(g) for g in MA_GROUPS),
        conda:
            "../envs/methylartist.yaml"
        threads: 2
        shell:
            # samtools merge fails on an empty region list: write the header only
            "(if [ -s {input.bed} ]; then "
            "samtools merge -f -@ {threads} -L {input.bed} -o {output.bam} {input.bams}; "
            "else samtools view -H -b -o {output.bam} {input.bams[0]}; fi && "
            "samtools index {output.bam}) > {log} 2>&1"

    rule methylartist_composite:
        """Per-copy mCpG profiles of one TE subfamily (methylartist composite)."""
        input:
            bams=expand(
                "results/methylation/methylartist/composite/{{family}}/bams/{group}.bam",
                group=MA_GROUPS,
            ),
            bais=expand(
                "results/methylation/methylartist/composite/{{family}}/bams/{group}.bam.bai",
                group=MA_GROUPS,
            ),
            bed="results/methylation/methylartist/composite/{family}/copies.bed",
            fa="results/methylation/methylartist/composite/{family}/consensus.fa",
            ref=GENOME_FA,
            fai=GENOME_FAI,
        output:
            "results/methylation/methylartist/composite/{family}/profiles.tsv.gz",
        log:
            "logs/methylation/methylartist_composite_{family}.log",
        wildcard_constraints:
            family="|".join(re.escape(f) for f in MA_FAMILIES),
        conda:
            "../envs/methylartist.yaml"
        threads: 4
        params:
            script=f"{SCRIPTS}/methylartist_composite.sh",
            ma=MA,
        shell:
            "bash {params.script} {output} {input.bed} {input.fa} {input.ref} "
            "{threads} {params.ma[min_consensus_fraction]} {params.ma[min_calls]} "
            "{input.bams} > {log} 2>&1"

    rule methylartist_composite_figure:
        """
        Composite profiles as in Gerdes et al. 2022 Fig. 4b: a column per TE
        subfamily, a panel per group.
        """
        input:
            profiles=expand(
                "results/methylation/methylartist/composite/{family}/profiles.tsv.gz",
                family=MA_FAMILIES,
            ),
            consensus=expand(
                "results/methylation/methylartist/composite/{family}/consensus.fa",
                family=MA_FAMILIES,
            ),
            copies=expand(
                "results/methylation/methylartist/composite/{family}/copies.tsv",
                family=MA_FAMILIES,
            ),
        output:
            "results/plots/methylartist/composite.pdf",
        log:
            "logs/methylation/methylartist_composite_figure.log",
        conda:
            "../envs/python.yaml"
        params:
            script=f"{SCRIPTS}/methylartist_composite_figure.py",
            families=MA_FAMILIES,
            groups=list(MA_GROUPS),
            ma=MA,
        shell:
            "python {params.script} --families {params.families:q} "
            "--profiles {input.profiles} --consensus {input.consensus} "
            "--copies {input.copies} "
            "--groups {params.groups:q} --max-elements {params.ma[max_elements]} "
            "--meanplot-cutoff {params.ma[meanplot_cutoff]} --out {output} "
            "> {log} 2>&1"

    rule methylartist_locus_bam:
        """Reads of one group in one region."""
        input:
            bams=lambda w: expand("results/align/{s}.bam", s=MA_GROUPS[w.group]),
            bais=lambda w: expand("results/align/{s}.bam.bai", s=MA_GROUPS[w.group]),
        output:
            bam="results/methylation/methylartist/locus/{region}/bams/{group}.bam",
            bai="results/methylation/methylartist/locus/{region}/bams/{group}.bam.bai",
        log:
            "logs/methylation/methylartist_locus_bam_{region}_{group}.log",
        wildcard_constraints:
            region="|".join(re.escape(r) for r in MA_REGIONS),
            group="|".join(re.escape(g) for g in MA_GROUPS),
        conda:
            "../envs/methylartist.yaml"
        params:
            interval=lambda w: MA_REGIONS[w.region]["interval"],
        shell:
            "(samtools merge -f -R {params.interval} -o {output.bam} {input.bams} && "
            "samtools index {output.bam}) > {log} 2>&1"

    rule methylartist_locus_tes:
        """Reference TE copies in one region, as a Methylartist BED track."""
        input:
            "resources/genome/rmsk.sorted.bed",
        output:
            "results/methylation/methylartist/locus/{region}/tes.bed",
        log:
            "logs/methylation/methylartist_locus_tes_{region}.log",
        wildcard_constraints:
            region="|".join(re.escape(r) for r in MA_REGIONS),
        conda:
            "../envs/methylartist.yaml"
        params:
            chrom=lambda w: MA_REGIONS[w.region]["interval"].split(":")[0],
            start=lambda w: MA_REGIONS[w.region]["interval"].split(":")[1].split("-")[0],
            end=lambda w: MA_REGIONS[w.region]["interval"].split("-")[-1],
        shell:
            # BED3+3: chrom, start, end, label, strand, colour
            "awk -v c={params.chrom} -v s={params.start} -v e={params.end} "
            '\'BEGIN {{OFS = "\\t"}} $1 == c && $3 > s && $2 < e '
            '{{print $1, $2, $3, $4, $6, "#808080"}}\' {input} > {output} 2> {log}'

    if GENES_GTF:

        rule genes_gtf_tabix:
            """Genes for Methylartist locus plots: sorted, bgzipped, tabix-indexed."""
            input:
                GENES_GTF,
            output:
                gtf="resources/genome/genes.sorted.gtf.gz",
                tbi="resources/genome/genes.sorted.gtf.gz.tbi",
            log:
                "logs/resources/genes_gtf_tabix.log",
            conda:
                "../envs/methylartist.yaml"
            shell:
                "((grep -v '^#' {input} || true) | LC_ALL=C sort -k1,1 -k4,4n -S 2G "
                "| bgzip > {output.gtf} && tabix -p gff {output.gtf}) > {log} 2>&1"

    rule methylartist_locus:
        input:
            bams=expand(
                "results/methylation/methylartist/locus/{{region}}/bams/{group}.bam",
                group=MA_GROUPS,
            ),
            bais=expand(
                "results/methylation/methylartist/locus/{{region}}/bams/{group}.bam.bai",
                group=MA_GROUPS,
            ),
            tes="results/methylation/methylartist/locus/{region}/tes.bed",
            gtf=["resources/genome/genes.sorted.gtf.gz"] if GENES_GTF else [],
            tbi=["resources/genome/genes.sorted.gtf.gz.tbi"] if GENES_GTF else [],
            ref=GENOME_FA,
            fai=GENOME_FAI,
        output:
            "results/plots/methylartist/locus_{region}.pdf",
        log:
            "logs/methylation/methylartist_locus_{region}.log",
        wildcard_constraints:
            region="|".join(re.escape(r) for r in MA_REGIONS),
        conda:
            "../envs/methylartist.yaml"
        params:
            interval=lambda w: MA_REGIONS[w.region]["interval"],
            script=f"{SCRIPTS}/methylartist_locus.sh",
            # quoted here: Snakemake's :q drops empty strings, which would
            # shift the wrapper's positional arguments
            gtf=lambda w, input: shlex.quote(input.gtf[0] if input.gtf else ""),
            highlight=lambda w: shlex.quote(MA_REGIONS[w.region]["highlight"] or ""),
        shell:
            "bash {params.script} {output} {params.interval:q} {input.ref} "
            "{input.tes} {params.highlight} {params.gtf} {input.bams} > {log} 2>&1"
