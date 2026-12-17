rule tldr_te_library:
    """
    TE library with TLDR's 'Superfamily:Subfamily' headers: the workflow's
    library (class as superfamily), or tldr: te_fasta as given.
    """
    input:
        **(
            {"tldr_fa": "resources/genome/tldr_te_source.fa"}
            if "tldr_te_source.fa" in STAGED
            else {"te": TE_FA, "te_class": TE_CLASS}
        ),
    output:
        "resources/genome/tldr_te.fa",
    log:
        "logs/tldr/te_library.log",
    conda:
        "../envs/python.yaml"
    params:
        script=f"{SCRIPTS}/make_tldr_library.py",
        args=lambda w, input: (
            f"--tldr-fasta {input.tldr_fa}"
            if "tldr_fa" in input.keys()
            else f"--te-fasta {input.te} --te-class {input.te_class}"
        ),
    shell:
        "python {params.script} {params.args} --out {output} > {log} 2>&1"


rule tldr_known_insertions:
    """
    TLDR's -n needs a sorted, bgzipped and tabix-indexed BED. The staged BED
    has no header lines (stage_file.py), and may be empty.
    """
    input:
        KNOWN_BED or [],
    output:
        bed="results/tldr/known_insertions.bed.gz",
        tbi="results/tldr/known_insertions.bed.gz.tbi",
    log:
        "logs/tldr/known_insertions.log",
    conda:
        "../envs/tldr.yaml"
    shell:
        "(sort -k1,1 -k2,2n {input} | bgzip > {output.bed} && "
        "tabix -p bed {output.bed}) > {log} 2>&1"


rule tldr:
    """
    Second, independent caller: TLDR (Ewing et al. 2020), as Gerdes et al. 2022
    ran it: all BAMs in one run, so each call lists its supporting reads per
    sample. It writes temporary files into the current directory, so it runs
    inside results/tldr/.
    """
    input:
        bams=expand("results/align/{sample}.bam", sample=SAMPLES),
        bais=expand("results/align/{sample}.bam.bai", sample=SAMPLES),
        ref=GENOME_FA,
        fai=GENOME_FAI,
        te="resources/genome/tldr_te.fa",
        known="results/tldr/known_insertions.bed.gz" if KNOWN_BED else [],
        known_tbi="results/tldr/known_insertions.bed.gz.tbi" if KNOWN_BED else [],
    output:
        table="results/tldr/tldr.table.txt",
    log:
        "logs/tldr/tldr.log",
    benchmark:
        "benchmarks/tldr/tldr.tsv"
    conda:
        "../envs/tldr.yaml"
    threads: TLDR["threads"]
    resources:
        mem_mb=TLDR["mem_mb"],
    params:
        # relative to results/tldr: TLDR splits -b at commas, so a comma in an
        # absolute path (the working directory) would break the list
        bams=lambda w, input: ",".join(
            os.path.relpath(b, "results/tldr") for b in input.bams
        ),
        known=lambda w, input: (
            f"-n {shlex.quote(os.path.abspath(input.known))}" if input.known else ""
        ),
        cluster=(
            f"--max_cluster_size {TLDR['max_cluster_size']}"
            if TLDR["max_cluster_size"]
            else ""
        ),
        cfg=TLDR,
    shell:
        # The env's own tldr (no other one found on PATH, e.g. a pip --user
        # install in ~/.local/bin), its tools first and no user site-packages.
        'tldr="${{CONDA_PREFIX:-}}/bin/tldr"; [ -x "$tldr" ] || '
        "{{ echo 'tldr is not installed in the conda env' >&2; exit 1; }}; "
        'export PYTHONNOUSERSITE=1 PATH="$CONDA_PREFIX/bin:$PATH"; '
        "log=$(realpath -m {log:q}); ref=$(realpath {input.ref:q}); "
        "te=$(realpath {input.te:q}); "
        "cd results/tldr && "
        '"$tldr" -b {params.bams:q} -e "$te" -r "$ref" {params.known} -p {threads} '
        "-m {params.cfg[min_reads]} --embed_minreads {params.cfg[embed_min_reads]} "
        "--min_te_len {params.cfg[min_te_len]} --max_te_len {params.cfg[max_te_len]} "
        '{params.cluster} {params.cfg[extra]} -o tldr > "$log" 2>&1'


rule tldr_calls:
    """One row per TLDR call and sample, with the TE class and the kept flag."""
    input:
        table="results/tldr/tldr.table.txt",
        te_class=TE_CLASS,
    output:
        "results/tldr/calls.tsv",
    log:
        "logs/tldr/calls.log",
    conda:
        "../envs/python.yaml"
    params:
        script=f"{SCRIPTS}/tldr_calls.py",
        samples=[f"{s}:{CSV.loc[s, 'condition']}" for s in SAMPLES],
        keep=TLDR["keep"],
    shell:
        "python {params.script} --table {input.table} --samples {params.samples} "
        "--te-class {input.te_class} --keep {params.keep} --out {output} > {log} 2>&1"
