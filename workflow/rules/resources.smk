rule download_bundle:
    """LOCATE's published annotation + model bundle for one genome."""
    output:
        fasta=f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}_no_alt.fa",
        te_fasta=f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}.transposon.fa",
        te_class=f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}.transposon.class",
        rmsk=f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}.rmsk.bed",
        gap=f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}.gap.bed",
        blacklist=f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}.blacklist.bed",
        high=directory(f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}_HighFreq"),
        low=directory(f"{BUNDLE_DIR}/{{bundle}}/{{bundle}}_LowFreq"),
    log:
        "logs/resources/download_bundle_{bundle}.log",
    conda:
        "../envs/align.yaml"
    resources:
        download=1,
    params:
        url=lambda w: BUNDLE_URL.format(bundle=w.bundle),
        # the tarball holds one <bundle>/ directory
        outdir=lambda w, output: os.path.dirname(os.path.dirname(output.fasta)),
    shell:
        "(mkdir -p {params.outdir} && "
        "curl -fsSL --retry 5 --retry-delay 10 {params.url} "
        "| tar -xz -C {params.outdir}) > {log} 2>&1"


rule stage_file:
    """Copy, download and/or decompress a configured resource file."""
    input:
        lambda w: [] if is_remote(STAGED[w.file]) else [STAGED[w.file]],
    output:
        "resources/genome/{file}",
    log:
        "logs/resources/stage_{file}.log",
    wildcard_constraints:
        file="|".join(re.escape(f) for f in STAGED) if STAGED else "^$",
    conda:
        "../envs/python.yaml"
    params:
        src=lambda w: STAGED[w.file],
        bed=lambda w: "--bed" if w.file.endswith(".bed") else "",
        script=f"{SCRIPTS}/stage_file.py",
    shell:
        "python {params.script} {params.bed} {params.src:q} {output} > {log} 2>&1"


rule faidx:
    input:
        "resources/genome/{name}.fa",
    output:
        "resources/genome/{name}.fa.fai",
    log:
        "logs/resources/faidx_{name}.log",
    conda:
        "../envs/python.yaml"
    shell:
        "samtools faidx {input} > {log} 2>&1"


rule prepare_te_library:
    """TE FASTA with plain names, and a class file in the same order."""
    input:
        fasta="resources/genome/te_source.fa",
        cls=(
            []
            if "te_source.class" not in STAGED
            else "resources/genome/te_source.class"
        ),
    output:
        fasta=TE_FA,
        cls=TE_CLASS,
    log:
        "logs/resources/prepare_te_library.log",
    conda:
        "../envs/python.yaml"
    params:
        cls=lambda w, input: f"--class-file {input.cls}" if input.cls else "",
        script=f"{SCRIPTS}/prepare_te_library.py",
    shell:
        "python {params.script} --fasta {input.fasta} {params.cls} "
        "--out-fasta {output.fasta} --out-class {output.cls} > {log} 2>&1"


if "gap.bed" not in STAGED:

    rule make_gap_bed:
        """Gaps = runs of N in the genome, including leading ones (LOCATE needs a 4-column BED)."""
        input:
            GENOME_FA,
        output:
            GAP_BED,
        log:
            "logs/resources/make_gap_bed.log",
        conda:
            "../envs/python.yaml"
        shell:
            "(seqtk gap -l 1 {input} | awk -v OFS='\\t' '{{print $1, $2, $3, \"N\"}}' "
            "> {output}) 2> {log}"


if GENOME.get("rmsk") == "build":

    rule repeatmasker:
        """Annotate reference TE copies with the TE library (slow for large genomes)."""
        input:
            genome=GENOME_FA,
            lib=TE_FA,
        output:
            out="resources/genome/repeatmasker/genome.fa.out",
        log:
            "logs/resources/repeatmasker.log",
        benchmark:
            "benchmarks/resources/repeatmasker.tsv"
        conda:
            "../envs/repeatmasker.yaml"
        threads: 32
        params:
            outdir="resources/genome/repeatmasker",
            # each RepeatMasker job runs 4 rmblast threads
            pa=lambda w, threads: max(1, threads // 4),
        # FAMDB_DIR="": the bioconda RepeatMasker points FAMDB_DIR at a FamDB
        # install without its *.h5 database, and then runs "famdb.py info" even
        # with -lib, which fails. -lib needs no FamDB.
        shell:
            "(FAMDB_DIR='' RepeatMasker -lib {input.lib} -pa {params.pa} -nolow -norna -no_is "
            "-dir {params.outdir} {input.genome} && "
            "rm -f {params.outdir}/genome.fa.masked {params.outdir}/genome.fa.cat.gz) "
            "> {log} 2>&1"

    rule rmsk_bed:
        input:
            "resources/genome/repeatmasker/genome.fa.out",
        output:
            "resources/genome/rmsk.bed",
        log:
            "logs/resources/rmsk_bed.log",
        conda:
            "../envs/python.yaml"
        params:
            script=f"{SCRIPTS}/rmsk_out_to_bed.py",
        shell:
            "python {params.script} {input} {output} > {log} 2>&1"
