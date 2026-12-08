rule define_dataset:
    """Insertions of one dataset: population genome definitions + ground truth."""
    input:
        sim="resources/simulator/build.done",
        te="resources/te.fa",
        te_fai="resources/te.fa.fai",
        fasta=REF["fasta"],
    output:
        truth="results/datasets/{ds}/truth.tsv",
    log:
        "logs/datasets/{ds}/define.log",
    conda:
        "../envs/simulation.yaml"
    params:
        script=f"{SCRIPTS}/define_dataset.py",
        sim_dir="resources/simulator/simulation",
        outdir=lambda w: f"results/datasets/{w.ds}/sim",
        contigs=CONTIGS,
        somatic=",".join(SIM["somatic_tes"]),
        # one seed per dataset, stable between runs
        seed=lambda w: list(DATASETS).index(w.ds) * 1000 + 1,
        s=SIM,
    shell:
        "python {params.script} --genome {input.fasta} --te-fasta {input.te} "
        "--contigs {params.contigs} --simulator {params.sim_dir} "
        "--outdir {params.outdir} --truth {output.truth} "
        "--species {params.s[species]} --somatic-tes {params.somatic:q} "
        "--population {params.s[population]} "
        "--sub-population {params.s[sub_population]} "
        "--germline-count {params.s[germline_count]} "
        "--avg-somatic-count {params.s[avg_somatic_count]} "
        "--min-distance {params.s[min_distance]} --trunc-prob {params.s[trunc_prob]} "
        "--nest-prob {params.s[nest_prob]} --divergence {params.s[divergence]} "
        "--seed {params.seed} > {log} 2>&1"


rule simulate_reads:
    """Long reads of one chromosome of one dataset."""
    input:
        truth="results/datasets/{ds}/truth.tsv",
        te="resources/te.fa",
    output:
        temp("results/datasets/{ds}/reads/{contig}.fa.gz"),
    log:
        "logs/datasets/{ds}/simulate_{contig}.log",
    conda:
        "../envs/simulation.yaml"
    params:
        script=f"{SCRIPTS}/simulate_reads.py",
        sim_dir="resources/simulator/simulation",
        contig_dir=lambda w: f"results/datasets/{w.ds}/sim/{w.contig}",
        protocol=lambda w: DATASETS[w.ds][0],
        depth=lambda w: DATASETS[w.ds][1],
        mean_length=lambda w: MEAN_READ_LENGTH[DATASETS[w.ds][0]],
        s=SIM,
    shell:
        "python {params.script} --contig-dir {params.contig_dir} "
        "--contig {wildcards.contig} --simulator {params.sim_dir} --te-fasta {input.te} "
        "--population {params.s[population]} --sub-population {params.s[sub_population]} "
        "--depth {params.depth} --protocol {params.protocol} "
        "--mean-length {params.mean_length} --min-length {params.s[tgs_min_length]} "
        "--max-length {params.s[tgs_max_length]} --out {output} > {log} 2>&1"


rule align:
    input:
        reads=expand("results/datasets/{{ds}}/reads/{contig}.fa.gz", contig=CONTIGS),
        ref=REF["fasta"],
    output:
        bam=temp("results/datasets/{ds}/reads.bam"),
        bai=temp("results/datasets/{ds}/reads.bam.bai"),
    log:
        "logs/datasets/{ds}/align.log",
    conda:
        "../envs/align.yaml"
    threads: config["align"]["threads"]
    params:
        preset=lambda w: config["align"]["presets"][DATASETS[w.ds][0]],
    shell:
        "(zcat {input.reads} "
        "| minimap2 -a -Y -x {params.preset} -t {threads} {input.ref} - "
        "| samtools sort -@ {threads} -m 2G -T {output.bam}.tmp -o {output.bam} - "
        "&& samtools index {output.bam}) > {log} 2>&1"
