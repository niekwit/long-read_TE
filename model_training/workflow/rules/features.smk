rule cluster_features:
    """Features of every LOCATE candidate cluster (patched LOCATE, no models)."""
    input:
        build="resources/locate_features/build.done",
        bam="results/datasets/{ds}/reads.bam",
        bai="results/datasets/{ds}/reads.bam.bai",
        ref=REF["fasta"],
        te=REF["te_fasta"],
        te_class=REF["te_class"],
        rmsk=REF["rmsk"],
        gap=REF["gap"],
        blacklist=REF["blacklist"] or [],
    output:
        "results/datasets/{ds}/features.tsv.gz",
    log:
        "logs/datasets/{ds}/features.log",
    conda:
        "../envs/locate_train.yaml"
    threads: config["locate"]["threads"]
    params:
        lib="resources/locate_features/lib",
        outdir=lambda w: f"results/datasets/{w.ds}/locate",
        blacklist=lambda w, input: (
            f"-B {os.path.abspath(input.blacklist)}" if input.blacklist else ""
        ),
        extra=config["locate"]["extra"],
    shell:
        # Models are not loaded in features-only mode, but LOCATE checks that
        # the -H/-L paths exist, so any directory will do. The tunable lets
        # autogluon's old torch load on glibc >= 2.41.
        "(export LOCATE_FEATURES_ONLY=1 GLIBC_TUNABLES=glibc.rtld.execstack=2 "
        "PYTHONPATH=$(realpath {params.lib}); "
        "python -c 'import sys; from LOCATE.Main import main; sys.argv[0] = \"locate\"; main()' "
        "-b $(realpath {input.bam}) -R $(realpath {input.ref}) "
        "-T $(realpath {input.te}) -C $(realpath {input.te_class}) "
        "-r $(realpath {input.rmsk}) -g $(realpath {input.gap}) {params.blacklist} "
        "-H $(realpath {params.lib}) -L $(realpath {params.lib}) "
        "-t {threads} {params.extra} -o {params.outdir} && "
        "awk 'FNR > 1 || NR == 1' {params.outdir}/tmp_build/features_*.tsv "
        "| gzip > {output} && rm -rf {params.outdir}) > {log} 2>&1"


rule label_clusters:
    input:
        features="results/datasets/{ds}/features.tsv.gz",
        truth="results/datasets/{ds}/truth.tsv",
    output:
        labels="results/labels/{ds}.tsv.gz",
        summary="results/labels/{ds}.summary.tsv",
    log:
        "logs/datasets/{ds}/label.log",
    conda:
        "../envs/locate_train.yaml"
    params:
        script=f"{SCRIPTS}/label_clusters.py",
        window=config["label"]["window"],
        population=SIM["population"],
        protocol=lambda w: DATASETS[w.ds][0],
        depth=lambda w: DATASETS[w.ds][1],
    shell:
        "python {params.script} --features {input.features} --truth {input.truth} "
        "--dataset {wildcards.ds} --protocol {params.protocol} --depth {params.depth} "
        "--window {params.window} --population {params.population} "
        "--out {output.labels} --summary {output.summary} > {log} 2>&1"


rule label_summary:
    input:
        expand("results/labels/{ds}.summary.tsv", ds=DATASETS),
    output:
        "results/labels/label_summary.tsv",
    log:
        "logs/label_summary.log",
    conda:
        "../envs/align.yaml"
    shell:
        "awk 'FNR > 1 || NR == 1' {input} > {output} 2> {log}"
