rule train_models:
    """Both AutoGluon models from the training replicates."""
    input:
        expand("results/labels/{ds}.tsv.gz", ds=TRAIN),
    output:
        high=directory(f"results/models/{NAME}_HighFreq"),
        low=directory(f"results/models/{NAME}_LowFreq"),
        summary="results/models/training_summary.tsv",
    log:
        "logs/train_models.log",
    conda:
        "../envs/locate_train.yaml"
    threads: config["train"]["threads"]
    params:
        script=f"{SCRIPTS}/train_models.py",
        t=config["train"],
    shell:
        "export GLIBC_TUNABLES=glibc.rtld.execstack=2; "
        "python {params.script} --labels {input} --out-high {output.high} "
        "--out-low {output.low} --summary {output.summary} "
        "--presets {params.t[presets]} --time-limit {params.t[time_limit]} "
        "--max-negatives-ratio {params.t[max_negatives_ratio]} "
        "--threads {threads} > {log} 2>&1"


rule evaluate_models:
    """Precision/recall of the new (and any comparison) models on hold-out data."""
    input:
        labels=expand("results/labels/{ds}.tsv.gz", ds=HOLDOUT),
        high=f"results/models/{NAME}_HighFreq",
        low=f"results/models/{NAME}_LowFreq",
        # comparison models are inputs, so replacing one re-runs the evaluation
        compare=[
            os.path.join(d, "predictor.pkl")
            for dirs in config["evaluate"]["compare"].values()
            for d in dirs
        ],
    output:
        tsv="results/evaluation/evaluation.tsv",
        pdf="results/evaluation/evaluation.pdf",
    log:
        "logs/evaluate_models.log",
    conda:
        "../envs/locate_train.yaml"
    threads: config["train"]["threads"]
    params:
        script=f"{SCRIPTS}/evaluate_models.py",
        models=lambda w, input: " ".join(
            [f"{NAME}:{input.high}:{input.low}"]
            + [f"{k}:{v[0]}:{v[1]}" for k, v in config["evaluate"]["compare"].items()]
        ),
    shell:
        "export GLIBC_TUNABLES=glibc.rtld.execstack=2; "
        "python {params.script} --labels {input.labels} --models {params.models} "
        "--out {output.tsv} --pdf {output.pdf} > {log} 2>&1"
