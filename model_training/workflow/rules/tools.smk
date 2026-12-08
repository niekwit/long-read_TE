rule simulator:
    """The LOCATE authors' simulator (Zenodo), patched and compiled."""
    output:
        touch("resources/simulator/build.done"),
    log:
        os.path.abspath("logs/tools/simulator.log"),
    conda:
        "../envs/simulation.yaml"
    params:
        url=ZENODO_SCRIPTS,
        patch=f"{PATCHES}/simulator_mouse.patch",
    shell:
        "(rm -rf resources/simulator/simulation && mkdir -p resources/simulator && "
        "cd resources/simulator && "
        "curl -fsSL --retry 5 {params.url:q} "
        "| tar -xz --strip-components=1 LOCATE-paper-custom-scripts/simulation && "
        "patch -p1 < {params.patch} && "
        "cd simulation && python setup.py build_ext -i) > {log} 2>&1"


rule locate_features_build:
    """LOCATE at the pinned commit, patched to write cluster features."""
    output:
        touch("resources/locate_features/build.done"),
    log:
        os.path.abspath("logs/tools/locate_features_build.log"),
    conda:
        "../envs/locate_train.yaml"
    params:
        repo=LOCATE_REPO,
        commit=LOCATE_COMMIT,
        patch=f"{PATCHES}/locate_features.patch",
    shell:
        "(rm -rf resources/locate_features/src resources/locate_features/lib && "
        "mkdir -p resources/locate_features && cd resources/locate_features && "
        "git clone -q {params.repo} src && cd src && git checkout -q {params.commit} && "
        "git apply {params.patch} && "
        "pip install --no-deps --no-build-isolation --target ../lib .) > {log} 2>&1"


rule te_library:
    """Upper-case TE FASTA + index (the simulator reads <te>.fai and only knows A/C/G/T/N)."""
    input:
        REF["te_fasta"],
    output:
        fa="resources/te.fa",
        fai="resources/te.fa.fai",
    log:
        "logs/tools/te_library.log",
    conda:
        "../envs/align.yaml"
    shell:
        "(awk '{{print (substr($0, 1, 1) == \">\") ? $0 : toupper($0)}}' {input} > {output.fa} && "
        "samtools faidx {output.fa}) > {log} 2>&1"
