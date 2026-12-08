# Training LOCATE models for a new genome (e.g. mouse)

LOCATE filters its candidate insertions with two AutoGluon models:

- a **high-frequency** model, for clusters supported by several reads (germline insertions);
- a **low-frequency** model, for single-read clusters (somatic or mosaic insertions).

Its authors publish models only for **GRCh38, Dm6 and IRGSPv1**. For any other genome, the main workflow can borrow one of these (`genome: models_bundle: GRCh38`). The models score read and alignment features (depth, clipping, mapping quality, divergence, background read length), not sequence, so borrowed models run. They were trained on a different genome, though: different repeat content, a different mappability landscape and different TE families. Their precision and recall on mouse are unknown.

This folder is a separate Snakemake workflow that trains both models for your genome. It follows the authors' training procedure, using their simulator, the same features and the same AutoGluon version. It reports how the new models and the borrowed ones score on held-out simulated data, so you can decide which to use.

## How it works

```
reference genome + TE library (the main workflow's resources/genome/)
  │
  ├─ 1. define_dataset   population genomes: germline + somatic TE insertions
  │                      on the chosen chromosomes (authors' simulator)       → truth.tsv
  ├─ 2. simulate_reads   long reads per protocol (ont / ccs / clr) and depth
  ├─ 3. align            minimap2 -a -Y (as for calling)
  ├─ 4. cluster_features patched LOCATE: run up to clustering and write the
  │                      features of every candidate cluster                   → features.tsv.gz
  ├─ 5. label_clusters   true positive = within 50 bp of a simulated insertion
  ├─ 6. train_models     AutoGluon 1.0.0 on the training replicates           → <name>_HighFreq/, <name>_LowFreq/
  └─ 7. evaluate_models  precision / recall / F1 / PR curves on held-out
                         replicates, for the new and any comparison models    → evaluation.tsv/.pdf
```

Details that match LOCATE's own behaviour:

- **Which model sees which cluster.** Clusters with several supporting reads (`cltType 0`) train the high-frequency model. Single-read clusters (`cltType 1/2`) train the low-frequency model. Only clusters LOCATE would actually score are used: `teAlignedFrac ≥ 0.8` and not blacklisted.
- **Features.** Each model uses the feature set of the published models (19 high-frequency, 17 low-frequency features). The trained models therefore plug straight into LOCATE 1.0.0.
- **Background features.** `bgDepth`, `bgDiv` and `bgReadLen` are computed by LOCATE from the **longest chromosome** only. That is why the longest chromosome (chr1 in mouse) must be one of the simulated `contigs`; the workflow checks this.
- **Calling rule.** In evaluation, a cluster is called if `probability > 0.5` and `numSeg < 10`, as in LOCATE.

### Where this differs from the authors' scripts

The authors' scripts are in Zenodo [10.5281/zenodo.15723831](https://doi.org/10.5281/zenodo.15723831). This workflow differs from them in these ways:

| Authors | Here | Why |
|---|---|---|
| Somatic TEs are hard-coded indices into the fly/human TE library | `simulation: somatic_tes` takes TE names (patch to the simulator) | works with any library |
| Germline frequencies: fly uniform, human only via code edits | `simulation: species` (`fly` = uniform 0.1–1; anything else = mostly 0.5/1, as for human) | mouse lab strains are inbred; see caveats |
| Candidate clusters and features from a TEMP3/LOCATE run plus separate scripts | a patched LOCATE (`LOCATE_FEATURES_ONLY=1`) writes the cluster table just before its own model step | features are exactly those LOCATE computes at calling time |
| — | a fix for LOCATE's division by zero when a chromosome has no high-quality clusters | it crashes on sparse simulated data |
| — | the template genome is upper-cased before simulation | the simulator's error model fails on soft-masked bases |

Both patches are in `workflow/patches/`. They are applied to pinned versions: the Zenodo archive and LOCATE commit `d666a3b` (1.0.0).

## Before you start: build the calling resources

Training and calling **must use the same genome, TE library, RepeatMasker BED and gap BED**. Some features depend on them, for example the TE alignment fraction and whether a cluster sits in a repeat or gap. Set up the main workflow for your genome first and let it build these files.

### 1. A TE library

LOCATE needs TE consensus sequences with a class: DNA, LTR, LINE, SINE or RETROPOSON. There are two options for mouse.

**TLDR's mouse library.** It holds 12 consensi of the mouse families that are still active: L1Md A/Tf/Gf, IAP, ETn, B1, B2 and others. It is small and fast; RepeatMasker with it takes hours, not days. Insertions of any other family will not be found.

```bash
curl -LO https://raw.githubusercontent.com/adamewing/tldr/1.2.2/ref/teref.mouse.fa
python model_training/workflow/scripts/tldr_te_library.py teref.mouse.fa > mouse_te_library.fa
```

`tldr_te_library.py` turns TLDR headers (`>L1:L1MdA_I`) into the RepeatMasker style the main workflow reads (`>L1MdA_I#LINE/L1`). The default `somatic_tes` in `config/config.yaml` use these names.

**Dfam / RepeatMasker library.** Use the *Mus musculus* curated families, which already have `name#Class/Family` headers. This covers all families, so you get fuller annotation, but RepeatMasker is much slower. If you use it, set `somatic_tes` to the names of the active families in that library.

### 2. Main workflow config

In an analysis directory of the main workflow, `config/config.yaml` should contain:

```yaml
genome:
  name: mm39
  bundle: ""
  fasta: https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.fa.gz
  te_fasta: /path/to/mouse_te_library.fa
  te_class: ""          # class from the headers
  rmsk: build           # RepeatMasker with te_fasta → 4th column matches the library
  gap: ""               # from runs of N
  blacklist: ""
  models_bundle: GRCh38 # for now; replaced by the trained models later
```

### 3. Build only the resources

You don't need to align any samples for this step:

```bash
snakemake --sdm conda --cores 16 \
  resources/genome/genome.fa.fai resources/genome/te.fa resources/genome/te.class \
  resources/genome/rmsk.bed resources/genome/gap.bed \
  resources/locate_bundles/GRCh38/GRCh38_HighFreq \
  resources/locate_bundles/GRCh38/GRCh38_LowFreq
```

`rmsk: build` runs RepeatMasker on the whole genome. This is the slow step, so run it on a cluster. The last two targets download the GRCh38 bundle (about 1.5 GB) for its models, which `evaluate: compare` uses below. Leave them out if you don't want that comparison.

## Run the training

1. Make a working directory outside the repository, link the workflow, and copy the config:

   ```bash
   mkdir mm39_training && cd mm39_training
   ln -s /path/to/long-read_TE/model_training/workflow workflow
   mkdir config && cp /path/to/long-read_TE/model_training/config/config.yaml config/
   ```

2. Edit `config/config.yaml`:

   - **`reference:`** point to the main workflow's `resources/genome/` files from the previous section.
   - **`contigs:`** the chromosomes to simulate on. They must include the longest one (chr1). The default is chr1, chr7, chr11 and chr17, about 555 Mb, a mix of large and small chromosomes.
   - **`simulation: somatic_tes`** the families used for somatic insertions. Germline insertions use the whole library.
   - **`datasets:`** the protocols, depths and replicates. Use `ccs` for Dorado sup R10.4.1 and PacBio HiFi data (about 1 % error); `ont` simulates R9-like reads (about 7 % error). Pick depths that bracket your samples' depth.
   - **`locate: extra`** the same extra LOCATE options as in the main workflow (`locate: extra`).
   - **`evaluate: compare`** the GRCh38 model directories, to compare against the borrowed models:

     ```yaml
     evaluate:
       compare:
         GRCh38: [/path/to/analysis/resources/locate_bundles/GRCh38/GRCh38_HighFreq,
                  /path/to/analysis/resources/locate_bundles/GRCh38/GRCh38_LowFreq]
     ```

     These directories are downloaded by the resource step above.

3. Dry-run, then run, preferably on a cluster:

   ```bash
   snakemake -n
   snakemake --sdm conda --cores 32
   # or with a SLURM profile / executor:
   snakemake --sdm conda --executor slurm --jobs 50 --default-resources mem_mb=32000
   ```

### Compute

These numbers are rough, worked out from the default config rather than measured. Scale the config down for a first run.

- **Datasets.** 2 protocols × 4 depths × 3 replicates = 24 datasets.
- **Simulated reads.** About 555 Mb × (10+20+30+50) × 3 × 2 ≈ **370 Gb** of reads. Aligning these is the main cost.
- **Disk.** Reads and BAMs are temporary and are deleted once a dataset's features have been written. Plan for the largest few datasets at once: a 50× dataset is about 28 Gb of reads. What is kept, the features, labels and models, is a few GB.
- **Training.** `best_quality` with no time limit can take hours per model. `train: time_limit` caps it.

A lighter first run, of about 35 Gb of reads:

```yaml
contigs: [chr1, chr11]
datasets: {protocols: [ccs], depths: [10, 30], replicates: 3, holdout_replicates: 1}
```

## Output

| Path | Content |
|---|---|
| `results/models/<name>_HighFreq/`, `<name>_LowFreq/` | the trained AutoGluon predictors (with `leaderboard.tsv`) |
| `results/models/training_summary.tsv` | training set sizes and positives per model |
| `results/labels/label_summary.tsv` | per dataset: clusters, true positives, simulated insertions recovered |
| `results/evaluation/evaluation.tsv` | precision, recall, F1 and average precision per model set, model, protocol and depth (held-out replicates) |
| `results/evaluation/evaluation.pdf` | precision–recall curves |
| `results/datasets/<id>/truth.tsv` | the simulated insertions |

Read `evaluation.tsv` before you use the models. Compare `<name>` with `GRCh38` at the depths you sequence. If the trained models are not clearly better, the borrowed ones are a defensible choice, and simpler to justify in a paper.

## Use the models in the main workflow

```yaml
genome:
  models_bundle: ""
  high_freq_model: /path/to/mm39_training/results/models/mm39_HighFreq
  low_freq_model: /path/to/mm39_training/results/models/mm39_LowFreq
```

Keep the genome, TE library, RepeatMasker BED and LOCATE options exactly as in training. If you change any of them, retrain.

## Caveats

- **Simulated, not real, data.** Recall and precision on simulations are an upper bound. Read length distributions, error profiles (especially R10 versus the simulator's `ccs` model), coverage biases and real structural variation all differ. Validate on known insertions where you can, for example strain-specific IAP and ETn insertions between C57BL/6 and other strains (main workflow: `compare: known_insertions`).
- **Germline frequencies.** The non-fly setting draws mostly heterozygous or homozygous insertions, as for human. Inbred mice are nearly all homozygous for germline insertions, but crosses and outbred stocks are not. This mainly affects the high-frequency model's training balance.
- **Somatic insertion rate.** `avg_somatic_count` (500 per haploid genome, the paper's value) is far higher than in most real tissues. This helps training, but it does not tell you what to expect in real tissue.
- **Simulator error models.** `ont` reflects R9-era error rates. For current ONT data `ccs` is closer; use both if unsure.
- **Version pinning.** The models load only with autogluon 1.0.0, LOCATE's version. The environments pin it. On recent glibc (≥ 2.41) torch 2.0 needs `GLIBC_TUNABLES=glibc.rtld.execstack=2`, which the rules set.

## Test

`.test/config/config.yaml` runs the whole chain on fly chr3R: 10 genomes, one protocol at 3× depth, 2 replicates, 60 s of training per model. It reuses the main workflow's test resources (Dm6 bundle) and compares against the published Dm6 models. Run it from a directory with links to the main workflow's test output:

```bash
mkdir training_test && cd training_test
ln -s /path/to/long-read_TE/model_training/workflow workflow
ln -s /path/to/main_test_analysis/resources/genome reference
ln -s /path/to/main_test_analysis/resources/locate_bundles/Dm6 bundle
mkdir config && cp /path/to/long-read_TE/model_training/.test/config/config.yaml config/
snakemake --sdm conda --cores 8
```

It takes about 15 jobs and roughly 10 minutes, plus the first-time conda environment builds. The numbers it produces only show that the pipeline runs; they say nothing about model quality.

## References

- LOCATE paper: <https://www.sciencedirect.com/science/article/pii/S266723752600319X> · code <https://github.com/red-t/LOCATE>
- Authors' simulation, labelling and training scripts: Zenodo [10.5281/zenodo.15723831](https://doi.org/10.5281/zenodo.15723831)
- TLDR TE libraries: <https://github.com/adamewing/tldr>
