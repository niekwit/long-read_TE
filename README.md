# Snakemake workflow: `long-read_TE`

[![Snakemake](https://img.shields.io/badge/snakemake-≥8.25.5-brightgreen.svg)](https://snakemake.github.io)
[![GitHub actions status](https://github.com/niekwit/long-read_TE/actions/workflows/main.yaml/badge.svg?branch=main)](https://github.com/niekwit/long-read_TE/actions/workflows/main.yaml?query=branch%3Amain)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)

This workflow finds transposable element (TE) insertions in long-read whole-genome sequencing data (ONT or PacBio) with [LOCATE](https://github.com/red-t/LOCATE), and compares them across samples.

> Hu Z, Xu B, Zhang X, Zhang X-O, Weng Z, Yu T. LOCATE enables identification and assembly of transposon insertions using long reads. *Cell Rep Methods* (2026) 101618. [doi:10.1016/j.crmeth.2026.101618](https://doi.org/10.1016/j.crmeth.2026.101618)

LOCATE finds clusters of clipped and spanning reads at candidate insertion sites. It assembles each insertion locally (wtdbg2) and annotates the assembled sequence against a TE library: family, strand, truncation, TSD and poly(A). Two machine-learning models then filter the candidates: one for high-frequency (germline) insertions and one for low-frequency (somatic or mosaic) insertions. Each insertion is also genotyped.

## Analysis steps

| Step | Tool | Output |
|---|---|---|
| Reference files: a published LOCATE bundle (GRCh38, Dm6, IRGSPv1), or your own genome | curl, `prepare_te_library.py`, seqtk, optional RepeatMasker 4.2.4 | `resources/genome/` |
| Reads: BAM, FASTQ, directories, or ENA/SRA/DDBJ run accessions | samtools 1.21, `ena_fastq.py` | – |
| Alignment, as LOCATE requires (`-Y`: soft-clipped supplementary alignments) | minimap2 2.28 `-a -Y -x <preset>` | `results/align/{sample}.bam` |
| Read QC, before alignment: read length, N50, read quality, yield | NanoPlot 1.48.0, NanoComp 1.25.6 | `results/qc/nanoplot/{sample}/`, `results/qc/nanocomp/` |
| Alignment QC | samtools stats / coverage | `results/qc/alignment_summary.tsv` |
| QC report of all samples (NanoPlot and samtools stats) | MultiQC 1.35 | `results/qc/multiqc_report.html` |
| TE insertion calling, assembly, annotation and genotyping | LOCATE 1.0.0 | `results/locate/{sample}/result.tsv`, `.vcf` |
| Second caller (optional), matched with LOCATE per sample | sTELLeR (commit `248b95a`) | `results/steller/{sample}/{sample}.vcf`, `results/insertions/caller_consensus.tsv`, `caller_concordance.tsv` |
| Merge calls across samples; find sample-specific insertions | `merge_calls.py` (pysam) | `results/insertions/` |
| Summaries: insertions per TE class and family, allele frequency, genotype, truncation, TSD and insertion length | `summarise_insertions.py` | `results/insertions/summary_*.tsv`, `results/plots/insertions.pdf` |
| Genomic context (promoter, exon, intron, intergenic) and nearest gene | `annotate_sites.py` | `results/insertions/sites_annotated.tsv`, `results/plots/genomic_context.pdf` |
| IGV slices around sample-specific insertions | pysam | `results/igv/` |
| CpG methylation (optional): reference TE families, insertion flanks, differentially methylated TE copies | modkit 0.5.0, bedtools 2.31.1 | `results/methylation/`, `results/plots/methylation.pdf` |
| Methylation plots (optional): composite profiles of TE families and locus plots of regions | Methylartist 1.6.0 | `results/plots/methylartist/` |

### Insertion tables

| File | Content |
|---|---|
| `all_calls.tsv` | Every LOCATE call of every sample, passed or not, with LOCATE's `extra_info` split into columns (`te_class`, `truncation`, `hasTSD`, `hasPolyA`, read counts, …) |
| `sites.tsv` | PASS calls merged across samples. Calls of different samples within `compare: max_dist` bp, and of the same TE class (`compare: match`), form one site. For each sample the table gives a status (`PASS`; `FAIL` = only a filtered call nearby; `-` = no call), the allele frequency, the genotype, the supporting reads and the read depth at the site |
| `sample_specific.tsv` | Candidate de novo or somatic insertions (see below) |

A site counts as **sample-specific** when all of these hold:
- it PASSes in exactly one sample;
- no other sample has any call there, passed or filtered;
- every other sample has at least `compare: min_depth` reads (MAPQ ≥ `min_mapq`) over the site, so its absence is supported by data;
- it does not overlap a `compare: known_insertions` BED, if one is given;
- its sample is not in one of `compare: reference_conditions` (e.g. the parental line).

## Installation

```bash
mamba create -n snakemake -c conda-forge -c bioconda snakemake=8.25.5
conda activate snakemake   # needed for every snakemake command below
git clone https://github.com/niekwit/long-read_TE.git
```

All tools are installed by Snakemake from `workflow/envs/` (`--sdm conda`). LOCATE comes from the author's `huzr` conda channel.

## Usage

### 1. Analysis directory

Use a directory outside Dropbox or any other synced folder.

```bash
mkdir -p /path/to/analysis/config && cd /path/to/analysis
ln -s /path/to/long-read_TE/workflow workflow
cp /path/to/long-read_TE/config/{config.yaml,samples.csv} config/
```

### 2. Sample sheet (`config/samples.csv`)

```
sample,condition,platform,input
HG002,control,hifi,/data/HG002.hifi_reads.bam
sampleA,treated,ont_hq,/data/sampleA/bam_pass
sampleB,treated,ont,ERR0000000;/data/sampleB_extra.fastq.gz
```

| Column | Content |
|---|---|
| `sample`, `condition` | Letters, digits and `_` only |
| `platform` | A key of `align: presets` in `config.yaml`, which sets the minimap2 preset: `ont` (`map-ont`, R9.4.1 and older), `ont_hq` (`lr:hq`, Dorado R10.4.1), `hifi` (`map-hifi`), `clr` (`map-pb`) |
| `input` | One or more entries separated by `;`. An entry can be a BAM file (unaligned or aligned; reads are realigned), a FASTQ file (`.fastq`/`.fq`, optionally `.gz`), a directory (every `*.bam` beneath it, or else every FASTQ, e.g. MinKNOW's `bam_pass/`), or an ENA/SRA/DDBJ run accession (`ERR…`, `SRR…`, `DRR…`), whose FASTQ files are downloaded from ENA |

### 3. Genome

**Human, fly or rice.** LOCATE's authors provide bundles with everything LOCATE needs: genome, TE consensus library and class file, RepeatMasker, gap and blacklist BEDs, and the two AutoGluon models. Set for example `genome: bundle: GRCh38`; the bundle (1.5 GB) is downloaded from <https://users.wenglab.org/boxu/LOCATE/data.html>.

**Any other genome (e.g. mouse).** Set `bundle: ""` and give the files (paths or URLs; gzip is fine):

```yaml
genome:
  name: mm39
  bundle: ""
  fasta: https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.fa.gz
  te_fasta: /data/mouse_TE_consensus.fa   # e.g. Dfam/RepeatMasker library
  te_class: ""          # "" = from headers like L1MdTf_I#LINE/L1
  rmsk: build           # run RepeatMasker with te_fasta (slow), or give a BED
  gap: ""               # "" = runs of N in the genome
  blacklist: ""
  models_bundle: GRCh38 # borrow the GRCh38 models
```

- **TE library.** LOCATE reads the class file by line order and uses only the classes DNA, LTR, LINE, SINE and RETROPOSON. `prepare_te_library.py` cuts names at `#`, puts the classes in FASTA order, and drops other classes (satellites, simple repeats, …).
- **RepeatMasker BED.** Its 4th column must be the TE name as it appears in the TE FASTA; LOCATE uses this to flag insertions into a copy of the same TE (`self2self`). `rmsk: build` guarantees this. A UCSC `rmsk` table only works if its repeat names match the library.
- **Models.** Pretrained models exist only for GRCh38, Dm6 and IRGSPv1. They score clusters on read and alignment features (depth, clipping, mapping quality, divergence, background read length), not on sequence, so models trained on another genome can be used (`models_bundle`). They were not trained on that genome, though, so expect a different precision/recall. To train models for your genome on simulated data, and compare them with the borrowed ones, see [model_training/](model_training/README.md); it is based on the authors' training code ([doi:10.5281/zenodo.15723831](https://doi.org/10.5281/zenodo.15723831)).

The reads are aligned to the same genome FASTA that LOCATE uses.

### 4. Gene annotation

`annotation: gtf` is a GTF with `transcript` and `exon` records (e.g. UCSC `ncbiRefSeq.gtf.gz`). Its chromosome names must match the genome FASTA. Set `annotation: run: false` to skip annotation and IGV slices.

### 5. Methylation (optional)

`methylation: run: true` adds a CpG methylation analysis for samples given as BAM files with MM/ML tags. Examples are Dorado `5mCG_5hmCG` or `5mC` models, or PacBio HiFi BAMs with 5mC calls. Samples given as FASTQ or accession are left out, with a warning.

1. The MM/ML tags are kept through alignment (`samtools fastq -T MM,ML`, `minimap2 -y`). The run stops with an error if the first BAM of a sample has no MM tags.
2. `modkit pileup --cpg --combine-strands` gives per-CpG methylation; with `combine_5hmc: true`, 5hmC counts as methylated (`--combine-mods`).
3. Methylation is summed over all reference copies of each TE family (RepeatMasker BED) and each TE class, and genome-wide.
4. Flank profiles: methylation in `bin`-bp bins up to `flank` bp around each insertion site, oriented by the TE strand. Each sample contributes to "with" (PASS call at the site) or "without" (no call), so the same loci can be compared with and without the insertion.
5. With `diff: run: true`, a per-copy test finds reference TE copies that are differentially methylated between `condition_a` and `condition_b`. It uses Fisher's exact test on methylated/unmethylated calls pooled per condition, with Bonferroni correction.
6. Methylartist plots, as in Fig. 4b and 4c of [Gerdes et al. 2022](https://doi.org/10.1038/s41467-022-35180-x), set under `methylation: methylartist:`:
   - `families`: composite profiles in one figure (`composite.pdf`), laid out as Fig. 4b: a column per entry and a panel per group, with the mCpG profile of each full-length copy along the consensus (up to `max_elements` copies with at least `min_calls` calls each) and their mean. Methylartist computes the per-copy profiles (`results/methylation/methylartist/composite/{family}/profiles.tsv.gz`), and the mean uses the positions covered by at least `meanplot_cutoff` copies. The default, 0, is Methylartist's own rule: the cutoff is then the median number of positions per copy. This compares positions per copy with copies per position, so the mean line is only drawn when there are more copies with enough calls than a typical copy has positions. With few copies or low coverage there may be no mean line at all: in the `.test` data (≤ 19 copies, ~90 positions per copy) no position reaches the cutoff, which is why the test config sets `meanplot_cutoff: 1`. The figure log gives the cutoff used and the number of positions in the mean, per panel; if a panel has no mean line, set `meanplot_cutoff` to a number of copies instead. A copy is full-length if its RepeatMasker alignment covers at least `min_consensus_fraction` of the consensus (as in the [atac-seq workflow](https://github.com/niekwit/atac-seq)). This needs `genome: rmsk: build`; with a RepeatMasker BED, copy length / consensus length is used instead, and Methylartist still requires that fraction of the consensus to align. `results/methylation/methylartist/composite/{family}/copies.tsv` lists every copy with its covered fraction. A group without copies with enough calls, or without reads at them, gets an empty panel. An entry is a subfamily as named in the TE library (`genome: te_fasta`), e.g. `L1MdTf_I`, or a prefix that pools all subfamilies named `<prefix>_*`, e.g. `L1MdTf` for `L1MdTf_I` and `L1MdTf_II`. A pooled entry has one consensus, so its copies are aligned to the consensus of the subfamily with the most full-length copies (named in the column title), and each copy is full-length by its own subfamily's consensus. Only names that start with the prefix and `_` are pooled, so check the names in your library: a subfamily named `L1Md_TFIII` would not join `L1MdTf`. `copies.tsv` has a `subfamily` column, and the log counts the copies profiled per subfamily.
   - `regions`: one locus plot per named region (`locus_{name}.pdf`), with the reads, the genes of `annotation: gtf`, the reference TE copies and the methylation per group. Give a region as `name: chrom:start-end`, or as `name: {interval: chrom:start-end, highlight: start-end}` to shade part of it. Add one entry per region to plot several; names must be unique and contain only letters, digits, `_`, `.` and `-`. If no group has reads in a region, or Methylartist finds too few CpG calls there, the PDF is a page that says so.
   - `group_by: condition` pools the replicates of each condition, as in the paper; `group_by: sample` plots each sample.
   - Both plots show the mCpG fraction: 5mC calls at reference CpGs. A CpG called 5hmC counts as not methylated here (Methylartist takes 1 − p(5mC) as unmethylated), unlike in the modkit summaries with `combine_5hmc: true`. A modBAM without 5mC calls (MM tag `C+m`) stops the job: Methylartist would otherwise plot the only other modification it finds.

   ```yaml
   methylation:
     methylartist:
       families: [L1MdTf_I, L1MdTf_II, L1MdTf]   # L1MdTf pools L1MdTf_*
       regions:
         geneA: chr4:1000000-1020000          # -> locus_geneA.pdf
         geneB:                               # -> locus_geneB.pdf, with
           interval: chr4:2000000-2020000     #    2,005,000-2,012,000 shaded
           highlight: 2005000-2012000
         L1_copy_chr11: chr11:5000000-5030000 # -> locus_L1_copy_chr11.pdf
   ```

### 6. Second caller: sTELLeR (optional)

`steller: run: true` also calls insertions with [sTELLeR](https://github.com/kristinebilgrav/sTELLeR) ([Bilgrav Saether & Eisfeldt 2024](https://doi.org/10.1093/bioinformatics/btae686)), on the same BAM and TE library. sTELLeR is fast and needs no trained models, so it is an independent check, especially for genomes without LOCATE models (mouse). It works differently from LOCATE:
- it clusters split reads and inserted sequence in the alignment with DBSCAN;
- it aligns the inserted sequence to the TE library with minimap2;
- it does no assembly and uses no model;
- it reports a TE family, position and genotype.

It needs **more than** `steller: sr` reads that match a TE (default 3, so at least 4). It therefore confirms germline and high-frequency insertions, not LOCATE's single-read (somatic) calls.

The calls of each sample are matched one to one with that sample's LOCATE PASS calls, closest first. A pair must be within `compare: max_dist` bp and, with `compare: match`, of the same TE class or family.

| File | Content |
|---|---|
| `caller_consensus.tsv` | every call with `callers` = `both`, `locate` or `steller`, plus each caller's family, genotype, LOCATE frequency and support. Calls found by `both` are the high-confidence set |
| `caller_concordance.tsv` | per sample and TE class: calls per caller, each counted under its own TE class; matched pairs of that class (`both`); matched pairs where the callers disagree on the class (`class_mismatch`, possible only with `compare: match: none` or `family`); unmatched calls; and the fraction of each caller's calls that were matched. `locate_multiread*` counts only LOCATE calls with more than `sr` supporting reads, the ones sTELLeR could detect. Samples without calls still get an `all` row |

sTELLeR is not packaged; the workflow clones it at a fixed commit. Its `--style` (`ont`, `hifi`, `pb`) comes from the platform's minimap2 preset, or from `steller: style`.

### 7. Run

```bash
snakemake --sdm conda --conda-prefix /path/outside/dropbox/conda_envs \
    --cores 32 --resources download=2
```

`download=N` limits concurrent downloads. LOCATE's memory (`locate: mem_mb`) and threads are set in `config.yaml`.

## Testing

`.test/` holds a configuration for the dm6 test BAM shipped with LOCATE: simulated ONT reads at about 0.1× coverage, made into three samples:

| Sample | Condition | Input | Reads |
|---|---|---|---|
| `sampleA` | control | aligned BAM with 5mC/5hmC tags | all |
| `sampleB` | treated | FASTQ | two thirds |
| `sampleC` | treated | unaligned BAM with 5mC/5hmC tags | another two thirds |

The simulated reads have no methylation calls, so `get_test_data.sh` adds made-up ones (`add_mod_tags.py`): MM/ML tags as a Dorado `5mCG_5hmCG` model writes them, with 75% of CpGs 5mC and 5% 5hmC. In `sampleC` only 25% of CpGs on chr2L are 5mC, so the differential test (control vs treated) should find TE copies on chr2L only. The calls are random; they only exercise the methylation rules.


```bash
mkdir -p /path/to/test/config && cd /path/to/test
ln -s /path/to/long-read_TE/workflow workflow
cp /path/to/long-read_TE/.test/config/* config/
bash /path/to/long-read_TE/.test/get_test_data.sh   # needs samtools and python3
snakemake --sdm conda --conda-prefix /path/outside/dropbox/conda_envs --cores 8
```

This downloads the Dm6 bundle (≈ 400 MB) and the UCSC dm6 RefSeq GTF.

GitHub Actions ([.github/workflows/main.yaml](.github/workflows/main.yaml)) runs this test on every pull request to `main` and every push to `main`. It also checks formatting of the changed files (snakefmt for Snakemake files, Prettier for YAML) and runs `snakemake --lint`.

## Software

- LOCATE ([Hu et al. 2026](https://doi.org/10.1016/j.crmeth.2026.101618)), with wtdbg2 and AutoGluon;
- sTELLeR ([Bilgrav Saether & Eisfeldt 2024](https://doi.org/10.1093/bioinformatics/btae686)), optional;
- minimap2 ([Li 2018](https://doi.org/10.1093/bioinformatics/bty191));
- SAMtools / HTSlib ([Danecek et al. 2021](https://doi.org/10.1093/gigascience/giab008));
- NanoPlot and NanoComp ([De Coster & Rademakers 2023](https://doi.org/10.1093/bioinformatics/btad311));
- MultiQC ([Ewels et al. 2016](https://doi.org/10.1093/bioinformatics/btw354));
- seqtk;
- RepeatMasker;
- modkit (Oxford Nanopore Technologies);
- Methylartist ([Cheetham et al. 2022](https://doi.org/10.1093/bioinformatics/btac292));
- bedtools ([Quinlan & Hall 2010](https://doi.org/10.1093/bioinformatics/btq033));
- pysam, pandas, SciPy, statsmodels, matplotlib, seaborn.
