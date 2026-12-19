# SMaHT HapMap-mixture benchmark, chr1 (human, ONT R10.4.1)

> Kong N, *et al.* A pangenomic method for establishing a somatic variant detection resource in HapMap mixtures. *bioRxiv* (2025). [doi:10.1101/2025.09.29.679336](https://doi.org/10.1101/2025.09.29.679336). Benchmark set: SMaHT HapMap Mixture Benchmark Set v1.1.0, [doi:10.5281/zenodo.19636324](https://doi.org/10.5281/zenodo.19636324) (CC BY 4.0).
>
> Multi-platform framework for mapping somatic retrotransposition in human tissues. *bioRxiv* (2025). [doi:10.1101/2025.10.07.680917](https://doi.org/10.1101/2025.10.07.680917)

The mouse reproduction ([../gerdes2022/](../gerdes2022/README.md)) checks the workflow against a published call set. This folder checks it on human R10.4.1 data against a truth set. To keep the download small (about 26 GB instead of 323 GB), it uses only chr1.

The SMaHT network (Somatic Mosaicism across Human Tissues) mixed six HapMap cell lines: 83.5% HG005, 10% HG02622, 2% HG002, 2% HG02257, 2% HG02486 and 0.5% HG00438. Non-reference insertions that only the minor cell lines carry act as somatic insertions, at allele frequencies (AF) of 0.25% to about 14%. Kong *et al.* built the truth set from assemblies of all 12 haplotypes. The second preprint compared mobile element insertion callers on this mixture (xTea_long, PALMER, Sniffles2 and cuteSV on ONT and PacBio at 30–110×, and xTea and MELT on Illumina).

## Data

| What | Source | Size |
|---|---|---|
| Reads | Merged HapMap-mixture BAM from BCM, GRCh38-aligned, R10.4.1, Dorado `dna_r10.4.1_e8.2_400bps_sup@v4.2.0`, in the SMaHT open-data bucket (`s3://smaht-open-data-public`, read over HTTPS without an account) | whole BAM 323 GB (100×); chr1 about 26 GB |
| Truth set | Zenodo `HapMapMixture_GRCh38.zip`: MEI VCFs for L1, Alu and SVA, the SV VCF and the benchmark regions (BED, 89% of GRCh38, autosomes) | 221 MB |
| TE library for TLDR | TLDR's `ref/teref.ont.human.fa` (commit 46d9718) | small |

The bucket also has the same libraries downsampled (`-s 67x`, 216 GB; `-s 33x`, 108 GB; their depths are estimated from the file sizes). It also has the mixture sequenced at NYGC and UW (CRAM, 206 and 212 GB). Only the 100× label is written in the BAM header. Its three libraries and the paths in the header suggest these merged BAMs are the files of the second preprint, but the preprint does not name them.

**Truth sites on chr1** (inside the benchmark regions): 47 L1, 309 Alu, 57 SVA. About a quarter have AF ≥ 4%, i.e. about 4 or more reads at 100×. The rest have 1–3 reads, which tests a use case the workflow is not designed for.

**HG005's own insertions are not in the truth set.** HG005 makes up 83.5% of the mixture, so its heterozygous non-reference insertions have AF ≈ 0.42. Callers will find them, but the benchmark cannot score them. `compare_to_truth.py` therefore counts unmatched calls with AF ≥ 0.3 (`--germline-af`) as HG005 germline, not as false positives.

## Steps

All steps run outside Dropbox or any other synced folder. The conda environment for the download and comparison scripts:

```bash
mamba env create -f envs/smaht.yaml -p /path/outside/dropbox/smaht-hapmap
conda activate /path/outside/dropbox/smaht-hapmap
```

1. **Analysis directory**: `bash setup_analysis.sh /path/to/analysis`. It links `workflow/`, copies [config/config.yaml](config/config.yaml), writes `config/samples.csv` (one sample, `HapMapMix`, platform `ont_hq`, reading `<data>/bam/HapMapMix_chr1.bam`) and downloads the truth set (md5-checked).
2. **Reads**: `bash download_chr1.sh -o /path/to/analysis/data`. It reads chr1 from the remote BAM in 10 Mb chunks, retrying each after a dropped connection; a rerun continues where it stopped. It keeps the primary record of every read with an alignment starting on chr1. For reads with only a supplementary alignment on chr1 (typically reads that are mostly inserted TE, whose primary alignment is on a reference copy elsewhere), it fetches the primary record from its own locus via the SA tag. Use `-s 33x` for a 9 GB download, or `-r chr1,chr2` for more chromosomes (then pass the same `-r` to `setup_analysis.sh` and `--chroms` to the comparison).
3. **Workflow**: from the analysis directory, `snakemake --sdm conda --conda-prefix /path/to/conda_envs --cores 32`. The workflow realigns the reads to its own GRCh38 (LOCATE bundle, `minimap2 -a -Y -x lr:hq`) and runs LOCATE and TLDR.
4. **Comparison**: `python compare_to_truth.py --analysis /path/to/analysis`.

## Configuration

[config/config.yaml](config/config.yaml) is the workflow's default config, with these changes:

| Setting | Value | Why |
|---|---|---|
| `align: threads`, `sort_mem` | 16, 1G | as for the mouse data |
| `locate: threads`, `mem_mb` | 16, 64000 | as for the mouse data |
| `compare: known_insertions` | `""` | the benchmark's "somatic" insertions are germline polymorphisms of the minor cell lines; a catalogue of known non-reference insertions would remove the very calls that are scored |
| `tldr: run`, `te_fasta`, `min_reads` | true, TLDR's `teref.ont.human.fa`, 1 | low-frequency insertions have only a few reads; the comparison uses TLDR's own Filter (`keep: pass`) |
| `annotation: run` | false | with one sample every PASS call is "sample-specific", and an IGV slice would be cut for each |

## Comparison

`compare_to_truth.py` collapses the truth VCFs to one site per position: alleles of the same position are split over several records, and their AFs are summed. A call matches a truth site of the same family (L1, Alu or SVA) within 200 bp (`--window`), one-to-one, closest pairs first. LOCATE is scored on its passed calls, with its `frequency` as AF; recall is also given for all its calls. TLDR is scored on its kept calls, with SampleReads / (SampleReads + EmptyReads) as AF.

Outputs, in `<analysis>/results/smaht_comparison/`:

| File | Contents |
|---|---|
| `summary.txt` | recall, recall by AF, precision and call counts, in words |
| `truth_sites.tsv` | each truth site with its AF, expected reads (AF × chr1 depth) and whether LOCATE, TLDR or either found it |
| `calls.tsv` | each scored call on chr1: `matched`, `outside_benchmark`, `other_family` (e.g. HERV-K), `germline_like` (AF ≥ 0.3, HG005) or `false_positive` |
| `recall.tsv` | recall per caller, family and AF bin (< 0.5%, 0.5–2%, 2–6%, ≥ 6%) |
| `precision.tsv` | matched / (matched + false positive) per caller and family |

**What to compare with.** The second preprint reports F1 per caller, platform and depth on this mixture (its Fig. 2 and Table S6). Its benchmark set is stratified into tiers and may not be identical to the Zenodo set, so compare trends rather than exact numbers. The workflow is built for germline and clonal insertions: recall should be good for AF ≥ 4% and drop steeply below about 2%. As a sanity check, the number of `germline_like` calls should be in the range of one genome's non-reference L1, Alu and SVA insertions on chr1, roughly 8% of the 1,000–2,000 per genome.

## Files

| File | Purpose |
|---|---|
| [setup_analysis.sh](setup_analysis.sh) | analysis directory, sample sheet, truth set |
| [download_chr1.sh](download_chr1.sh) | chr1 (or other chromosomes) of the remote BAM, resumable |
| [compare_to_truth.py](compare_to_truth.py) | scoring against the truth set |
| [config/config.yaml](config/config.yaml) | workflow config |
| [config/samples.csv](config/samples.csv) | sample sheet template (`setup_analysis.sh` writes the real one) |
| [envs/smaht.yaml](envs/smaht.yaml) | samtools, curl, Python and pandas for the scripts |
