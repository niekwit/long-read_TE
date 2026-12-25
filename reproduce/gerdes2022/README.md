# Re-analysis of Gerdes et al. 2022 (mouse iPSC, ONT)

> Gerdes P, Lim SM, Ewing AD, *et al.* Retrotransposon instability dominates the acquired mutation landscape of mouse induced pluripotent stem cells. *Nat Commun* 13, 7470 (2022). [doi:10.1038/s41467-022-35180-x](https://doi.org/10.1038/s41467-022-35180-x)

This folder runs the workflow on the paper's whole-genome ONT data and compares the calls with the paper's. The authors called non-reference TE insertions with TLDR 1.2.2 on mm10 and reported:

- **3,975 non-reference insertions in the parental MEFs** (3,524 TLDR PASS), 86.3% of them already known (Supplementary Data 4);
- **43 putative de novo insertions** (L1, B1, B2 and 2 IAP), each found in one miPSC line and not in the MEFs (Supplementary Data 3, rows `miPSC_45` to `miPSC_87`): 34 in the 6 control lines and 9 in the 6 lamivudine (3TC) lines;
- strong demethylation of the youngest L1 subfamilies (L1Md T<sub>F</sub>I/II, median −54%) in miPSCs compared with MEFs (Fig. 4, Supplementary Data 5).

## Data

ENA [PRJEB20569](https://www.ebi.ac.uk/ena/browser/view/PRJEB20569). Each of the 13 mouse ONT runs ([runs.tsv](runs.tsv)) is one PromethION flow cell: R9.4.1 (FLO-PRO002), SQK-LSK110, guppy 5.0.13.

| Sample | Condition | Yield (Gbp) |
|---|---|---|
| MEF | parental | 36.1 |
| miPSC_CTRL_1 to 6 | control | 56–80 |
| miPSC_LAM_1 to 6 | lamivudine | 31.6–62.3 (LAM_5 is the lowest) |

ENA has no FASTQ for these runs, only the submitters' tarballs: 0.5–1.1 TB each, **9.85 TB in total**. Each holds `fastq_pass/` and, presumably, the fast5 files. `download_reads.sh` streams each tarball and keeps only the pass reads, so about 0.7 TB is written to disk. It checks every tarball against ENA's md5. (The HeLa L1-mCherry run of the same project is human and is left out.)

Downloads from `ftp.sra.ebi.ac.uk` over HTTPS may be refused (`Failed to connect ... after 5 ms`), get `403`, or be cut off after a few minutes (`SSL_read: unexpected eof`), while other sites download normally. According to the ENA helpdesk (December 2026) this is not blocking or rate limiting but the very high load on the FTP service; they recommend rsync, Aspera or, preferably, Globus, which resumes and retries by itself. `download_reads.sh` uses HTTPS and resumes after each dropped connection; in December 2026 that was enough for all 13 runs, with stretches of an hour or more in which every connection was refused. It stops a sample after a long run of failures without progress: then rerun it later (a partial tarball is kept), and use `-m disk -j 1` or `-m head -j 1`.

The tarballs differ in layout. In MEF, `fastq_pass/` comes first: all reads were in the first ≈ 40 GB of 471 GB. In miPSC_LAM_1 and miPSC_LAM_2 the reads come after the fast5 files, at the end. `-m head` extracts while downloading and stops the download at the first fast5 file after the reads, so for tarballs like MEF it transfers roughly a tenth. The tarball's md5 cannot be checked then (the `.done` file says `md5 not checked (head mode)`), and the gzip CRC at the end of the tarball is not reached either. A damaged deflate stream usually still makes the extraction fail, but wrong bytes inside the reads can go unnoticed. It relies on no `fastq_pass` file following the fast5 files. A tarball without fast5 after the reads, or one whose extraction fails, is downloaded in full and md5-checked. Not for the methylation part, which needs the fast5 files.

EBI sometimes serves wrong bytes inside an otherwise normal transfer: three of the first five full downloads (miPSC_LAM_1's first attempt, miPSC_LAM_2 and miPSC_CTRL_1) had the right size but the wrong md5 (in miPSC_LAM_2, one 1 GiB stretch about 98 GiB into the file). In `-m disk` and `-m head`, a complete tarball with the wrong md5 is therefore repaired with [repair_tarball.sh](repair_tarball.sh). It reads the file again in one stream (reconnecting where EBI drops it), compares it 1 GiB at a time with the local copy and, where a chunk differs, fetches that chunk again with range requests until one version has been seen twice. (A first version used one range request per chunk; the many new connections made EBI refuse connections for much of the time.) Then the reads are extracted again. The repair moves as much data as a new download but is resumable: if it fails (for example because EBI refuses connections for too long), the tarball is kept and rerunning `download_reads.sh` continues the repair. Each repaired chunk is listed in `logs/<sample>.repair.log`.

## Computational resources

The data are 743 Gbp of reads, 57 Gbp (about 21× of mm10) per sample on average. The disk and memory figures follow from the data size and the workflow's settings. Runtimes and memory marked *measured* come from the first full run (December 2026, 40 cores, 125 GB RAM, `--cores 40 --resources mem_mb=80000`, one alignment at a time, 8.5 days in total); the rest are estimates. Run one sample first (miPSC_LAM_5 is the smallest) and scale up: `benchmarks/<rule>/<sample>.tsv` records the run time (`s`) and peak memory (`max_rss`, MB) of each alignment, LOCATE, NanoPlot and NanoComp job. If a job comes close to its memory reservation, raise it before the full run.

### Recommended machine

| | Minimum | Recommended |
|---|---|---|
| CPU cores | 16 | 32–64 |
| RAM | 64 GB (one large job at a time) | 128 GB or more (two alignment/LOCATE jobs side by side) |
| Disk (local, not network/synced) | 2.5 TB | 3 TB, more with methylation (below) |
| Network | stable connection to EBI | ≥ 1 Gbit/s |
| GPU | not needed | only for `basecall_5mC.sh` (NVIDIA, CUDA) |

Pass the available memory to Snakemake so it never runs more jobs than fit, e.g. `--cores 32 --resources mem_mb=120000 download=2`.

### Memory per job

| Job | Threads | Memory | Set in |
|---|---|---|---|
| alignment (minimap2 + samtools sort) | 16 | 48 GB reserved (16 GB + 2 GB per thread); sort uses 16 GB (`sort_mem: 1G` × 16); *measured* peak 34 GB | `align: threads`, `sort_mem` |
| LOCATE | 16 | 64 GB; *measured* peak 19–33 GB | `locate: threads`, `mem_mb` |
| TLDR (once, all 13 BAMs) | 16 | 64 GB reserved (a guess; check `benchmarks/tldr/tldr.tsv`) | `tldr: threads`, `mem_mb` |
| RepeatMasker (once) | 32 | < 16 GB | rule `repeatmasker` |
| NanoPlot (read QC) | 2 | 16 GB reserved | rule `nanoplot` |
| NanoComp (once) | 2 | 30 GB reserved (4 GB + 2 GB per sample); *measured* peak 40 GB | rule `nanocomp` |
| merge_calls (once; reads all 13 BAMs) | 1 | < 16 GB | |

### Disk space

| What | Size | Notes |
|---|---|---|
| Tarballs | 0 (stream mode) | `-m disk`: up to 1.1 TB per concurrent download, deleted after extraction |
| FASTQ (`<data>/fastq/`) | ≈ 0.7 TB | 31–80 Gbp per sample, ≈ 30–75 GB each. Keep them: the workflow reads them again if an alignment is rerun |
| Aligned BAMs (`results/align/`) | ≈ 1.4 TB | *measured* 1.4 TB for all 13 (59–172 GB per sample; about 2 GB per Gbp of reads): `-Y` keeps the full read sequence in supplementary alignments |
| Sort temporary files | ≈ 130–170 GB per running alignment (*measured*: 10 GB files, about one per 0.8 million reads) | removed when the sort finishes |
| LOCATE, TLDR and comparison results | < 50 GB | LOCATE's temporary directories are deleted (`keep_tmp: false`) |
| Genome, annotation, conda environments | ≈ 30 GB | |
| **Total** | **≈ 2.5 TB** | |
| *Methylation only:* fast5 (`--fast5`) | ≈ 9 TB | most of the tarballs' size |
| *Methylation only:* pod5 | ≈ 0.5–1 TB per sample | delete per sample with `basecall_5mC.sh --clean` |
| *Methylation only:* Dorado BAMs + realigned BAMs with MM/ML tags | ≈ 2 TB | replace the FASTQ-based BAMs; plus modkit bedMethyl files, a few GB per sample |

### Runtime

| Step | Estimate | Basis |
|---|---|---|
| Download, 9.85 TB | 1–5 days | network-bound: 23 h at 120 MB/s overall, 4.5 days at 25 MB/s. EBI streams often reach 20–100 MB/s each; more parallel jobs can trigger EBI throttling (see above) |
| RepeatMasker with the 12-sequence library (once) | 1.4 h on 32 cores | *measured* |
| Alignment, minimap2 `map-ont` | ≈ 2,700 CPU hours in total; 4.6–17.7 h per sample on 16 threads; 7 days for all 13 one at a time | *measured* on all 13: 4.6 h (MEF, 36 Gbp) to 17.7 h (miPSC_CTRL_1, 80 Gbp), ≈ 0.23 h or 3.6 CPU hours per Gbp |
| LOCATE | 1.2–2.7 h per sample on 16 threads | *measured* on all 13 samples |
| TLDR | about a day on 16 threads (guess) | one job over all 13 BAMs; Exonerate per read, but only 12 TE consensus sequences |
| merge_calls, annotation, IGV slices, summaries | 1–3 h | reads depth from all 13 BAMs at every site |
| `compare_to_paper.py` | < 1 min | |
| **Workflow in total** | **≈ 8–9 days with one alignment at a time; about half with two side by side (2 × 48 GB reserved, so `mem_mb` ≥ 100000)** | alignment dominates |
| *Methylation only:* Dorado, R9.4.1 + 5mCG | hours (hac) to about a day (sup) per sample on one data-centre GPU | benchmark one sample first; sup is several times slower than hac |
| *Methylation only:* modkit pileup | 1–2 h per sample | |

All in all, allow **two to three weeks** from the first download to the comparison, most of it unattended. The workflow can only start once every sample in `samples.csv` has been downloaded. To start earlier, remove the rows of samples still downloading, run, then add them back and run again: only the new samples and the cross-sample steps are redone.

## Steps

```bash
# 0. on the big machine
git clone https://github.com/niekwit/long-read_TE.git && cd long-read_TE
R=$PWD/reproduce/gerdes2022

# 1. analysis directory: workflow symlink, config, TE library, the paper's tables
bash $R/setup_analysis.sh -d /data/gerdes2022 /scratch/gerdes2022

# 2. reads -> /data/gerdes2022/fastq/<sample>.fastq.gz (rerun after a failure; done samples are skipped)
bash $R/download_reads.sh -n -o /data/gerdes2022           # what will be downloaded
bash $R/download_reads.sh -o /data/gerdes2022 -j 2
#    a flaky connection? -m disk downloads each tarball first (resumable; up to 1.1 TB per job)
#    bash $R/download_reads.sh -o /data/gerdes2022 -j 2 -m disk -t /bigdisk/tmp
#    FASTQ only, skipping most of the transfer (no md5 check of the tarballs; see above):
#    bash $R/download_reads.sh -o /data/gerdes2022 -j 1 -m head

# 3. workflow
cd /scratch/gerdes2022
conda activate snakemake
snakemake -n --sdm conda
snakemake --sdm conda --conda-prefix /path/to/conda_envs --cores 32 --resources download=2

# 4. comparison with the paper
mamba env create -f $R/envs/compare.yaml
conda activate gerdes2022-compare
python $R/compare_to_paper.py --analysis /scratch/gerdes2022
```

To try the whole chain on a smaller scale first, download two samples (`download_reads.sh -o ... MEF miPSC_CTRL_4`; CTRL_4 has the most de novo insertions, 10) and remove the other rows from `config/samples.csv`.

## Configuration ([config/config.yaml](config/config.yaml))

Differences from the workflow's default config:

| Setting | Value | Why |
|---|---|---|
| `genome: fasta` | UCSC mm10 | the paper's reference |
| `genome: te_fasta` | TLDR's `teref.mouse.fa` (12 consensus sequences), with headers rewritten by `setup_analysis.sh` | the paper's TE library |
| `genome: rmsk` | `build` | RepeatMasker with that library, so the names match it (takes several hours) |
| `genome: models_bundle` | `GRCh38` | LOCATE has no mouse models |
| `platform` (samples.csv) | `ont` (`map-ont`) | R9.4.1 reads |
| `compare: reference_conditions` | `[parental]` | the paper's de novo definition: one miPSC line, not the MEFs |
| `compare: known_insertions` | TLDR's `nonref.collection.mm10.chr.bed.gz` | as in the paper |
| `tldr: run`, `te_fasta`, `min_reads`, `keep` | `true`, TLDR's `teref.mouse.fa` unchanged, `1`, `gerdes2022` | the paper's caller, run as in the paper (all BAMs together, `-m 1`, `-n` known insertions) and filtered with its call filters |
| `annotation: gtf` | UCSC mm10 RefSeq | |

TLDR and its reference files are pinned to commit `46d9718`.

## Output of `compare_to_paper.py`

Written to `results/gerdes2022_comparison/`:

| File | Content |
|---|---|
| `summary.txt` | all numbers below |
| `germline_mef.tsv`, `germline_recall.tsv` | each of the paper's 3,975 MEF insertions: PASS in the workflow's MEF sample, only in other samples, FAIL, or not found; recall per family and TLDR filter |
| `denovo.tsv` | each of the paper's 43 de novo insertions: `sample_specific`, `PASS_not_specific` (also called in other samples, or too little depth there), `FAIL`, or `none` |
| `workflow_specific.tsv` | the workflow's sample-specific calls, marked `paper_denovo`, `paper_MEF_germline` (the MEFs carry it in the paper, so it is a missed germline call) or `new`, and with the paper's truncation filter (`paper_filter`, see below) |
| `per_sample.tsv` | de novo / sample-specific counts per sample and TE class (control vs lamivudine), before and after the truncation filter, and from the TLDR rerun |
| `tldr_rerun_denovo.tsv` | the de novo insertions of the workflow's own TLDR run (see below), marked `paper_denovo`, `paper_MEF_germline` or `new`, and with what LOCATE found in that sample |

Calls match within 100 bp and when the TE class is the same (`--window`, `--any-class`).

**TLDR rerun.** The workflow also runs TLDR (`tldr: run: true`), as the paper did. `compare_to_paper.py` applies the paper's own steps to `results/tldr/tldr.table.txt`:
1. its call filters (`Family` not NA, `Remappable`, `UnmapCover` ≥ 0.5, `LengthIns` ≥ 100, `EndTE` − `StartTE` ≥ 100, a strand, `SpanReads` ≥ 1);
2. the truncation filter below, using TLDR's `StartTE`/`EndTE` and the consensus lengths in `resources/genome/tldr_te.fa`;
3. its de novo rule: reads in exactly one sample, which is a miPSC line, and `NonRef` = NA (not a known non-reference insertion).

This separates differences between callers (LOCATE vs TLDR) from differences between runs (the paper's TLDR vs this one). The results go into `germline_mef.tsv` and `germline_recall.tsv` (`tldr_rerun_*`: found in the MEFs with the call filters passed), `denovo.tsv` (`tldr_rerun`: `denovo`, a failed filter, `also_in_other_samples`, `known_nonref`, `other_samples_only` or `none`), `per_sample.tsv` and `tldr_rerun_denovo.tsv`. `summary.txt` adds the paper's germline numbers for the rerun: insertions in the MEFs (paper 3,975), the fraction known (86.3%) and the fraction found in each miPSC line (99.6%).

As a check, the steps were run on a TLDR table built from the paper's own Supplementary Data 3 and 4. They give back its 3,975 MEF insertions, 86.3%, 99.6% and all 43 de novo insertions (34 control, 9 lamivudine).

**Truncation filter.** Before designating de novo insertions, the paper removed 3′-truncated insertions, and B1/B2 insertions 5′-truncated by more than 2 bp. The workflow does not filter on truncation, so `compare_to_paper.py` applies the same rule to the workflow's sample-specific calls and reports the results with and without it. It uses the TE consensus coordinates in LOCATE's `target_region` (`te_start`, `te_end`):

| `paper_filter` | Meaning | Kept |
|---|---|---|
| `pass` | not truncated by the rule below | yes |
| `3p_truncated` | the TE alignment ends more than `--three-prime-tolerance` bp (default 100) before the consensus 3′ end. The paper gives no number, but its 43 de novo insertions lack up to 74 bp of the L1 consensus 3′ end (Supplementary Data 3, against TLDR's `teref.mouse.fa`), so its cutoff was at least that | no |
| `sine_5p_truncated` | a SINE that starts after consensus position `--sine-five-prime-max` (default 2, as in the paper) | no |
| `3p_unknown`, `sine_5p_unknown` | truncated by the rule, but LOCATE could not see that end of the insertion (`truncation` = `3p_unknown`, `5p_unknown` or `5p3p_unknown`), so the TE may be complete | yes |
| `no_te_alignment` | no TE consensus coordinates (e.g. poly(A) only); the paper required ≥ 100 bp aligned to the TE | no |

Consensus lengths come from the workflow's TE library (`resources/genome/te.fa`, or `--te-fasta`).

## What to expect

- **Different callers.** LOCATE assembles each insertion and filters with machine-learning models trained on human data; TLDR does neither. Exact agreement is not expected, especially for the de novo calls: almost all of them have one spanning read, which is the hardest case for any caller. The paper could PCR-validate only 3 of the 43.
- **Low parental depth.** The MEFs have about 13× coverage. Parental insertions on few reads that the workflow misses there become false sample-specific calls in the miPSCs; `workflow_specific.tsv` flags these as `paper_MEF_germline`.
- **TLDR** is the paper's caller, so `results/tldr/` should come close to the paper's tables, and `caller_consensus.tsv` shows which of them LOCATE also finds. It will not match exactly: the reads were aligned with minimap2 2.28 (the paper: 2.20), MAFFT is 7.525, and TLDR's clusters depend on the order of the reads.
- **Only 12 TE families** are in the library, as in the paper, so neither tool reports other families (e.g. other ERVs).
- **Methylation** is off: the ENA FASTQ has no MM/ML tags. To reproduce Fig. 4, download with `--fast5` and run [basecall_5mC.sh](basecall_5mC.sh) (Dorado R9.4.1 model with 5mCG). Then set `input` in `samples.csv` to `<data>/bam/<sample>` and turn on `methylation: run` and `diff: run` (MEF `parental` vs `control`, already set). Check first that your Dorado version still offers the R9.4.1 models (`dorado download --list`).

## Files

| File | Purpose |
|---|---|
| [runs.tsv](runs.tsv) | sample, condition, ENA run, tarball URL, size and md5 (from the ENA API) |
| [download_reads.sh](download_reads.sh) | download, md5 check, FASTQ (and optionally fast5) extraction |
| [repair_tarball.sh](repair_tarball.sh) | repairs a downloaded tarball with the wrong md5 by chunk-wise re-fetching (run by `download_reads.sh`) |
| [tar_member.sh](tar_member.sh) | per-file helper for the extraction (`tar --to-command`) |
| [setup_analysis.sh](setup_analysis.sh) | analysis directory with config, TE library and the paper's tables |
| [config/](config/) | workflow configuration and sample sheet template |
| [compare_to_paper.py](compare_to_paper.py), [envs/compare.yaml](envs/compare.yaml) | comparison with the paper's tables |
| [basecall_5mC.sh](basecall_5mC.sh) | optional Dorado re-basecalling with 5mCG, for the methylation step |
