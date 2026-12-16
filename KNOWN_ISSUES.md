# Known issues

Open problems to verify and resolve later.

## sTELLeR does not scan the end of each contig (unverified)

**Status:** open; not yet verified in a run; not reported upstream.

**Source:** Copilot review of PR #2: <https://github.com/niekwit/long-read_TE/pull/2#discussion_r4847537410>

**Where:** sTELLeR at the commit this workflow pins, `248b95a` (`STELLER_COMMIT` in `workflow/rules/common.smk`). This is still the latest sTELLeR commit, from 6 Nov 2024. The repository has no forks, and none of its issues mention this.
<https://github.com/kristinebilgrav/sTELLeR/blob/248b95a56018122cff4a4d717331c7e567dbfb43/steller/variants.py#L148-L150>

```python
chr_len = contig_length[chr]
for bin in range(1, chr_len-1000000, 1000000):
    get_region(bamfile, chr, bin, bin+1000000, ...)
```

**What it seems to do.** Candidate reads are collected in 1 Mb windows, but the range stops one window early:

- the last stretch of every contig after the last full window is never queried: between a few bp and about 1 Mb;
- contigs of 1 Mb or less are not scanned at all, since the range is empty.

| Contig | Length | Windows | Not scanned |
|---|---|---|---|
| dm6 chr4 | 1,348,131 | 1 | last 348,130 bp |
| mm39 chr1 | 195,154,279 | 195 | last 154,278 bp |
| mm39 chrM | 16,299 | 0 | all |

Insertions there would be missed silently, and the sTELLeR side of `caller_concordance.tsv` would be understated.

**Possibly related, also to check:**
- Windows start at 1, not 0, in a 0-based fetch.
- A read that overlaps two windows is fetched twice, which may produce duplicate candidates.

**How to verify:**
1. Read `steller/variants.py` `main()` at the pinned commit.
2. Run sTELLeR on a BAM with a known non-reference insertion in the last few hundred kb of a chromosome, or on a contig shorter than 1 Mb, and check whether it is called. For example, the dm6 test data: an insertion on chr4 after position 1,000,001.
3. Compare with the same run after changing the loop to cover the whole contig, as below.

**Possible fixes:**
- Patch sTELLeR when the workflow clones it, with `git apply` in rule `steller_install` (as `model_training/` patches LOCATE and the simulator). No fork is needed. For example:

  ```python
  for bin in range(0, chr_len, 1000000):
      get_region(bamfile, chr, bin, min(bin + 1000000, chr_len), ...)
  ```

- Fork sTELLeR, fix it there, and pin the fork.
- Report it upstream (kristinebilgrav/sTELLeR) once verified, and pin the fixed commit if one appears.

Until then, sTELLeR calls near contig ends and on small contigs are missing. This affects only the optional sTELLeR caller, not LOCATE.

## LOCATE crashes on a sample without candidate clusters (worked around)

**Status:** worked around in the workflow; not reported upstream.

**Where:** LOCATE 1.0.0, `ParallelTaskExecutor.pyx`, `assemble_clusters` → `allocate_threads`:

```python
task_blocks = divide_tasks(high_quality_clusters.shape[0], max_workers)
thread_allocation = allocate_threads(cmd_args.num_thread - max_workers, len(task_blocks))
# allocate_threads: base_thread = total_threads // num_tasks  -> ZeroDivisionError
```

**When:** a sample has no high-quality cluster to assemble (stage 5/8): very low coverage, or a small genome or contig set. Found on 2026-12-11 with 4,000 reads per Gerdes 2022 sample aligned to mm10 chr4 only (0.01–0.05×): all five samples crashed. Real data sets are not expected to hit it.

**Workaround:** rule `locate` calls `workflow/scripts/locate_no_clusters.sh` when LOCATE fails. Only for this crash (a `ZeroDivisionError` raised from `allocate_threads` in the log), it writes a header-only `result.tsv` (LOCATE's columns) and `result.vcf`, and appends a warning to `logs/locate/{sample}.log`. Any other LOCATE error still fails the job. Patching `allocate_threads` alone would probably not be enough: `FileIO.merge_output` then concatenates per-chromosome cluster files that would all be empty.

**To do:** report upstream (red-t/LOCATE), with this log as an example.
