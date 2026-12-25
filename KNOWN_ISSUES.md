# Known issues

Open problems to verify and resolve later.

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
