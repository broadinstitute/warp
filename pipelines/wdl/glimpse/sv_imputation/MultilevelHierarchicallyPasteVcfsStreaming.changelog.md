# 1.0.7
2026-12-08 (Date of Last Commit)

* Fetch the GCS access token with command tracing turned off in `MergeVcfs`, so that it is not written to the task log

# 1.0.6
2026-11-23 (Date of Last Commit)

* Fixed an erroneous assignment of `vcf_idxs_in` that used `vcfs_or_bcfs_fofn` instead of `vcf_or_bcf_idxs_fofn`

# 1.0.5
2026-10-30 (Date of Last Commit)

* Set `maxRetries` to 1 in `MergeVcfs` task

# 1.0.4
2026-10-19 (Date of Last Commit)

* Updated a task in the imported Glimpse2SVImputationTasks that is not used in this workflow

# 1.0.3
2026-10-13 (Date of Last Commit)

* Updated a task in the imported Glimpse2SVImputationTasks that is not used in this workflow

# 1.0.2
2026-09-23 (Date of Last Commit)

* Updated a task in the imported Glimpse2SVImputationTasks that is not used in this workflow

# 1.0.1
2026-09-23 (Date of Last Commit)

* Updated paste-vcfs Docker to address bug fixes in pop-glimpse2 and extract-bubble-PLs (no changes to paste-vcfs)

# 1.0.0
2026-09-09 (Date of Last Commit)

* Initial version for teaspoons prod release

# 0.0.11
2026-08-31 (Date of Last Commit)

* Rename merge outputs from `merged_vcf`/`merged_vcf_idx` to `merged_bcf`/`merged_bcf_idx`.
* Propagate BCF naming through all hierarchical merge levels and final concat wiring.
* update variable names to vcf_or_bcf for any variable that can be either

# 0.0.10
2026-08-28 (Date of Last Commit)

* remove `boot_disk_gb` from tasks

# 0.0.9
2026-08-27 (Date of Last Commit)

* Rename input `output_prefix` to `output_basename`

# 0.0.8
2026-08-20 (Date of Last Commit)

* Updated Glimpse2SVImputationTasks dependency (sample_ids no longer required as a input)

# 0.0.7
2026-08-17 (Date of Last Commit)

* Replace `$(nproc)` usages (`--threads` args and download parallelism) with an explicit `cpu` task input on `MergeVcfs` and `ConcatVcfs`, referenced directly in the command, so concurrency always matches the task's allocated cpu

# 0.0.6
2026-08-17 (Date of Last Commit)

* make all task disk sizes dynamic and set bootDiskSizeGb to 0

# 0.0.5
2026-08-13 (Date of Last Commit)

* Remove background heartbeat monitor logging from merge task

# 0.0.4
2026-08-12 (Date of Last Commit)

* moved concat task to a shared task wdl so the batch wdl can use it

# 0.0.3
2026-07-21 (Date of Last Commit)

* Set `noAddress` to true in tasks

# 0.0.2
2026-07-17 (Date of Last Commit)

* Updated tasks to use the official bcftools-vcftools and sv-imputation-rust-tools docker images
* sv-imputation-rust-tools contains the 3 rust binaries and tasks have been updated accordingly
  to use the binaries from this image instead of building them in the pipeline

# 0.0.1
2026-07-08 (Date of Last Commit)

* Early draft of the glimpse sv imputation pipeline (putting this here to satisfy PR checks for now)
