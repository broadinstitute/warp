# 1.1.0
2026-12-08 (Date of Last Commit)

* Use predefined machine types with WDL-implemented retry for Phase task specified by VM tier input
* Fetch the GCS access token before enabling command tracing in `GLIMPSE2Phase` and `UpdateHeader`, so that it is not written to the task log

# 1.0.5
2026-10-30 (Date of Last Commit)

* Updated tasks in the imported Glimpse2SVImputationTasks that are not used in this workflow

# 1.0.4
2026-10-19 (Date of Last Commit)

* Updated a task in the imported Glimpse2SVImputationTasks that is not used in this workflow

# 1.0.3
2026-10-13 (Date of Last Commit)

* Updated a task in the imported Glimpse2SVImputationTasks that is not used in this workflow

# 1.0.2
2026-09-24 (Date of Last Commit)

* Updated a task in the imported Glimpse2SVImputationTasks that is not used in this workflow

# 1.0.1
2026-09-23 (Date of Last Commit)

* Change resource VCF, update pop-glimpse2 tool Docker, and update annotation recomputation to fix INFO field determination in `PopAndMarginalizeCollisions`

# 1.0.0
2026-09-09 (Date of Last Commit)

* Initial version for teaspoons prod release

# 0.0.20
2026-08-31 (Date of Last Commit)

* Rename local task outputs and workflow wiring from `*_vcf` to `*_bcf` for phase, ligate, pop, and concat steps.
* Rename `UpdateHeader` inputs to `source_header_vcf` and `to_be_reheadered_bcf` and propagate the new names through command usage.
* update variable names to vcf_or_bcf for any variable that can be either

# 0.0.19
2026-08-28 (Date of Last Commit)

* optionally use base glimpse phase memory from chunk panel json if available, otherwise default to 16 GB.
* remove `boot_disk_gb` from tasks

# 0.0.18
2026-08-27 (Date of Last Commit)

* Rename input `output_prefix` to `output_basename`

# 0.0.17
2026-08-20 (Date of Last Commit)

* Updated Glimpse2SVImputationTasks dependency (sample_ids no longer required as a input)

# 0.0.16
2026-08-18 (Date of Last Commit)

* Adds an optional pipeline_header_line input to the WDL

# 0.0.15
2026-08-17 (Date of Last Commit)

* Replace `$(nproc)` in `GLIMPSE2Ligate` with an explicit `cpu` task input referenced directly in the `--threads` argument, so thread count always matches the task's allocated cpu
* Remove hardcoded `--threads` from `ConcatPopAndMarginalizeCollisions` call's `extra_args`, now supplied automatically by the `ConcatVcfs` task

# 0.0.14
2026-08-17 (Date of Last Commit)

* make all task disk sizes dynamic and set bootDiskSizeGb to 0

# 0.0.13
2026-08-13 (Date of Last Commit)

* Remove preemptible tries for `GLIMPSE2Ligate` task
* Lower `PopAndMarginalizeCollisions` task memory to 6 GiB

# 0.0.12
2026-08-12 (Date of Last Commit)

* remove use of concat wdl and replace it with concat task from shared task wdl

# 0.0.11
2026-08-09 (Date of Last Commit)

* increase Glimpse2Phase task disk size by 20GB

# 0.0.10
2026-08-06 (Date of Last Commit)

* Update Glimpse2Ligate task memory to 18gb

# 0.0.9
2026-08-05 (Date of Last Commit)

* move re-headering commands from glimpsephase task to their own task
* add UpdateVcfSequenceDictionary to new reheadering task to keep contig header consistent across runs

# 0.0.8
2026-08-04 (Date of Last Commit)

* Update Glimpse2Phase task to stream input BCF file instead of localizing it

# 0.0.7
2026-08-03 (Date of Last Commit)

* Updated Glimpse2Phase task max retries and preemptible count

# 0.0.6
2026-07-31 (Date of Last Commit)

* removed unused `chunks_tsv` field from `ChunkedPanelChromosome` struct

# 0.0.5
2026-07-23 (Date of Last Commit)

* Update workflow to process array of chromosomes instead of just one
* remove unused remapping calls/task/input that were at the end of the workflow

# 0.0.4
2026-07-21 (Date of Last Commit)

* Set `noAddress` to true in tasks

# 0.0.3
2026-07-17 (Date of Last Commit)

* Updated tasks to use the official bcftools-vcftools and sv-imputation-rust-tools docker images
* sv-imputation-rust-tools contains the 3 rust binaries and tasks have been updated accordingly 
to use the binaries from this image instead of building them in the pipeline

# 0.0.2
2026-07-16 (Date of Last Commit)

* Set cpu/threads and seed for GlimpsePhase

# 0.0.1
2026-07-08 (Date of Last Commit)

* Early draft of the glimpse sv imputation pipeline (putting this here to satisfy PR checks for now)
