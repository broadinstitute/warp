# 2.2.0
2026-12-08 (Date of Last Commit)

### Breaking changes
* Use predefined machine types with WDL-implemented retry for Phase task specified by VM tier input

# 2.1.3
2026-12-02 (Date of Last Commit)

* Updates to imported pipeline versions, no change in pipeline behavior
* Remove unused input to batch pipeline

# 2.1.2
2026-10-27 (Date of Last Commit)

* Scatter and streamline postprocessing tasks
* Set `maxRetries` >= 1 for all tasks

# 2.1.1
2026-10-19 (Date of Last Commit)

* Update quota_consumed_version to `1.0.2` and input_qc_version to `1.1.2`, which add the `raf_censoring_threshold` input

# 2.1.0
2026-10-14 (Date of Last Commit)

* Added censoring of `RAF` via removal when under threshold
* Added clipping of `AF` and `INFO` to [0, 1] in `RecomputeAndAnnotate` to fix negative epsilons from floating-point math in the latter

# 2.0.1
2026-10-01 (Date of Last Commit)

* Update input_qc_version to `1.1.1` which makes `qc_messages` output an Optional output

# 2.0.0
2026-09-28 (Date of Last Commit)

### Breaking changes
* Outputs `imputed_vcf`, `imputed_vcf_index`, and `imputed_vcf_md5sum` have been changed from `File` type to `Array[File]` type, and renamed to `imputed_vcfs`, `imputed_vcf_indexes`, and `imputed_vcf_md5sums`. The VCF outputs now contain all imputed variants and homozygous reference sites per chromosome/contig.
* The output `imputed_hom_ref_sites_only_vcf` and its index have been removed, as these data (imputed homozygous reference sites) are now included in the `imputed_vcfs` output.

# 1.1.1
2026-09-23 (Date of Last Commit)

* Update version of Glimpse2LowPassImputationBatch to remove -i flag from bcftools call task

# 1.1.0
2026-08-26 (Date of Last Commit)

* Remove sample_id input; infer sample_id from CRAM input in `mpileup` task
* Update `batch_pipeline_version` to 1.1.0 for supporting changes
* Update `input_qc_version` to 1.1.0 for supporting changes

# 1.0.7
2026-08-24 (Date of Last Commit)

* Update `quota_consumed_version` to 1.0.1

# 1.0.6
2026-08-12 (Date of Last Commit)

* Update `batch_pipeline_version` to 1.0.4 to pick up wording fix ("low pass" -> "low-pass") in `Glimpse2LowPassImputationBatch` header comment

# 1.0.5
2026-08-09 (Date of Last Commit)

* update tasks to have `noAddress: true`

# 1.0.4
2026-08-01 (Date of Last Commit)

* update docker image used for glimpse, which updates the version of bcftools from v1.21 to v1.24

# 1.0.3
2026-07-28 (Date of Last Commit)

* update docker image used for glimpse. This will include runtime optimizations
* change default sample batch size to 500

# 1.0.2
2026-07-20 (Date of Last Commit)

* Update Input QC workflow version

# 1.0.1
2026-07-12 (Date of Last Commit)

* update batch sub-workflow

# 1.0.0
2026-06-30 (Date of Last Commit)

* update glimpse docker image to encompass vcf streaming fixes
* update batch subworkflow
* update version for teaspoons prod release

# 0.0.21
2026-06-22 (Date of Last Commit)

* update batch subworkflow

# 0.0.20
2026-06-12 (Date of Last Commit)

* use file manifest instead of input arrays for submitting batches to reduce metadata writing

# 0.0.19
2026-06-03 (Date of Last Commit)

* add seed input to glimpse phase task

# 0.0.18
2026-05-27 (Date of Last Commit)

* remove coverage metrics from glimpse phase task

# 0.0.17
2026-05-22 (Date of Last Commit)

* Adds an optional pipeline_header_line input to the WDL
* Adds a new task called UpdateHeader that is called to do VCF header reformatting

# 0.0.16
2026-05-21 (Date of Last Commit)

* Added optional `info_filter_for_inclusion` input; when supplied, filters out variants with INFO score below that threshold from the output VCF before indexing and QC

# 0.0.15
2026-05-20 (Date of Last Commit)

* Updated `batch_pipeline_version` to 0.0.6 to reflect update to Glimpse and Hail docker images being used in the Batch wdl

# 0.0.14
2026-05-20 (Date of Last Commit)

* Updated `quota_consumed_version` to 0.0.3 and `input_qc_version` to 1.0.2 to reflect interface updates in auxiliary workflows

# 0.0.13
2026-05-19 (Date of Last Commit)

* Updated `ExtractAnnotations`, `RecomputeAndAnnotate`, `MergeSampleChunksVcfsWithPaste` tasks to require fewer CPUs and/or less RAM

# 0.0.12
2026-05-17 (Date of Last Commit)

* add glimpse_phase_cpu_override workflow input for mostly testing purposes

# 0.0.11
2026-05-14 (Date of Last Commit)

* Improved memory performance of RecomputeAndAnnotate to better handle large amounts of samples.
* Use correct MergeCoverageMetrics task for recombining batched outputs.

# 0.0.10
2026-05-13 (Date of Last Commit)

* Update GLIMPSE docker image to latest, which includes a fix for non-deterministic output during phasing when using 1 CPU

# 0.0.9
2026-05-11 (Date of Last Commit)

* add batch wdl pipeline version

# 0.0.8
2026-05-08 (Date of Last Commit)

* Add support for optional cram_manifest input

# 0.0.7
2026-04-30 (Date of Last Commit)

* Add batched version of the wdl, which runs n samples at a time as subworkflows and recombines their outputs.

# 0.0.6
2026-04-15 (Date of Last Commit)

* Add Input QC wdl version

# 0.0.5
2026-04-03 (Date of Last Commit)

* add quota consumed wdl version

# 0.0.4
2026-04-01 (Date of Last Commit)

* split out imputed hom ref sites to their own sites only vcf file output

# 0.0.3
2026-03-25 (Date of Last Commit)

* Reorganize wdl to be able to run on contigs more easily.  Now the workflow is fully driven by the `contigs` input
* The wdl now expects the reference related files to all live under the same cloud base path

# 0.0.2
2026-03-19 (Date of Last Commit)

* Optimizations to pipeline to run faster and more cheaply using the aou + anvil reference panel

# 0.0.1
2026-02-26 (Date of Last Commit)

* Early draft of the glimpse lowpass imputation pipeline (putting this here to satisfy PR checks for now)
