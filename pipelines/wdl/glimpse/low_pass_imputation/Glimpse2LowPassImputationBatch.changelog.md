# 2.1.0
2026-12-08 (Date of Last Commit)

### Breaking changes
* Use predefined machine types with WDL-implemented retry for Phase task specified by VM tier input

# 2.0.0
2026-12-02 (Date of Last Commit)

### Breaking changes
* Added required ref_dict input for header generation
* Replaced the ligated VCF outputs with imputed_contig_ligated_bcfs and imputed_contig_ligated_bcf_indices, returning BCF files and CSI indexes instead of VCF files and their indexes

### Additional changes
* Moved UpdateHeader from the top-level workflow into this workflow
* Added optional pipeline_header_line input for header generation
* Remove unused input `gatk_docker`

# 1.1.1
2026-09-23 (Date of Last Commit)

* Remove -i flag from bcftools call task

# 1.1.0
2026-08-26 (Date of Last Commit)

* Remove sample_id from tasks
* Use sample_id found in CRAM as the identifier in `BcftoolsMpileup` task
* Remove unused `SplitIntoBatches` task

# 1.0.4
2026-08-12 (Date of Last Commit)

* Add hyphen to "low pass" -> "low-pass" in workflow header comment

# 1.0.3
2026-08-01 (Date of Last Commit)

* update bcftools docker image from v1.21 to v1.24

# 1.0.2
2026-07-28 (Date of Last Commit)

* increase disk provided to glimpse phase task
* remove glimpse docker image default value

# 1.0.1
2026-07-12 (Date of Last Commit)

* lower disk provided to glimpse phase task

# 1.0.0
2026-06-30 (Date of Last Commit)

* update version for teaspoons prod release
* update glimpse docker image to encompass vcf streaming fixes

# 0.0.11
2026-06-22 (Date of Last Commit)

* pre chunk each cram before passing it to mpileup

# 0.0.10
2026-06-12 (Date of Last Commit)

* remove unnecessary inputs from GlimpsePhase task to reduce cromwell metadata writing

# 0.0.9
2026-06-03 (Date of Last Commit)

* add seed input to glimpse phase task

# 0.0.8
2026-05-27 (Date of Last Commit)

* remove coverage metrics from glimpse phase task

# 0.0.7
2026-05-22 (Date of Last Commit)

* Moves the VCF header reformatting step in GlimpseLigate to its own separate task that is called from main Glimpse2LowPassImputation workflow.

# 0.0.6
2026-05-20 (Date of Last Commit)

* Updated wdl to use latest version of the Glimpse imputation image that is generated from GHA in warp-tools repo
* Updated CollectQCMetrics task to use mirror.gcr.io version of Hail image

# 0.0.5
2026-05-17 (Date of Last Commit)

* add glimpse_phase_cpu_override workflow input for mostly testing purposes

# 0.0.4
2026-05-14 (Date of Last Commit)

* pointed to correct default GLIMPSE docker image

# 0.0.3
2026-05-13 (Date of Last Commit)

* updates to support a newer version of the GLIMPSE docker image, which includes a fix for non-deterministic output during phasing when using 1 CPU.

# 0.0.2
2026-05-11 (Date of Last Commit)

* update GlimpsePhase task to use memory from ComputeShardsAndMemoryPerShard task

# 0.0.1
2026-04-30 (Date of Last Commit)

* initial implementation of low-pass imputation batch wdl. this wdl will run the low-pass imputation workflow on a batch of samples.
