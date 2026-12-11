# aou_beta
2026-12-07 (Date of Last Commit)

* Added a pipeline to export split dense MatrixTables to one VCF per BED file. This is the first stage in the small callsets series to produce a VCF, so it has no VDS-input equivalent
* Added a pipeline_version string to the workflow
* Added VCF header metadata for AC, AF, AN and homozygote_count, so that the exported header declares the correct Number and Description for each field
* Added a check that rejects an input manifest whose keys are not the three expected BED names
* Added a pre-flight check covering every output VCF and the json manifest, so that a path collision fails before any VCF is exported rather than after the largest one has been written
* Added validation of the chromosome input against chr1-chr22, chrX, chrY and chrM
* Fixed the json manifest staging path, which omitted the chromosome and caused the task to fail after an otherwise successful Dataproc job
* Fixed the Dataproc submission so that a failed job fails the task
* Left VCF indexing out of this pipeline deliberately. Index the output VCFs with tabix or bcftools as a separate non-Hail step
