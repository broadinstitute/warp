# aou_beta
2026-12-07 (Date of Last Commit)

* Initial beta release of the pipeline to export dense bed MatrixTables to split dense MatrixTables
* Recomputes variant summary fields (AC, AF, AN, homozygote_count) after splitting
* Added pipeline_version string to the workflow
* Forked the pipeline to serve phased per-chromosome VCF input alongside the VDS-input sibling
* Updated the Hail Dataproc docker image from 0.2.125 to 0.2.134
* Added a check that rejects an input manifest whose keys are not the three expected BED names. Passing an upstream stage's manifest previously produced incorrectly named outputs with no error at all
* Added row count logging on both sides of the multiallelic split, so that the expected relationship between input and output row counts can be checked from the job log
* Added the json manifest path to the pre-flight output check. A manifest path collision previously surfaced only after every MatrixTable had been written
* Fixed the Dataproc submission so that a failed job fails the task
