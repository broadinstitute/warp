# aou_beta
2026-12-07 (Date of Last Commit)

* Initial beta release of the pipeline to export basis MatrixTable to dense bed MatrixTables
* Added pipeline_version string to the workflow
* Forked the pipeline to serve phased per-chromosome VCF input alongside the VDS-input sibling
* Updated the Hail Dataproc docker image from 0.2.125 to 0.2.134
* Added row and sample count logging after each dense MatrixTable write, so that a run reports what it produced rather than only that it finished
* Added the json manifest path to the pre-flight output check. A manifest path collision previously surfaced only after every MatrixTable had been written
* Fixed the Dataproc submission so that a failed job fails the task
