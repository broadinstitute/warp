# 2.1.0
2026-11-23 (Date of Last Commit)

* Updated the shared Optimus workflow to support configurable h5ad metadata key names; SlideTags does not set the new inputs, so the key names are unchanged
* When `gex_nhash_id` is unset, the h5ad no longer includes an `NHashID` key with the value `NA`
* The `gex_nhash_id` input now tolerates spaces between comma-separated library aliquot IDs (e.g. `LA-x, LA-y`); spaces are stripped before use, so output is unchanged for existing inputs
* Updated the warp-tools Docker image used by Optimus to 2.8.0

# 2.0.4
2026-10-08 (Date of Last Commit)

* Added optional `emptydrops_seed` input, passed to Optimus, that makes emptyDrops p-values reproducible when `counting_mode` = "sc_rna"; unset (the default) keeps the existing nondeterministic behavior. Default `sn_rna` runs are unaffected

# 2.0.3
2026-09-16 (Date of Last Commit)

* Updated the warp-tools Docker image to 2.7.1 (Debian bookworm base); no functional impact on pipeline outputs

# 2.0.2
2026-07-10 (Date of Last Commit)

* Bumped for the shared `checkOptimusInput` change: an unspecified `tenx_chemistry_subversion` now defaults to the `v4_TRU` (Cell Ranger v9.0+) whitelist; affects v4 runs only

# 2.0.1
2026-05-15 (Date of Last Commit)

* Updated shared dependency CheckInputs.wdl to support 10x v4 (GEM-X) chemistry; no functional impact on SlideTags outputs

# 2.0.0
2026-04-02 (Date of Last Commit)

* Removed the `count_exons` input from the SlideTags workflow following its removal from Optimus v9.0.0. Default behavior is unchanged (the default was `false`).

# 1.0.9
2026-04-21 (Date of Last Commit)

* Updated PairedTag to align with upstream task dependency changes; this does not affect the outputs of the pipeline

# 1.0.8
2026-02-24 (Date of Last Commit)

* Added 2 new outputs to Multiome.wdl: gex_whitelist_used and atac_whitelist_used; these outputs indicate the whitelist used for the gene expression and ATAC pipelines, respectively. This change is provenance-only and introduces no functional changes to pipeline outputs
* Added whitelist provenance tracking to JoinMultiomeBarcodes by storing the GEX and ATAC whitelist paths in the h5ad unstructured metadata (.uns). This change is provenance-only and introduces no functional changes to pipeline outputs

# 1.0.7
2026-01-26 (Date of Last Commit)

* Moved inputs into new Google buckets. This change does not affect the outputs of the pipeline
* Added an optional input, billing_project, to specify a billing project when accessing files in a requester pays bucket. This change does not affect the outputs of the pipeline

# 1.0.6
2026-01-22 (Date of Last Commit)

* Added a new, defaulted input cellbender_memory_GB to Optimus; this does not affect the outputs of this pipeline
* Added a task level input, mem_size, to StarSoloFastq to expose memory settings; this does not affect the outputs of this pipeline

# 1.0.5
2025-10-24 (Date of Last Commit)

* Updated the positioning.wdl code to the latest version from the Macosko Lab repository to incorporate recent improvements

# 1.0.4
2025-10-03 (Date of Last Commit)

* Reorganized pipelines into the wdl  directory

# 1.0.3
2025-09-25 (Date of Last Commit)

* Updated the positioning.wdl code to the latest version from the Macosko Lab repository to incorporate recent improvements: added DropSift support, fixed various bugs. The Positioning script produces more metadata, saves new plotting output, and runs a more efficient algorithm

# 1.0.2
2025-07-31 (Date of Last Commit)

* Added a new optional input parameter, cellbender_hardware_memory_GB, to the CellBender tasks in the Optimus.wdl; this allows users to specify the hardware memory in GB for the CellBender tasks. The default value is set to 32 GB.

# 1.0.1
2025-06-20 (Date of Last Commit)

* Added reference genome/GTF headers to fragment file via new string inputs; this change does not affect this pipeline

# 1.0.0
2025-06-12 (Date of Last Commit)

* The first major version release for the Slide-Tags pipeline.