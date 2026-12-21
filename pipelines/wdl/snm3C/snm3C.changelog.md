# 5.0.0
2026-12-21 (Date of Last Commit)

### Breaking changes

* Replaced the ALLC outputs with cytozip .cz; the pipeline now calls cytozip's bam_to_cz in mc_cov mode instead of allcools bam-to-allc, and the unique_reads_cgn_extraction_allc_array and unique_reads_cgn_extraction_tbi_array outputs are replaced by cz_array and cz_count_tar_array
* Removed the CGN context-specific ALLC outputs; the unique_reads_cgn_extraction_allc_extract_array and unique_reads_cgn_extraction_tbi_extract_array outputs and the allcools extract-allc step that produced them are no longer part of the pipeline
* Removed the Azure container registry prefix and restricted the cloud_provider input to "gcp"; WARP no longer runs snm3C on Azure, and the pipeline's images are now pinned by digest, which addresses a manifest in one registry and so could not resolve in another. The input is kept so existing configurations still submit, but "azure" now fails with a message instead of failing on image pull
* Removed the compress_level input, which configured ALLC output compression and has no cytozip equivalent
* Added a required reference_cz input, the .cz listing every cytosine position in genome_fa, supplied as a <scheme>://<path> URI; mc_cov mode stores only the mc and cov columns and recovers positions from this file, so the .cz outputs cannot be read or converted back to ALLC without it
* Changed the cytozip conversion to restrict the pileup to the contigs listed in chromosome_sizes, which allcools bam-to-allc did through --chrom_size_path; the per-cell count tables, and therefore the mC fraction columns of MappingSummary, are now accumulated over that contig list rather than over every contig in genome_fa; the Lambda columns are not affected by the list, because cytozip counts the chrL spike-in for them whenever genome_fa holds the contig
* Changed the UniqueMappingRate, MultiMappingRate and OverallMappingRate columns of MappingSummary; the cemba_data revision in the new Docker image no longer adds the single-end mate count to the paired-end read total when computing the denominator, so these three rates increase, and all mapping rates are now reported to two decimal places instead of being rounded to whole numbers

### Additional changes

* Updated the m3c-yap-hisat Docker image to 2.7.0-2.2.1-1796843255, which adds cytozip 0.4.5, moves cemba_data to the 1.8.3 release whose snm3c_summary can build MappingSummary from cytozip counts, and pins every dependency in the conda environment so that rebuilds stop drifting
* Added an explicit count_fmt of "B" to the bam_to_cz call; this is cytozip's own default and changes no output, but records the one-byte mc and cov encoding as a deliberate choice for per-cell data
* Changed the Summary task to call snm3c_summary with mc_format set to cz so that methylation metrics are read from the cytozip count files
* Added eighteen Lambda context columns to MappingSummary, which the new cemba_data revision emits for the lambda spike-in; they are zero for references without a chrL contig
* Changed the per-batch cytozip count archive to be named <plate_id>.<batch>.cz.count.tar.gz rather than <plate_id>.cz.count.tar.gz, so that the files in cz_count_tar_array no longer share one name and overwrite each other when a consumer copies them into a single destination
* Added a cz_reference_metadata output, a per-plate text file identifying the reference_cz the .cz files were encoded against: the URI it can be fetched from, its md5, the cytozip version that built it, and its primary-chromosome cytosine counts; the md5 identifies the file, and the counts are a structural cross-check for a reference that has been rebuilt and no longer matches byte for byte
* Added a per-cell completion check to Merge_sort_analyze, which now fails the task when a cell does not finish; the task waits on its parallel workers with a bare wait, whose exit status is always zero, so a cell that failed after its name-sorted BAM and contact files were written passed the existing output counts and was silently dropped from the .cz archive
* Changed the way the reference location reaches the task commands; it is now written to a file through a heredoc whose body bash does not expand, rather than being interpolated into a command that bash then expands. A URI holding a command substitution was previously executed before being recorded, so an object name containing $(...) or backticks was published as the result of running it rather than as the path
* Added the reference's location to the header of every .cz output, so a .cz file separated from the rest of the run still names the reference it has to be decoded against; the record is informational, since czip to_bgzip takes the reference explicitly

# 4.1.1
2025-09-19 (Date of Last Commit)

* Resolved merge conflicts and reorganize WDL pipelines into unified directory

# 4.1.0
2025-08-11 (Date of Last Commit)

* Changed read threshold max from 10M to 6M in demulitiplexing step

# 4.0.5
2025-06-16 (Date of Last Commit)

* Switched the cromwell_root_dir variable to be compatabile with Google Batch

# 4.0.4
2024-08-06 (Date of Last Commit)

* Updated the Demultiplexing task in the snm3C wdl to flag when file/cell is empty

# 4.0.3
2024-08-06 (Date of Last Commit)

* Updated the Demultiplexing task in snm3C wdl to dynamically update the batch number based on the number of fastq files present

# 4.0.2
2024-07-09 (Date of Last Commit)

* Updated the snM3C wdl to run on Azure; this change does not affect the snM3C pipeline

# 4.0.1
2024-06-26 (Date of Last Commit)
* Added task to untar files and output files at cell level 

# 4.0.0
2024-03-15 (Date of Last Commit)
* Reconstructed code and merged tasks to optimize pipeline and reduce cost 

# 3.0.0
2024-02-23 (Date of Last Commit)

* Updated the snM3C docker to include the latest changes to the CEMBA repository; this impacts the scientific outputs
* Added docker as a workflow-level input
* Reverted the Hisat alignments to use the --no-repeat-index parameter

# 2.0.1
2024-2-15 (Date of Last Commit)

* Updated the snM3C task memory, disk, and CPUs

# 2.0.0
2024-2-13 (Date of Last Commit)

* Merged several tasks in snM3C.wdl to reduce the cost of running this pipeline
* Removed several final outputs from snM3C.wdl 

# 1.0.1
2024-01-31 (Date of Last Commit)

* Refactored the snM3C.wdl. The outputs of the pipeline have not been affected

# 1.0.0
2023-08-01 (Date of Last Commit)

* First release of the snM3C workflow
