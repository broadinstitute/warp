

## Imputation Beagle Summary

The ImputationBeagle workflow (v3.0.0) is a WDL-based pipeline for genotype imputation using [Beagle](https://faculty.washington.edu/browning/beagle/beagle.html). This workflow processes multi-sample VCF files, performing phasing and imputation by chromosome chunks to increase genetic variant resolution.

The workflow divides each chromosome into chunks, phases and imputes variants using the reference panel, and then combines results back into a complete multi-sample VCF.

### Pipeline Features

This workflow leverages Beagle's advanced algorithms for phasing and imputation while incorporating robust quality control measures and scalable processing architecture.

| Pipeline features       | Description                                                                                         | Source                                                                        |
|-------------------------|-----------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------|
| Assay type              | Genotype imputation using phased reference panels                                                   | [Beagle](https://faculty.washington.edu/browning/beagle/beagle.html)          |
| Overall workflow        | Sample counting, chunking, phasing, imputation, and post-processing                                 | Code available in the provided WDL script                                     |
| Workflow language       | WDL 1.0                                                                                             | [openWDL](https://github.com/openwdl/wdl)                                     |
| Sub-workflows           | Imports tasks from ImputationTasks.wdl and ImputationBeagleTasks.wdl                                | Referenced in the workflow                                                    |
| Genomic processing      | Chromosome-based chunking with overlap to reduce edge effects                                       | Defined in workflow processing logic                                          |
| Reference resources     | Reference panels (bref3 format), genetic maps, and reference dictionary                             | Referenced as input parameters                                                |
| Algorithms              | Beagle phasing and imputation                                                                       | [Browning et al.](https://faculty.washington.edu/browning/beagle/beagle.html) |
| Quality control         | Variant counting and chunk validation before costly operations                                      | Implemented in CheckChunks task                                               |
| Scalability             | Dynamic CPU/memory allocation based on sample count                                                 | Resource scaling logic in workflow                                            |
| Data input file format  | Multi-sample Array VCF                                                                              | Standard genotype format                                                      |
| Data output file format | Imputed VCF with index and QC information                                                           | Standard output formats                                                       |
| Post-processing         | Updating headers                                                                                    | GATK-based processing                                                         |
| Containers              | GATK Docker (4.6.0.0) and Ubuntu Docker (20.04)                                                     | Specified in the workflow                                                     |
| Resource optimization   | Parallelization by chromosome and chunks both positionally and by sample with preemptible execution | Architecture of workflow                                                      |

### Inputs

The Beagle workflow takes several inputs to perform genotype imputation effectively. These inputs include the source VCF data, reference materials for alignment and phasing, and optional configuration parameters that control the chunking strategy and processing behavior.

| Input                         | Description                                                              |
|-------------------------------|--------------------------------------------------------------------------|
| `multi_sample_vcf`            | Multi-sample VCF file containing genotype data                           |
| `ref_dict`                    | Reference dictionary for contig information and header updating          |
| `contigs`                     | Array of allowed contigs/chromosomes to process                          |
| `reference_panel_path_prefix` | Path and prefix to reference panel files in bucket                       |
| `genetic_maps_path`           | Path to genetic maps for all contigs                                     |
| `output_basename`             | Basename for intermediate and output files                               |
| `chunkLength`                 | Length of chunks for processing (default: 25,000,000)                    |
| `chunkOverlaps`               | Overlap padding to reduce edge effects (default: 2,000,000)              |
| `sample_chunk_size`           | Number of samples to chunk by when processing (default: 1,000)           |
| `pipeline_header_line`        | Optional additional header lines to add to the output VCF                |
| `min_dr2_for_inclusion`       | Min value of DR2 to include in final output (default: 0.0)               |
| `bref3_suffix`                | File extension for reference panel bref3 files (default: .bref3)         |
| `unique_variant_ids_suffix`   | File extension for unique variant ID files (default: .unique_variants)   |
| `gatk_docker`                 | GATK Docker image (default: us.gcr.io/broad-gatk/gatk:4.6.0.0)           |
| `ubuntu_docker`               | Ubuntu Docker image (default: us.gcr.io/broad-dsde-methods/ubuntu:20.04) |
| `error_count_override`        | Optional override for error count threshold                              |
| `beagle_cpu`                  | Number of cpus to use for Beagle Phase and Impute tasks (default: 8)     |
| `beagle_phase_initial_machine_type`   | Machine type for first attempt of Beagle Phase task (default: c3d-standard-8)       |
| `beagle_phase_retry_machine_type`     | Machine type for retry of Beagle Phase task (default: c3d-highmem-8)                |
| `beagle_impute_initial_machine_type`  | Machine type for first attempt of Beagle Impute task (default: c3d-standard-8)      |
| `beagle_impute_retry_machine_type`    | Machine type for retry of Beagle Impute task (default: c3d-highmem-8)               |

### Workflow Tasks

The Beagle workflow consists of multiple interconnected tasks that work together to process VCF data through preparation, quality control, imputation, and post-processing stages.

| Task                                       | Purpose                                                                            | Input Dependencies                              | Key Function                                                                 |
|--------------------------------------------|------------------------------------------------------------------------------------|-------------------------------------------------|------------------------------------------------------------------------------|
| `CountSamples`                             | Count number of samples in input VCF                                               | multi_sample_vcf                                | Determines resource allocation for downstream tasks                          |
| `CreateVcfIndex`                           | Index the input VCF file                                                           | multi_sample_vcf                                | Creates index for efficient VCF access                                       |
| `CalculateContigsToProcess`                | Determine which contigs will be processed by the workflow                          | multi_sample_vcf, contigs                       | Extracts contigs from input VCF and filters by allowed contigs               |
| `CalculateChromosomeLength`                | Calculate length of each chromosome                                                | ref_dict, contig                                | Determines number of chunks needed per chromosome                            |
| `GenerateChunk`                            | Create chunked VCF files with overlaps                                             | indexed VCF, coordinates                        | Splits chromosomes into processable chunks                                   |
| `ExtractUniqueVariantIds`                  | Extract unique variant IDs from VCFs                                               | VCF file                                        | Creates lists of unique variants in CHROM:POS:REF:ALT format                 |
| `CountUniqueVariantIdsInOverlap`           | Count variants in chunks vs reference panel                                        | unique variant ID lists                         | Quality control for chunk validity using unique variant IDs                  |
| `CheckChunks`                              | Validate chunk quality                                                             | variant counts                                  | Ensures chunks meet quality thresholds                                       |
| `CountValidContigChunks`                   | Count number of valid chunks per contig                                            | validation boolean array                        | Tracks valid chunks for metrics aggregation                                  |
| `StoreMetricsInfo`                         | Store chunk and contig metadata and QC metrics                                     | chunk and contig information                    | Creates chunk-level and contig-level metrics files                           |
| `ErrorWithMessageIfErrorCountNotZero`      | Fail workflow if CheckChunks fail                                                  | error counts                                    | Quality control gate before expensive operations                             |
| `SelectSamplesWithCut`                     | Splits vcf into chunks of samples using `cut`                                      | chunk VCF                                       | helps with scaling the wdl                                                   |
| `Phase`                                    | Phase genotypes using Beagle                                                       | chunk VCF, reference panel, genetic map         | Determines haplotype phase for imputation                                    |
| `Impute`                                   | Impute missing genotypes using Beagle                                              | phased VCF, reference panel                     | Main imputation step                                                         |
| `LocalizeAndSubsetVcfToRegion`             | Remove overlap region from imputed VCF                                             | imputed VCF                                     | Makes sure variants are not counted multiple times due to padding            |
| `QuerySampleChunkedVcfForReannotation`     | Retrieve DS/AP1/AP2 annotations from sample chunked VCFs for processing AF and DR2 | imputed VCF                                     | Part of the merging process of sample chunked VCFs                           |
| `RemoveAPAnnotations`                      | Remove AP1 and AP2 annotations from imputed VCF                                    | imputed VCF                                     | Cuts down on size of vcf for following intermediate steps                    |
| `RecalculateDR2AndAFChunked`               | Recalculates DR2 and AF for sample merged VCF                                      | QueryMergedVcfForReannotation output query file | Summarizes statistics necessary to merge back sample chunked VCFs            |
| `MergeSampleChunksVcfsWithPaste`           | Merge sample chunked VCFs with `Paste`                                             | sample chunked VCFs                             | Merges sample chunked VCFs back together                                     |
| `IndexMergedSampleChunksVcfs`              | Create an index for merged sample merged VCF                                       | merged sample chunked VCFs                      | Indexes are useful for downstream processing                                 |
| `AggregateChunkedDR2AndAF`                 | Calculate site level values for AF and DR2 using split chunk numbers               | sample chunk DS, AP1, AP2 summarized values     | Allows us to calculate site level annotations across the sample chunked vcfs |
| `ReannotateDR2AndAF`                       | apply calculated AF and DR2 annotations to merged VCF                              | Aggregated DR2 and AF annotation file           | We now have a fully merged, correctly annotated vcf                          |
| `FilterVcfByDR2`                           | Filter variants by DR2 threshold                                                   | imputed VCF, min_dr2_for_inclusion              | Removes variants below provided min_dr2_for_inclusion value                  |
| `UpdateHeader`                             | Update VCF header with reference info                                              | imputed VCF, ref_dict                           | Ensures proper VCF formatting                                                |
| `SelectVariantRecordsOnly`                 | Create a VCF with only variant sites                                               | imputed VCF                                     | Generates a VCF that only has variant sites                                  |
| `CreateHomRefSitesOnlyVcf`                 | Create a VCF with only homozygous reference sites                                  | imputed VCF                                     | Generates a VCF that only has homozygous reference sites                     |
| `GatherVcfsNoIndex`                        | Combine all chromosome chunks, variants only                                       | all processed chunks                            | Creates final output VCF                                                     |
| `IndexMergedSampleChunksVcfs`              | Create an index for imputed output                                                 | final output VCF                                | Indexes are useful for downstream processing                                 |
| `GatherHomRefSitesOnlyVcfs`                | Combine all chromosome chunks, homozygous reference sites only                     | all processed chunks                            | Creates sites only homozygous reference output VCF                           |
| `CreateIndexForGatheredVcfHomRefSitesOnly` | Create an index for homozygous reference sites only VCF                            | final output VCF                                | Indexes are useful for downstream processing                                 |


### Outputs

Upon successful completion, the workflow produces a fully imputed multi-sample VCF file along with supporting files for downstream analysis. The primary outputs include the final imputed VCF with its index file and some quality control information about the processing chunks.

| Output                                 | Description                                                                                                                                                                          |
|----------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `imputed_multi_sample_vcf`             | Final imputed multi-sample WGS VCF file, only contains variant records                                                                                                               |
| `imputed_multi_sample_vcf_index`       | Index file for the imputed VCF                                                                                                                                                       |
| `imputed_hom_ref_sites_only_vcf`       | Sites only VCF that contains sites where all samples are homozygous reference                                                                                                        |
| `imputed_hom_ref_sites_only_vcf_index` | Index file for hom ref sites only VCF                                                                                                                                                |
| `chunks_info`                          | TSV containing chunk-level metrics: intervals, variant counts per chunk (filtered input and overlap with reference panel), and QC status                                             |
| `contigs_info`                         | TSV containing contig-level (chromosome-level) aggregated metrics: total variant counts in raw input, filtered input, and overlap with reference panel for each processed chromosome |


## ArrayImputationQuotaConsumed summary

The ArrayImputationQuotaConsumed pipeline is used by the _All of Us_ + AnVIL Imputation Service and calculates the number of samples in the input multi-sample VCF, which is the metric used by the service for ImputationBeagle (array_imputation) pipeline quota.


## ArrayImputationQC summary

The ArrayImputationQC pipeline is used by the _All of Us_ + AnVIL Imputation Service and runs various Quality Control checks on the input multi-sample VCF. Checks include:
- vcf version 4.x
- hg38 chromosome names
- variants on at least one of the hg38 canonical chromosomes
- is not a WGS array vcf (has no more than 10 million records)
- sorted positions
- BGZF compression
