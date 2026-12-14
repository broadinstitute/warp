version 1.0

import "./Glimpse2LowPassImputationBatch.wdl" as Glimpse2LowPassImputationBatch
import "../../../../tasks/wdl/Glimpse2LowPassImputationTasks.wdl" as Glimpse2LowPassImputationTasks
import "./LowPassMultilevelHierarchicallyPasteVcfsStreaming.wdl" as MultilevelMerge

workflow Glimpse2LowPassImputation {
    String pipeline_version = "5.0.4"
    String batch_pipeline_version = "2.1.0"
    String multilevel_merge_pipeline_version = "1.0.1"
    String quota_consumed_version = "1.0.2"
    String input_qc_version = "1.1.2"

    input {
        # if multiple data types are provided, the workflow will prioritize cram/cram_indices first, then cram manifest
        Array[File]? crams
        Array[File]? cram_indices
        File? cram_manifest
        String output_basename

        # remove RAF when RAF <= raf_censoring_threshold
        Float raf_censoring_threshold = 0.0

        # Optional filter: variants with INFO score below this threshold will be excluded from the final output VCF
        Float info_filter_for_inclusion = 0.0

        Array[String] contigs
        # this is the path to a directory that contains sites vcf, sites table, and reference chunks file. should end with a "/"
        String reference_panel_prefix
        File fasta
        File fasta_index
        File ref_dict

        # optional additional header line to add to the output VCF
        String? pipeline_header_line

        Boolean impute_reference_only_variants = false
        Boolean call_indels = false

        # batch size used when calling SplitIntoBatches to make variant calls from the crams
        Int calling_batch_size = 100

        # batch size used by this gateway workflow to split very large sample lists
        Int sample_batch_size = 500

        # size of postprocessing shards
        Int postprocessing_shard_size_bp = 25000000

        # override for cpu used for glimpse phase task. Mostly used to set to 1 for determinism in testing, defaults to 4
        Int? glimpse_phase_cpu_override

        # Predefined machine types available to the GLIMPSE2 phase task, as (memory, machine type) tiers.
        # Each chunk runs on the smallest tier whose mem_gb covers its requested memory (the largest tier is
        # used if none does); see SelectGlimpsePhaseMachineTypes. To use a different machine family, add
        # intermediate sizes, or add headroom by understating mem_gb, supply a different table.
        Array[MachineTier] glimpse_phase_machine_tiers = [
            object { mem_gb: 8,   machine_type: "c3d-highcpu-4" },
            object { mem_gb: 16,  machine_type: "c3d-standard-4" },
            object { mem_gb: 32,  machine_type: "c3d-highmem-4" },
            object { mem_gb: 64,  machine_type: "c3d-highmem-8" },
            object { mem_gb: 128, machine_type: "c3d-highmem-16" },
            object { mem_gb: 240, machine_type: "c3d-highmem-30" },
            object { mem_gb: 480, machine_type: "c3d-highmem-60" }
        ]

        # WDL-level retry-on-OOM: if the first phase attempt exits with a non-zero code listed in
        # glimpse_phase_allowed_return_codes (e.g., 137 = OOM kill), the chunk is rerun once, this many tiers
        # further up the table. Set the step to 0 to disable the retry.
        Int glimpse_phase_oom_retry_tier_step = 1
        Array[Int] glimpse_phase_allowed_return_codes = [0, 137]

        # Multilevel Paste Configuration
        Array[Int] merge_batch_sizes = [100]        # adjust or add levels if needed
        Array[Boolean] merge_do_localization = [true]
        Array[Int] merge_timeouts_min = [0]

        String gatk_docker = "us.gcr.io/broad-gatk/gatk:4.6.0.0"
        String glimpse_docker = "us.gcr.io/broad-gotc-prod/imputation-glimpse2:1.3.0-8671138-1785933808"
        String docker_merge = "us.gcr.io/broad-dsde-methods/samtools-suite:v1.1"
    }

    if (defined(crams)) {
        call Glimpse2LowPassImputationTasks.ConvertInputArraysToManifest {
            input:
                cram_paths = select_first([crams]),
                cram_index_paths = select_first([cram_indices])
        }
    }

    # if neither crams (and cram_indices) nor cram_manifest is provided the workflow will fail at runtime
    File cram_manifest_to_use = select_first([ConvertInputArraysToManifest.output_manifest, cram_manifest])

    call Glimpse2LowPassImputationTasks.SplitCramManifestIntoBatches as SplitIntoSampleBatches {
        input:
            batch_size = sample_batch_size,
            cram_manifest = cram_manifest_to_use
    }
    
    Boolean multiple_batches = length(SplitIntoSampleBatches.cram_manifest_batches) > 1

    scatter(batch_idx in range(length(SplitIntoSampleBatches.cram_manifest_batches))) {
        call Glimpse2LowPassImputationBatch.Glimpse2LowPassImputationBatch as RunBatch {
            input:
                contigs = contigs,
                reference_panel_prefix = reference_panel_prefix,
                cram_manifest = SplitIntoSampleBatches.cram_manifest_batches[batch_idx],
                fasta = fasta,
                fasta_index = fasta_index,
                output_basename = output_basename + ".batch_" + batch_idx,
                ref_dict = ref_dict,
                pipeline_header_line = pipeline_header_line,
                impute_reference_only_variants = impute_reference_only_variants,
                call_indels = call_indels,
                calling_batch_size = calling_batch_size,
                glimpse_phase_cpu_override = glimpse_phase_cpu_override,
                glimpse_phase_machine_tiers = glimpse_phase_machine_tiers,
                glimpse_phase_oom_retry_tier_step = glimpse_phase_oom_retry_tier_step,
                glimpse_phase_allowed_return_codes = glimpse_phase_allowed_return_codes,
                glimpse_docker = glimpse_docker
        }
    }

    # Transpose from [batch x contig] to [contig x batch], then paste sample columns together per contig.
    # Use the raw ligated BCFs (all sites) — every batch is imputed to the same reference panel sites,
    # so site lists are identical across batches and the paste md5sum check will pass.
    scatter(contig_idx in range(length(contigs))) {
        Array[File] batch_bcfs_for_contig = transpose(RunBatch.imputed_contig_ligated_bcfs)[contig_idx]
        Array[File] batch_bcf_indices_for_contig = transpose(RunBatch.imputed_contig_ligated_bcf_indices)[contig_idx]
        Array[File] batch_text_headers_for_contig = transpose(RunBatch.updated_headers)[contig_idx]

        Array[File] glimpse3_batch_bcfs_for_contig = transpose(RunBatch.glimpse3_imputed_contig_ligated_bcfs)[contig_idx]
        Array[File] glimpse3_batch_bcf_indices_for_contig = transpose(RunBatch.glimpse3_imputed_contig_ligated_bcf_indices)[contig_idx]
        Array[File] glimpse3_batch_text_headers_for_contig = transpose(RunBatch.glimpse3_updated_headers)[contig_idx]

        # For multiple batches: extract annotations, paste sample columns together, then recompute AF/INFO as weighted averages and apply filters.
        if (multiple_batches) {
            call Glimpse2LowPassImputationTasks.CreateContigRegions {
                input:
                    fasta_index = fasta_index,
                    contig = contigs[contig_idx],
                    shard_size_bp = postprocessing_shard_size_bp
            }

            scatter(region in CreateContigRegions.regions) {
                # Format region for safe filenames
                String region_id = sub(region, ":", "_")
                
                # Extract AF and INFO annotations from each batch before merging so they can be recalculated
                scatter(batch_annot_idx in range(length(batch_bcfs_for_contig))) {
                    call Glimpse2LowPassImputationTasks.ExtractAnnotations {
                        input:
                            imputed_vcf_or_bcf = batch_bcfs_for_contig[batch_annot_idx],
                            imputed_vcf_or_bcf_index = batch_bcf_indices_for_contig[batch_annot_idx],
                            batch_index = batch_annot_idx,
                            region = region,
                            docker_extract_annotations = docker_merge
                    }
                }

                call MultilevelMerge.MultilevelHierarchicallyMergeVcfs as MergeRegion {
                    input:
                        vcfs_or_bcfs_array = batch_bcfs_for_contig,
                        vcf_or_bcf_idxs_array = batch_bcf_indices_for_contig,
                        regions = [region],
                        batch_sizes = merge_batch_sizes,
                        do_localization = merge_do_localization,
                        timeouts_min = merge_timeouts_min,
                        extra_merge_args = "--info RAF --format GT,DS,GP",
                        output_basename = output_basename + "." + contigs[contig_idx] + "." + region_id + ".imputed.merged"
                }

                call Glimpse2LowPassImputationTasks.RecomputeAndAnnotate as RecomputeAfInfoAndFilterInfoAndCensorRaf {
                    input:
                        merged_vcf_or_bcf = MergeRegion.merged_bcf,
                        merged_vcf_or_bcf_index = MergeRegion.merged_bcf_idx,
                        annotations = ExtractAnnotations.annotations,
                        num_samples = RunBatch.total_samples,
                        info_filter_threshold = info_filter_for_inclusion,
                        raf_censoring_threshold = raf_censoring_threshold,
                        region = region,
                        output_basename = output_basename + "." + contigs[contig_idx] + "." + region_id + ".imputed.merged.reannotated",
                        docker_merge = docker_merge
                }
            }

            call Glimpse2LowPassImputationTasks.ConcatAndFinalizeVcfs as ConcatAndFinalizeMultiBatch {
                input:
                    vcfs = RecomputeAfInfoAndFilterInfoAndCensorRaf.merged_imputed_vcf,
                    output_basename = output_basename + "." + contigs[contig_idx] + ".imputed",
                    extra_args = "--naive",
                    updated_header = batch_text_headers_for_contig[0]
            }
        }

        # For a single batch: apply info filters and RAF censoring via bcftools pipe.
        if (!multiple_batches) {
            call Glimpse2LowPassImputationTasks.FilterInfoAndCensorRafAndFinalizeVcf {
                input:
                    bcf = batch_bcfs_for_contig[0],
                    info_filter_threshold = info_filter_for_inclusion,
                    raf_censoring_threshold = raf_censoring_threshold,
                    output_basename = output_basename + "." + contigs[contig_idx] + ".imputed",
                    updated_header = batch_text_headers_for_contig[0]
            }

            call Glimpse2LowPassImputationTasks.FilterInfoAndCensorRafAndFinalizeVcf as Glimpse3FilterInfoAndCensorRafAndFinalizeVcf {
                input:
                    bcf = glimpse3_batch_bcfs_for_contig[0],
                    info_filter_threshold = info_filter_for_inclusion,
                    raf_censoring_threshold = raf_censoring_threshold,
                    output_basename = output_basename + "." + contigs[contig_idx] + ".imputed.glimpse3",
                    updated_header = glimpse3_batch_text_headers_for_contig[0]
            }
        }

        File finalized_contig_vcf = select_first([ConcatAndFinalizeMultiBatch.concatenated_vcf, FilterInfoAndCensorRafAndFinalizeVcf.filtered_vcf])
        File finalized_contig_vcf_idx = select_first([ConcatAndFinalizeMultiBatch.concatenated_vcf_idx, FilterInfoAndCensorRafAndFinalizeVcf.filtered_vcf_idx])
        File finalized_contig_vcf_md5sum = select_first([ConcatAndFinalizeMultiBatch.concatenated_vcf_md5sum, FilterInfoAndCensorRafAndFinalizeVcf.filtered_vcf_md5sum])

        File glimpse3_finalized_contig_vcf = select_first([Glimpse3FilterInfoAndCensorRafAndFinalizeVcf.filtered_vcf])
        File glimpse3_finalized_contig_vcf_idx = select_first([Glimpse3FilterInfoAndCensorRafAndFinalizeVcf.filtered_vcf_idx])
        File glimpse3_finalized_contig_vcf_md5sum = select_first([Glimpse3FilterInfoAndCensorRafAndFinalizeVcf.filtered_vcf_md5sum])
    }

    output {
        Array[File] imputed_vcfs = finalized_contig_vcf
        Array[File] imputed_vcf_indexes = finalized_contig_vcf_idx
        Array[File] imputed_vcf_md5sums = finalized_contig_vcf_md5sum

        Array[File] glimpse3_imputed_vcfs = glimpse3_finalized_contig_vcf
        Array[File] glimpse3_imputed_vcf_indexes = glimpse3_finalized_contig_vcf_idx
        Array[File] glimpse3_imputed_vcf_md5sums = glimpse3_finalized_contig_vcf_md5sum
    }
}
