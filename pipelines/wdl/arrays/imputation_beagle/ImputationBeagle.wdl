version 1.0

import "./ImputationBeagleCheckChunks.wdl" as ImputationBeagleCheckChunks
import "./ImputationBeagleBatch.wdl" as ImputationBeagleBatch
import "../../../../tasks/wdl/ImputationTasks.wdl" as tasks
import "../../../../tasks/wdl/ImputationBeagleTasks.wdl" as beagleTasks

workflow ImputationBeagle {
  String pipeline_version = "5.0.0"
  String check_chunks_version = "1.0.2"
  String batch_pipeline_version = "2.0.0"
  String input_qc_version = "1.3.2"
  String quota_consumed_version = "1.1.2"

  input {
    Int chunk_length = 25000000
    Int chunk_overlaps = 2000000 # the padding that will be added to the beginning and end of each chunk to reduce edge effects
    Int sample_chunk_size = 1000 # the number of samples that will be processed in parallel in each chunked scatter

    File multi_sample_vcf

    File ref_dict # for reheadering / adding contig lengths in the header of the output VCF, and calculating contig lengths
    Array[String] contigs # list of possible contigs that will be processed. note the workflow will not error out if any of these contigs are missing
    String reference_panel_path_prefix # path + file prefix to the bucket where the reference panel files are stored for all contigs
    String genetic_maps_path # path to the bucket where genetic maps are stored for all contigs
    String output_basename # the basename for intermediate and output files

    String pipeline_header_line = "" # optional additional header lines to add to the output VCF. empty string will not be added.
    Float min_dr2_for_inclusion = 0.0 # minimum dr2 to include a variant in the output vcf, applied after reannotation

    # file extensions used to find reference panel files
    String bref3_suffix = ".bref3"
    String unique_variant_ids_suffix = ".unique_variants"

    String gatk_docker = "us.gcr.io/broad-gatk/gatk:4.6.0.0"
    String ubuntu_docker = "us.gcr.io/broad-dsde-methods/ubuntu:20.04"

    Int? error_count_override
    # the following are used to define the resources for Beagle tasks
    Int beagle_cpu = 8

    String beagle_phase_initial_machine_type = "c3d-standard-8"     # 8CPU, 32GB memory, AMD EPYC Genoa (w/ AVX-512)
    String beagle_phase_retry_machine_type = "c3d-highmem-8"        # 8CPU, 64GB memory, AMD EPYC Genoa (w/ AVX-512)
    String beagle_impute_initial_machine_type = "c3d-standard-8"
    String beagle_impute_retry_machine_type = "c3d-highmem-8"
    Array[Int] beagle_allowed_return_codes = [0, 137]

    # the following are used to set `preemptible = 0` for specific tasks based on number of samples in the input
    Int merge_sample_chunks_vcfs_with_paste_preemptible_sample_cutoff = 10000
    Int recompute_dr2_and_af_from_chunks_preemptible_sample_cutoff = 30000
    Int reannotate_dr2_and_af_preemptible_sample_cutoff = 4000

    # chrX (only used when chrX is among the contigs processed)
    File? chrX_sample_sex_tsv # tab-separated, header line, columns sample_id and sex (XX / XY); required for chrX
    Boolean chrX_male_haploid_output = false # false: males stay diploid-coded in nonPAR, as Beagle writes them; true: haploid GT, DS in 0-1, two-value GP
    Boolean impute_chrX_par = true # false: only chrX nonPAR is imputed
    Boolean skip_invalid_chrX_par_chunks = true # a PAR chunk with too few panel markers is left out instead of failing the workflow
    Int chrX_par1_end = 2781479 # GRCh38: last base of PAR1
    Int chrX_par2_start = 155701383 # GRCh38: first base of PAR2
    # genetic maps for the three chrX regions (the ones the reference panel was phased with);
    # a region whose map is not given uses plink.chrX.GRCh38.withchr.map under genetic_maps_path
    String? chrX_par1_genetic_map
    String? chrX_nonpar_genetic_map
    String? chrX_par2_genetic_map

  }

  call beagleTasks.CreateVcfIndex {
    input:
      vcf_input = multi_sample_vcf,
      gatk_docker = gatk_docker
  }

  call tasks.CountSamples {
    input:
      vcf = CreateVcfIndex.output_vcf
  }

  Float sample_chunk_size_float = sample_chunk_size
  Int num_sample_batches = ceil(CountSamples.nSamples / sample_chunk_size_float)

  call beagleTasks.CalculateContigsToProcess {
    input:
      vcf_input = CreateVcfIndex.output_vcf,
      allowed_contigs = contigs,
      gatk_docker = gatk_docker
  }

  Array[String] contigs_to_process = CalculateContigsToProcess.contigs_to_process

  call ImputationBeagleCheckChunks.ImputationBeagleCheckChunks as CheckChunks {
    input:
      chunk_length = chunk_length,
      chunk_overlaps = chunk_overlaps,
      multi_sample_vcf = CreateVcfIndex.output_vcf,
      multi_sample_vcf_index = CreateVcfIndex.output_vcf_index,
      ref_dict = ref_dict,
      contigs_to_process = contigs_to_process,
      reference_panel_path_prefix = reference_panel_path_prefix,
      output_basename = output_basename,
      unique_variant_ids_suffix = unique_variant_ids_suffix,
      gatk_docker = gatk_docker,
      ubuntu_docker = ubuntu_docker,
      error_count_override = error_count_override,
      chrX_sample_sex_tsv = chrX_sample_sex_tsv,
      impute_chrX_par = impute_chrX_par,
      skip_invalid_chrX_par_chunks = skip_invalid_chrX_par_chunks,
      chrX_par1_end = chrX_par1_end,
      chrX_par2_start = chrX_par2_start
  }

  # GATHER CHECK CHUNKS OUTPUT: top level is contig, next level is chunks, so [chr][chunk], or [[chr1.chunk0, chr1.chunk1], [chr2.chunk0, chr2.chunk1], ...]
  Array[Array[File]] chunked_filtered_vcfs_with_overlaps_for_imputation = CheckChunks.chunked_vcfs_with_overlaps_for_imputation

  Boolean multiple_sample_batches = num_sample_batches > 1

  scatter (sample_batch_index in range(num_sample_batches)) {
    # sample FORMAT fields in vcfs start after the 8 mandatory fields plus FORMAT (FORMAT isnt mandatory
    # but if you have samples in your vcf they are).  `cut` is 1 indexed, so we start at the 10th column.
    Int batch_start_sample = (sample_batch_index * sample_chunk_size) + 10
    Int batch_end_sample = if (CountSamples.nSamples <= ((sample_batch_index + 1) * sample_chunk_size)) then CountSamples.nSamples + 9 else ((sample_batch_index + 1) * sample_chunk_size) + 9

    # only cut sample batches if there is more than one
    if (multiple_sample_batches) {
      scatter (contig_index in range(length(contigs_to_process))) {
        scatter (chunk_index in range(length(chunked_filtered_vcfs_with_overlaps_for_imputation[contig_index]))) {
          call beagleTasks.SelectSamplesWithCut {
            input:
              vcf = chunked_filtered_vcfs_with_overlaps_for_imputation[contig_index][chunk_index],
              cut_start_field = batch_start_sample,
              cut_end_field = batch_end_sample,
              basename = "filtered_input.${contigs_to_process[contig_index]}_chunk_${chunk_index}.sample_batch_${sample_batch_index}"
          }
        }
        # per contig, one file per chunk
        Array[File] chunked_filtered_batched_input_vcfs_for_contig = SelectSamplesWithCut.output_vcf
      }
    }

    # in this batch, [contig][chunk] = File
    Array[Array[File]] filtered_input_vcfs = select_first([chunked_filtered_batched_input_vcfs_for_contig, chunked_filtered_vcfs_with_overlaps_for_imputation])

    call ImputationBeagleBatch.ImputationBeagleBatch as RunBatch {
      input:
        pre_chunked_multi_sample_vcfs = filtered_input_vcfs,
        starts_with_overlaps = CheckChunks.starts_with_overlaps,
        ends_with_overlaps = CheckChunks.ends_with_overlaps,
        starts = CheckChunks.starts,
        ends = CheckChunks.ends,
        chunk_regions = CheckChunks.chunk_regions,
        chrX_par1_genetic_map = chrX_par1_genetic_map,
        chrX_nonpar_genetic_map = chrX_nonpar_genetic_map,
        chrX_par2_genetic_map = chrX_par2_genetic_map,
        impute_with_allele_probabilities = multiple_sample_batches,
        ref_dict = ref_dict,
        contigs_to_process = contigs_to_process,
        reference_panel_path_prefix = reference_panel_path_prefix,
        genetic_maps_path = genetic_maps_path,
        output_basename = output_basename,
        bref3_suffix = bref3_suffix,
        unique_variant_ids_suffix = unique_variant_ids_suffix,
        gatk_docker = gatk_docker,
        ubuntu_docker = ubuntu_docker,
        error_count_override = error_count_override,
        pipeline_header_line = pipeline_header_line,
        min_dr2_for_inclusion = min_dr2_for_inclusion,
        beagle_cpu = beagle_cpu,

        # Explicit String machine types
        beagle_phase_initial_machine_type = beagle_phase_initial_machine_type,
        beagle_phase_retry_machine_type = beagle_phase_retry_machine_type,
        beagle_impute_initial_machine_type = beagle_impute_initial_machine_type,
        beagle_impute_retry_machine_type = beagle_impute_retry_machine_type,
        beagle_allowed_return_codes = beagle_allowed_return_codes
    }
  }

  # GATHER IMPUTATION BATCH OUTPUT [batch][contig][chunk] = File
  Array[Array[Array[File]]] imputed_batched_contigs_chunked_vcfs = RunBatch.imputed_contigs_chunked_multi_sample_vcfs
  Array[Array[Array[File]]] imputed_batched_contigs_chunked_vcf_index_batches = RunBatch.imputed_contigs_chunked_multi_sample_vcf_indexes

  scatter (contig_index in range(length(contigs_to_process))) {

    # reorganize the arrays to ultimately have [chunk][batch] = File for each contig
    scatter (batch_index in range(num_sample_batches)) {
      # for this contig and batch; [chunk] = File
      Array[File] imputed_chunked_vcfs_for_this_batch_and_contig = imputed_batched_contigs_chunked_vcfs[batch_index][contig_index]
      Array[File] imputed_chunked_vcf_indexes_for_this_batch_and_contig = imputed_batched_contigs_chunked_vcf_index_batches[batch_index][contig_index]
    }
    # for this contig; [batch][chunk] = File
    Array[Array[File]] imputed_batched_chunked_vcfs_by_contig = imputed_chunked_vcfs_for_this_batch_and_contig
    Array[Array[File]] imputed_batched_chunked_vcf_indexes_by_contig = imputed_chunked_vcf_indexes_for_this_batch_and_contig
    # TRANSPOSE to [chunk][batch] = File
    Array[Array[File]] imputed_chunked_batched_multi_sample_vcfs_by_contig = transpose(imputed_batched_chunked_vcfs_by_contig)
    Array[Array[File]] imputed_chunked_batched_multi_sample_vcf_indexes_by_contig = transpose(imputed_batched_chunked_vcf_indexes_by_contig)

    String contig_basename = "${output_basename}.${contigs_to_process[contig_index]}"

    scatter (chunk_index in range(length(imputed_chunked_batched_multi_sample_vcfs_by_contig))) {
      String contig_chunk_basename = "${contig_basename}.chunk_${chunk_index}.imputed"

      # chrX nonPAR: DR2 and AF are always recomputed, counting each XY sample as one haplotype
      String chunk_region = CheckChunks.chunk_regions[contig_index][chunk_index]
      Boolean is_chrX_nonpar = chunk_region == "nonPAR"
      Boolean recompute_annotations = multiple_sample_batches || is_chrX_nonpar

      # process and merge sample chunks if there is more than one, or if the annotations must be recomputed
      if (recompute_annotations) {
        # pre-process batched chunks for merging
        scatter (batch_index in range(length(imputed_chunked_batched_multi_sample_vcfs_by_contig[chunk_index]))) {
          call beagleTasks.QuerySampleChunkedVcfForReannotation {
            input:
              vcf = imputed_chunked_batched_multi_sample_vcfs_by_contig[chunk_index][batch_index],
            }

          call beagleTasks.RemoveAPAnnotations {
            input:
              vcf = imputed_chunked_batched_multi_sample_vcfs_by_contig[chunk_index][batch_index],
              vcf_index = imputed_chunked_batched_multi_sample_vcf_indexes_by_contig[chunk_index][batch_index],
          }

          call beagleTasks.AggregateDSandAPValuesChunked {
            input:
              query_file = QuerySampleChunkedVcfForReannotation.output_query_file,
              n_samples = QuerySampleChunkedVcfForReannotation.n_samples,
              males_are_haploid = is_chrX_nonpar,
              sample_ids = QuerySampleChunkedVcfForReannotation.sample_ids,
              sample_sex_tsv = chrX_sample_sex_tsv,
          }

          # optional: write chrX nonPAR males as haploid (after the sums above, which use Beagle's own values)
          if (is_chrX_nonpar && chrX_male_haploid_output) {
            call beagleTasks.ConvertChrXMalesToHaploid {
              input:
                vcf = RemoveAPAnnotations.output_vcf,
                sample_sex_tsv = select_first([chrX_sample_sex_tsv]),
                basename = "${contig_chunk_basename}.batch_${batch_index}.males_haploid",
                preemptible = if (CountSamples.nSamples > merge_sample_chunks_vcfs_with_paste_preemptible_sample_cutoff) then 0 else 3,
            }
          }
          File batch_vcf_for_merge = select_first([ConvertChrXMalesToHaploid.output_vcf, RemoveAPAnnotations.output_vcf])
        } # end of batch scatter

        call beagleTasks.RecomputeDR2AndAfFromChunks {
          input:
            sample_chunked_annotation_files = AggregateDSandAPValuesChunked.output_summary_file,
            preemptible = if (CountSamples.nSamples > recompute_dr2_and_af_from_chunks_preemptible_sample_cutoff) then 0 else 3,
        }

        if (multiple_sample_batches) {
          call beagleTasks.MergeSampleChunksVcfsWithPaste {
            input:
              input_vcfs = batch_vcf_for_merge,
              output_vcf_basename = "${contig_chunk_basename}.samples_merged",
              preemptible = if (CountSamples.nSamples > merge_sample_chunks_vcfs_with_paste_preemptible_sample_cutoff) then 0 else 3,
          }
        }
        # a single sample batch has nothing to merge
        File all_batches_vcf = select_first([MergeSampleChunksVcfsWithPaste.output_vcf, batch_vcf_for_merge[0]])

        call beagleTasks.CreateVcfIndex as IndexMergedSampleChunksVcfs {
          input:
            vcf_input = all_batches_vcf,
            gatk_docker = gatk_docker
        }

        call beagleTasks.ReannotateDR2AndAF {
          input:
            vcf = IndexMergedSampleChunksVcfs.output_vcf,
            vcf_index = IndexMergedSampleChunksVcfs.output_vcf_index,
            annotations_tsv = RecomputeDR2AndAfFromChunks.output_annotations_file,
            annotations_tsv_index = RecomputeDR2AndAfFromChunks.output_annotations_file_index,
            preemptible = if (CountSamples.nSamples > reannotate_dr2_and_af_preemptible_sample_cutoff) then 0 else 3,
        }
      } # end of sample-batch level processing

      if (!recompute_annotations) {
        # there's only one sample batch
        File only_batch_contig_chunk_vcf = imputed_chunked_batched_multi_sample_vcfs_by_contig[chunk_index][0]
        File only_batch_contig_chunk_vcf_index = imputed_chunked_batched_multi_sample_vcf_indexes_by_contig[chunk_index][0]
      }

      # Define contig-chunk VCF for all input samples
      File all_samples_contig_chunk_vcf = select_first([ReannotateDR2AndAF.output_vcf, only_batch_contig_chunk_vcf])
      File all_samples_contig_chunk_vcf_index = select_first([ReannotateDR2AndAF.output_vcf_index, only_batch_contig_chunk_vcf_index])

      # optionally filter by dr2
      if (min_dr2_for_inclusion > 0.0) {
        call beagleTasks.FilterVcfByDR2 {
            input:
            vcf = all_samples_contig_chunk_vcf,
            vcf_index = all_samples_contig_chunk_vcf_index,
            basename = "${contig_chunk_basename}.dr2_filtered",
            dr2_threshold = min_dr2_for_inclusion
        }
      }

      call tasks.UpdateHeader {
        input:
          vcf = select_first([FilterVcfByDR2.output_vcf, all_samples_contig_chunk_vcf]),
          vcf_index = select_first([FilterVcfByDR2.output_vcf_index, all_samples_contig_chunk_vcf_index]),
          ref_dict = ref_dict,
          basename = "~{contig_chunk_basename}.update_header",
          disable_sequence_dictionary_validation = false,
          pipeline_header_line = pipeline_header_line,
          gatk_docker = gatk_docker
      }
    } # end of chunk-level processing
    
    # gather contig-wide VCFs
    call beagleTasks.GatherVcfsNoIndex as GatherVcfsNoIndexContig {
    input:
      input_vcfs = UpdateHeader.output_vcf,
      output_vcf_basename = "~{contig_basename}.imputed",
      gatk_docker = gatk_docker
    }

    call beagleTasks.CreateVcfIndex as CreateIndexForGatheredVcfContig {
      input:
        vcf_input = GatherVcfsNoIndexContig.output_vcf,
        gatk_docker = gatk_docker,
        preemptible = 0
    }
  } # end of contig scatter
  
  output {
    Array[File] imputed_multi_sample_vcfs = CreateIndexForGatheredVcfContig.output_vcf
    Array[File] imputed_multi_sample_vcf_indexes = CreateIndexForGatheredVcfContig.output_vcf_index
    File chunks_info = CheckChunks.chunks_info
    File contigs_info = CheckChunks.contigs_info
  }

  meta {
    allowNestedInputs: true
  }
}
