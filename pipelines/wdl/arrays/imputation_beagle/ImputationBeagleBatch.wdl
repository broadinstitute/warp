version 1.0

import "../../../../tasks/wdl/ImputationBeagleTasks.wdl" as beagleTasks
import "../../../../tasks/wdl/ImputationTasks.wdl" as tasks

# This workflow performs array imputation using Beagle. It's designed to scale
# to approximately 1000 samples and be used as a subworkflow for ImputationBeagle.wdl,
# which can handle larger sample sizes by splitting into batches and then merging results.

workflow ImputationBeagleBatch {
  # if this changes, update the batch_pipeline_version value in ImputationBeagle.wdl
  String pipeline_version = "2.0.0"

  input {
    Array[Array[File]] pre_chunked_multi_sample_vcfs # pre-chunked multi-sample VCFs organized by contig and chunk
    Array[Array[Int]] starts_with_overlaps # start positions with overlaps for each chunk, organized by contig and chunk
    Array[Array[Int]] ends_with_overlaps # end positions with overlaps for each chunk, organized by contig and chunk
    Array[Array[Int]] starts # start positions without overlaps for each chunk, organized by contig and chunk
    Array[Array[Int]] ends # end positions without overlaps for each chunk, organized by contig and chunk
    Array[Array[String]] chunk_regions # "all", or "PAR1" / "nonPAR" / "PAR2" on chrX, organized by contig and chunk

    Boolean impute_with_allele_probabilities # set to true if multiple batches will be merged
    
    File ref_dict # for reheadering / adding contig lengths in the header of the output VCF
    Array[String] contigs_to_process # list of contigs that will be processed
    String reference_panel_path_prefix # path + file prefix to the bucket where the reference panel files are stored for all contigs
    String genetic_maps_path # path to the bucket where genetic maps are stored for all contigs
    String output_basename # the basename for intermediate and output files

    String? pipeline_header_line # optional additional header lines to add to the output VCF
    Float? min_dr2_for_inclusion # minimum dr2 to include a variant in the output vcf, applied after reannotation

    # file extensions used to find reference panel files
    String bref3_suffix
    String unique_variant_ids_suffix

    String gatk_docker
    String ubuntu_docker

    Int? error_count_override
    # the following are used to define the resources for Beagle tasks
    Int beagle_cpu

    String beagle_phase_initial_machine_type
    String beagle_phase_retry_machine_type
    String beagle_impute_initial_machine_type
    String beagle_impute_retry_machine_type
    Array[Int] beagle_allowed_return_codes = [0, 137]

    # optional genetic maps for the three chrX regions, to use the same maps the reference panel was phased with;
    # a region whose map is not given uses the chrX map found under genetic_maps_path
    String? chrX_par1_genetic_map
    String? chrX_nonpar_genetic_map
    String? chrX_par2_genetic_map
  }

  scatter (contig_index in range(length(contigs_to_process))) {
    String contig = contigs_to_process[contig_index]
    # define contig-specific filenames for the reference panel and genetic map
    String reference_basename = reference_panel_path_prefix + "." + contig
    String genetic_map_filename = genetic_maps_path + "plink." + contig + ".GRCh38.withchr.map"
    String bref3_filename = reference_basename + bref3_suffix
    String unique_variant_ids_filename = reference_basename + unique_variant_ids_suffix

    scatter (chunk_index in range(length(pre_chunked_multi_sample_vcfs[contig_index]))) {
      String chunk_basename = "${contig}_chunk_${chunk_index}"
      String chunk_region = chunk_regions[contig_index][chunk_index]
      String chunk_genetic_map = if (chunk_region == "PAR1") then select_first([chrX_par1_genetic_map, genetic_map_filename]) else if (chunk_region == "nonPAR") then select_first([chrX_nonpar_genetic_map, genetic_map_filename]) else if (chunk_region == "PAR2") then select_first([chrX_par2_genetic_map, genetic_map_filename]) else genetic_map_filename
      # chrX nonPAR always needs allele probabilities: DR2 and AF are recomputed counting each male once
      Boolean chunk_impute_with_allele_probabilities = impute_with_allele_probabilities || chunk_region == "nonPAR"

      call beagleTasks.Phase as Phase_Try1 {
        input:
          dataset_vcf = pre_chunked_multi_sample_vcfs[contig_index][chunk_index],
          ref_panel_bref3 = bref3_filename,
          chrom = contig,
          basename = "${chunk_basename}.phased",
          genetic_map_file = chunk_genetic_map,
          start = starts_with_overlaps[contig_index][chunk_index],
          end = ends_with_overlaps[contig_index][chunk_index],
          cpu = beagle_cpu,
          machine_type = beagle_phase_initial_machine_type,
          allowed_return_codes = beagle_allowed_return_codes
      }

      if (!defined(Phase_Try1.success_marker)) {
        call beagleTasks.Phase as Phase_Try2 {
          input:
            dataset_vcf = pre_chunked_multi_sample_vcfs[contig_index][chunk_index],
            ref_panel_bref3 = bref3_filename,
            chrom = contig,
            basename = "${chunk_basename}.phased",
            genetic_map_file = chunk_genetic_map,
            start = starts_with_overlaps[contig_index][chunk_index],
            end = ends_with_overlaps[contig_index][chunk_index],
            cpu = beagle_cpu,
            machine_type = beagle_phase_retry_machine_type,
            allowed_return_codes = [0]
        }
      }

      # check for existence of success_marker before accepting Try1 output
      # (to avoid truncated or erroneous output from bad attempts that hit an allowed return code)
      File final_phase_vcf = select_first([if defined(Phase_Try1.success_marker) then Phase_Try1.vcf else Phase_Try2.vcf])

      call beagleTasks.Impute as Impute_Try1 {
        input:
          dataset_vcf = final_phase_vcf,
          ref_panel_bref3 = bref3_filename,
          chrom = contig,
          basename = "${chunk_basename}.imputed",
          genetic_map_file = chunk_genetic_map,
          start = starts_with_overlaps[contig_index][chunk_index],
          end = ends_with_overlaps[contig_index][chunk_index],
          impute_with_allele_probabilities = chunk_impute_with_allele_probabilities,
          cpu = beagle_cpu,
          machine_type = beagle_impute_initial_machine_type,
          allowed_return_codes = beagle_allowed_return_codes
      }

      if (!defined(Impute_Try1.success_marker)) {
        call beagleTasks.Impute as Impute_Try2 {
          input:
            dataset_vcf = final_phase_vcf,
            ref_panel_bref3 = bref3_filename,
            chrom = contig,
            basename = "${chunk_basename}.imputed",
            genetic_map_file = chunk_genetic_map,
            start = starts_with_overlaps[contig_index][chunk_index],
            end = ends_with_overlaps[contig_index][chunk_index],
            impute_with_allele_probabilities = chunk_impute_with_allele_probabilities,
            cpu = beagle_cpu,
            machine_type = beagle_impute_retry_machine_type,
            allowed_return_codes = [0]
        }
      }

      # check for existence of success_marker before accepting Try1 output
      # (to avoid truncated or erroneous output from bad attempts that hit an allowed return code)
      File final_impute_vcf = select_first([if defined(Impute_Try1.success_marker) then Impute_Try1.vcf else Impute_Try2.vcf])
    
      call beagleTasks.LocalizeAndSubsetVcfToRegion {
          input:
          vcf = final_impute_vcf,
          start = starts[contig_index][chunk_index],
          end = ends[contig_index][chunk_index],
          contig = contig,
          output_basename = "${chunk_basename}.imputed.no_overlaps",
          gatk_docker = gatk_docker
      }
    }
    # chunks per contig
    Array[File] imputed_contig_chunked_vcfs = LocalizeAndSubsetVcfToRegion.output_vcf
    Array[File] imputed_contig_chunked_vcf_indexes = LocalizeAndSubsetVcfToRegion.output_vcf_index
  }

  output {
    # outer array is contig, inner array is chunk
    Array[Array[File]] imputed_contigs_chunked_multi_sample_vcfs = imputed_contig_chunked_vcfs
    Array[Array[File]] imputed_contigs_chunked_multi_sample_vcf_indexes = imputed_contig_chunked_vcf_indexes
  }
}
