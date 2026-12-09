version 1.0

import "../../../../tasks/wdl/ImputationTasks.wdl" as tasks
import "../../../../tasks/wdl/ImputationBeagleTasks.wdl" as beagleTasks

workflow ImputationBeagleCheckChunks {

  # if this changes, update the check_chunks_version value in ImputationBeagle.wdl
  String pipeline_version = "1.0.2"

  input {
    Int chunk_length
    Int chunk_overlaps # the padding that will be added to the beginning and end of each chunk to reduce edge effects

    File multi_sample_vcf
    File multi_sample_vcf_index

    File ref_dict # for calculating contig lengths
    Array[String] contigs_to_process # list of contigs that will be processed, based on input data
    String reference_panel_path_prefix # path + file prefix to the bucket where the reference panel files are stored for all contigs
    String output_basename # the basename for intermediate and output files

    # file extensions used to find reference panel files
    String unique_variant_ids_suffix = ".unique_variants"

    String gatk_docker = "us.gcr.io/broad-gatk/gatk:4.6.0.0"
    String ubuntu_docker = "us.gcr.io/broad-dsde-methods/ubuntu:20.04"

    Int? error_count_override

    # chrX: PAR1, nonPAR and PAR2 are chunked separately; nonPAR needs the sex of each sample
    File? chrX_sample_sex_tsv # tab-separated, header line, columns sample_id and sex (XX / XY); required when chrX is processed
    Boolean split_chrX_by_par = true
    Boolean impute_chrX_par = true # false: only chrX nonPAR is imputed
    Boolean skip_invalid_chrX_par_chunks = true # a PAR chunk that fails the overlap check is left out instead of failing the workflow
    Int chrX_par1_end = 2781479 # GRCh38
    Int chrX_par2_start = 155701383 # GRCh38
  }

  scatter (contig in contigs_to_process) {
    # these are specific to hg38 - contig is format 'chr1'
    String reference_basename = "${reference_panel_path_prefix}.${contig}"

    call tasks.CalculateChromosomeLength {
      input:
        ref_dict = ref_dict,
        chrom = contig,
        ubuntu_docker = ubuntu_docker
    }

    call beagleTasks.ExtractUniqueVariantIds as ExtractUniqueVariantIdsRawChromosome {
      input:
        vcf = multi_sample_vcf,
        vcf_index = multi_sample_vcf_index,
        chrom = contig
    }

    if (contig == "chrX" && split_chrX_by_par && !defined(chrX_sample_sex_tsv)) {
      call beagleTasks.ErrorWithMessageIfErrorCountNotZero as FailMissingSexTable {
        input:
          errorCount = 1,
          message = "chrX is in the contigs to process but chrX_sample_sex_tsv was not given"
      }
    }

    # same boundaries as before for every contig except chrX, where chunks and overlaps stop at the PAR boundaries
    call beagleTasks.ComputeChunkBoundaries {
      input:
        chrom = contig,
        chrom_length = CalculateChromosomeLength.chrom_length,
        chunk_length = chunk_length,
        chunk_overlaps = chunk_overlaps,
        split_chrX_by_par = split_chrX_by_par,
        impute_chrX_par = impute_chrX_par,
        chrX_par1_end = chrX_par1_end,
        chrX_par2_start = chrX_par2_start
    }

    scatter (i in range(length(ComputeChunkBoundaries.starts))) {
      String chunk_contig = contig
      String chunk_region = ComputeChunkBoundaries.regions[i] # "all", or "PAR1" / "nonPAR" / "PAR2" on chrX

      Int start = ComputeChunkBoundaries.starts[i]
      Int start_with_overlaps = ComputeChunkBoundaries.starts_with_overlaps[i]
      Int end = ComputeChunkBoundaries.ends[i]
      Int end_with_overlaps = ComputeChunkBoundaries.ends_with_overlaps[i]
      String qc_scatter_position_chunk_basename = "${contig}_chunk_${i}"

      # generate the chunked vcf file that will be used for imputation, including overlaps
      call tasks.GenerateChunk {
        input:
          vcf = multi_sample_vcf,
          vcf_index = multi_sample_vcf_index,
          start = start_with_overlaps,
          end = end_with_overlaps,
          chrom = contig,
          basename = qc_scatter_position_chunk_basename,
          gatk_docker = gatk_docker
      }

      # count variants in chunk (not including overlaps) and check overlap with ref panel
      call beagleTasks.ExtractUniqueVariantIds as ExtractUniqueVariantsFilteredChunk {
        input:
        vcf = GenerateChunk.output_vcf,
        vcf_index = GenerateChunk.output_vcf_index,
        chrom = contig,
        start = start,
        end = end
      }

      call beagleTasks.CountUniqueVariantIdsInOverlap {
        input:
          variant_ids_1 = ExtractUniqueVariantsFilteredChunk.unique_variant_ids,
          variant_ids_2 = reference_basename + unique_variant_ids_suffix
      }

      call beagleTasks.CheckChunks {
        input:
          var_in_original = ExtractUniqueVariantsFilteredChunk.unique_variant_count,
          var_also_in_reference = CountUniqueVariantIdsInOverlap.var_overlap
      }

      # chrX nonPAR: code the target's males as homozygous diploid, as the reference panel does
      if (chunk_region == "nonPAR") {
        call beagleTasks.PrepareChrXNonParChunk {
          input:
            vcf = GenerateChunk.output_vcf,
            sample_sex_tsv = select_first([chrX_sample_sex_tsv]),
            basename = qc_scatter_position_chunk_basename + ".males_diploid"
        }
      }
      File chunk_vcf_for_imputation = select_first([PrepareChrXNonParChunk.output_vcf, GenerateChunk.output_vcf])
    }

    # every chunk goes on to imputation, except a chrX PAR chunk that failed the overlap check (when skipping is on)
    call beagleTasks.SelectChunksToImpute {
      input:
        valids = CheckChunks.valid,
        regions = chunk_region,
        skip_invalid_par_chunks = skip_invalid_chrX_par_chunks
    }

    scatter (k in SelectChunksToImpute.chunk_indices) {
      File kept_chunk_vcf = chunk_vcf_for_imputation[k]
      Int kept_start_with_overlaps = start_with_overlaps[k]
      Int kept_end_with_overlaps = end_with_overlaps[k]
      Int kept_start = start[k]
      Int kept_end = end[k]
      String kept_region = chunk_region[k]
    }

    Array[File] chunked_vcfs_with_overlaps_for_imputation_by_contig = kept_chunk_vcf
    Array[Int] starts_with_overlaps_by_contig = kept_start_with_overlaps
    Array[Int] ends_with_overlaps_by_contig = kept_end_with_overlaps
    Array[Int] starts_by_contig = kept_start
    Array[Int] ends_by_contig = kept_end
    Array[String] chunk_regions_by_contig = kept_region

    # if any chunk for any chromosome fail CheckChunks, then we fail this workflow (do not proceed to imputation);
    # chrX PAR chunks that were left out above do not count
    Int n_failed_chunks_int = select_first([error_count_override, SelectChunksToImpute.n_blocking_failures])
    call beagleTasks.ErrorWithMessageIfErrorCountNotZero as FailQCNChunks {
      input:
        errorCount = n_failed_chunks_int,
        message = "contig ${contig} had ${n_failed_chunks_int} failing chunks"
    }
  }


  call beagleTasks.StoreMetricsInfo {
    input:
      chunk_chroms = flatten(chunk_contig),
      starts = flatten(start),
      ends = flatten(end),
      vars_in_array = flatten(ExtractUniqueVariantsFilteredChunk.unique_variant_count),
      vars_in_panel = flatten(CountUniqueVariantIdsInOverlap.var_overlap),
      valids = flatten(CheckChunks.valid),
      chroms = contigs_to_process,
      vars_in_raw_input = ExtractUniqueVariantIdsRawChromosome.unique_variant_count,
      basename = output_basename
  }
  

  output {
    Array[Array[File]] chunked_vcfs_with_overlaps_for_imputation = chunked_vcfs_with_overlaps_for_imputation_by_contig
    Array[Array[Int]] starts_with_overlaps = starts_with_overlaps_by_contig
    Array[Array[Int]] ends_with_overlaps = ends_with_overlaps_by_contig
    Array[Array[Int]] starts = starts_by_contig
    Array[Array[Int]] ends = ends_by_contig
    Array[Array[String]] chunk_regions = chunk_regions_by_contig # per chunk: "all", or "PAR1" / "nonPAR" / "PAR2" on chrX
    File chunks_info = StoreMetricsInfo.chunks_info
    File failed_chunks = StoreMetricsInfo.failed_chunks
    File contigs_info = StoreMetricsInfo.contigs_info
    Int n_failed_chunks = StoreMetricsInfo.n_failed_chunks
  }
}
