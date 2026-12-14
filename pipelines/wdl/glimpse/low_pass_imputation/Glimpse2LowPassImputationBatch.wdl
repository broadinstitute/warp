version 1.0

# This workflow performs low-pass imputation using GLIMPSE2. It's designed to scale
# to approximately 1000 samples and be used as a subworkflow for Glimpse2LowPassImputation.wdl,
# which can handle larger sample sizes by splitting into batches and then merging results.

import "../../../../tasks/wdl/Glimpse2LowPassImputationTasks.wdl" as Glimpse2LowPassImputationTasks

workflow Glimpse2LowPassImputationBatch {
    # if this changes, update the batch_pipeline_version value in Glimpse2LowPassImputation.wdl
    String pipeline_version = "2.1.0"

    input {

        Array[String] contigs

        # this is the path to a directory that contains sites vcf, sites table, and reference chunks file. should end with a "/"
        String reference_panel_prefix

        File cram_manifest
        File fasta
        File fasta_index
        String output_basename

        File ref_dict
        String pipeline_header_line = ""

        Boolean impute_reference_only_variants = false
        Boolean call_indels = false

        # batch size used when calling SplitIntoBatches to make variant calls from the crams
        Int calling_batch_size = 100

        # override for cpu used for glimpse phase task. Mostly used to set to 1 for determinism in testing
        Int? glimpse_phase_cpu_override

        # Predefined machine types available to the GLIMPSE2 phase task, as (memory, machine type) tiers.
        # Each chunk runs on the smallest tier whose mem_gb covers its requested memory (the largest tier is
        # used if none does); see SelectGlimpsePhaseMachineTypes. To use a different machine family, add
        # intermediate sizes, or add headroom by understating mem_gb, supply a different table.
        Array[MachineTier] glimpse_phase_machine_tiers
        
        # WDL-level retry-on-OOM: if the first phase attempt exits with a non-zero code listed in
        # glimpse_phase_allowed_return_codes (e.g., 137 = OOM kill), the chunk is rerun once, this many tiers
        # further up the table. Set the step to 0 to disable the retry.
        Int glimpse_phase_oom_retry_tier_step
        Array[Int] glimpse_phase_allowed_return_codes

        String glimpse_docker
    }

    # we need to define this here so that it can be used in nested scatters below. Cromwell doesn't understand optional inputs
    # to tasks that are inside nested scatters, so we need to define a non-optional variable that we can use to pass the
    # value down to the GlimpsePhase task. If not defined, Cromwell fails the workflow
    Int defined_glimpse_phase_cpu_override = select_first([glimpse_phase_cpu_override, 4])

    call SplitCramManifestIntoBatchesOfStrings {
        input:
            batch_size = calling_batch_size,
            cram_manifest = cram_manifest
    }


    # For each batch of samples, split every CRAM into per-contig sub-CRAMs (inner scatter),
    # then transpose the result from [sample][contig] → [contig][sample]. This re-groups the
    # files so that the downstream BcftoolsMpileup scatter (over contigs × batches) can receive
    # all sample CRAMs for a given contig together.
    # Final shape: crams_to_use[batch_index][contig_index] = Array[File] (one file per sample).
    #
    # i.e.
    # crams_batches:
    #  batch[0]: [sampleA.cram, sampleB.cram, sampleC.cram]
    #  batch[1]: [sampleD.cram, sampleE.cram]
    #
    # SplitCramIntoContigChunks output (batch[0]):
    #  sampleA → [chr1.cram, chr2.cram, chr3.cram]   ← one row per sample
    #  sampleB → [chr1.cram, chr2.cram, chr3.cram]
    #  sampleC → [chr1.cram, chr2.cram, chr3.cram]
    #
    # After transpose (batch[0]):
    #  chr[0] → [sampleA_chr1.cram, sampleB_chr1.cram, sampleC_chr1.cram]
    #  chr[1] → [sampleA_chr2.cram, sampleB_chr2.cram, sampleC_chr2.cram]
    #  chr[2] → [sampleA_chr3.cram, sampleB_chr3.cram, sampleC_chr3.cram]
    #
    # Outer scatter collects these transposed arrays per sample batch

    scatter(i in range(length(SplitCramManifestIntoBatchesOfStrings.crams_batches))) {
        scatter(inner_index in range(length(SplitCramManifestIntoBatchesOfStrings.crams_batches[i]))) {
            call SplitCramIntoContigChunks {
                input:
                    cram = SplitCramManifestIntoBatchesOfStrings.crams_batches[i][inner_index],
                    cram_index = SplitCramManifestIntoBatchesOfStrings.cram_indices_batches[i][inner_index],
                    contigs = contigs,
                    ref_fasta = fasta,
                    ref_fasta_index = fasta_index
            }
        }
        Array[Array[File]] chromosome_grouped_chunked_crams = transpose(SplitCramIntoContigChunks.crams_chunked_by_contig)
        Array[Array[File]] chromosome_grouped_chunked_cram_indices = transpose(SplitCramIntoContigChunks.cram_indices_chunked_by_contig)
    }
    Array[Array[Array[File]]] crams_to_use = chromosome_grouped_chunked_crams
    Array[Array[Array[File]]] cram_indices_to_use = chromosome_grouped_chunked_cram_indices

    scatter(contig_index in range(length(contigs))) {
        File sites_vcf = reference_panel_prefix + "sites." + contigs[contig_index] + ".vcf.gz"
        File sites_vcf_index =reference_panel_prefix + "sites." + contigs[contig_index] + ".vcf.gz.tbi"
        File sites_table = reference_panel_prefix + "sites_table." + contigs[contig_index] + ".gz"
        File sites_table_index = reference_panel_prefix + "sites_table." + contigs[contig_index] + ".gz.tbi"
        File reference_chunks = reference_panel_prefix + "reference_chunks." + contigs[contig_index] + ".txt"

        scatter(batch_index in range(length(SplitCramManifestIntoBatchesOfStrings.crams_batches))) {
            call BcftoolsMpileup {
                input:
                    crams = crams_to_use[batch_index][contig_index],
                    cram_indices = cram_indices_to_use[batch_index][contig_index],
                    fasta = fasta,
                    fasta_index = fasta_index,
                    call_indels = call_indels,
                    sites_vcf = sites_vcf,
            }

            call BcftoolsCall {
                input:
                    mpileup_bcf = BcftoolsMpileup.output_bcf,
                    mpileup_bcf_index = BcftoolsMpileup.output_bcf_index,
                    sites_table = sites_table,
                    sites_table_index = sites_table_index,
            }

            call BcftoolsNorm {
                input:
                    calls_bcf = BcftoolsCall.output_bcf,
                    calls_bcf_index = BcftoolsCall.output_bcf_index
            }
        }

        if (length(BcftoolsNorm.output_vcf) > 1) {
            call BcftoolsMerge {
                input:
                    vcfs = BcftoolsNorm.output_vcf,
                    vcf_indices = BcftoolsNorm.output_vcf_index,
                    output_basename = output_basename
            }
        }

        File phase_input_vcf = select_first([BcftoolsMerge.merged_vcf, BcftoolsNorm.output_vcf[0]])
        File phase_input_vcf_index = select_first([BcftoolsMerge.merged_vcf_index, BcftoolsNorm.output_vcf_index[0]])

        call ComputeShardsAndMemoryPerShard {
            input:
                reference_chunks_memory = reference_chunks
        }

        call SelectGlimpsePhaseMachineTypes {
            input:
                requested_mem_gb = ComputeShardsAndMemoryPerShard.mem_gb_per_chunk,
                num_shards = length(ComputeShardsAndMemoryPerShard.reference_chunk_file_paths),
                machine_tiers = glimpse_phase_machine_tiers,
                retry_tier_step = glimpse_phase_oom_retry_tier_step
        }

        scatter (reference_chunk_index in range(length(ComputeShardsAndMemoryPerShard.reference_chunk_file_paths))) {

            call GlimpsePhase as GlimpsePhase_Try1 {
                input:
                    reference_chunk = ComputeShardsAndMemoryPerShard.reference_chunk_file_paths[reference_chunk_index],
                    input_vcf = phase_input_vcf,
                    input_vcf_index = phase_input_vcf_index,
                    impute_reference_only_variants = impute_reference_only_variants,
                    call_indels = call_indels,
                    machine_type = SelectGlimpsePhaseMachineTypes.machine_types[reference_chunk_index],
                    cpu = defined_glimpse_phase_cpu_override,
                    docker = glimpse_docker,
                    # an OOM is only tolerated if there is a larger machine to rerun on; otherwise it is a real failure
                    allowed_return_codes = if SelectGlimpsePhaseMachineTypes.retry_machine_types[reference_chunk_index] != SelectGlimpsePhaseMachineTypes.machine_types[reference_chunk_index] then glimpse_phase_allowed_return_codes else [0]
            }

            call Glimpse3Phase as Glimpse3Phase_Try1 {
                input:
                    reference_chunk = ComputeShardsAndMemoryPerShard.reference_chunk_file_paths[reference_chunk_index],
                    ser_helper_file = "gs://fc-secure-a64b4a9a-eae4-4767-b95f-8ab54b8f31e7/reference_panels/aou_anvil/v1_left_aligned/" + basename(ComputeShardsAndMemoryPerShard.reference_chunk_file_paths[reference_chunk_index], ".bin") + ".ser",
                    input_vcf = phase_input_vcf,
                    input_vcf_index = phase_input_vcf_index,
                    impute_reference_only_variants = impute_reference_only_variants,
                    call_indels = call_indels,
                    machine_type = SelectGlimpsePhaseMachineTypes.machine_types[reference_chunk_index],
                    cpu = defined_glimpse_phase_cpu_override,
                    docker = glimpse_docker,
                # an OOM is only tolerated if there is a larger machine to rerun on; otherwise it is a real failure
                    allowed_return_codes = if SelectGlimpsePhaseMachineTypes.retry_machine_types[reference_chunk_index] != SelectGlimpsePhaseMachineTypes.machine_types[reference_chunk_index] then glimpse_phase_allowed_return_codes else [0]
            }

            # A tolerated OOM leaves no success marker; rerun on the retry machine, resuming from the first attempt's
            # checkpoint if it wrote one. Only success is accepted here.
            if (!defined(GlimpsePhase_Try1.success_marker)) {
                call GlimpsePhase as GlimpsePhase_Try2 {
                    input:
                        reference_chunk = ComputeShardsAndMemoryPerShard.reference_chunk_file_paths[reference_chunk_index],
                        input_vcf = phase_input_vcf,
                        input_vcf_index = phase_input_vcf_index,
                        impute_reference_only_variants = impute_reference_only_variants,
                        call_indels = call_indels,
                        machine_type = SelectGlimpsePhaseMachineTypes.retry_machine_types[reference_chunk_index],
                        checkpoint_from_previous_attempt = GlimpsePhase_Try1.checkpoint_for_retry,
                        cpu = defined_glimpse_phase_cpu_override,
                        docker = glimpse_docker,
                        allowed_return_codes = [0]
                }
            }

            # A tolerated OOM leaves no success marker; rerun on the retry machine, resuming from the first attempt's
            # checkpoint if it wrote one. Only success is accepted here.
            if (!defined(Glimpse3Phase_Try1.success_marker)) {
                call Glimpse3Phase as Glimpse3Phase_Try2 {
                    input:
                        reference_chunk = ComputeShardsAndMemoryPerShard.reference_chunk_file_paths[reference_chunk_index],
                        ser_helper_file = "gs://fc-secure-a64b4a9a-eae4-4767-b95f-8ab54b8f31e7/reference_panels/aou_anvil/v1_left_aligned/" + basename(ComputeShardsAndMemoryPerShard.reference_chunk_file_paths[reference_chunk_index], ".bin") + ".ser",
                        input_vcf = phase_input_vcf,
                        input_vcf_index = phase_input_vcf_index,
                        impute_reference_only_variants = impute_reference_only_variants,
                        call_indels = call_indels,
                        machine_type = SelectGlimpsePhaseMachineTypes.retry_machine_types[reference_chunk_index],
                        checkpoint_from_previous_attempt = GlimpsePhase_Try1.checkpoint_for_retry,
                        cpu = defined_glimpse_phase_cpu_override,
                        docker = glimpse_docker,
                        allowed_return_codes = [0]
                }
            }

            # check for existence of success_marker before accepting Try1 output
            # (to avoid truncated or erroneous output from bad attempts that hit an allowed return code)
            File final_phase_vcf = select_first([if defined(GlimpsePhase_Try1.success_marker) then GlimpsePhase_Try1.imputed_vcf else GlimpsePhase_Try2.imputed_vcf])
            File final_phase_vcf_index = select_first([if defined(GlimpsePhase_Try1.success_marker) then GlimpsePhase_Try1.imputed_vcf_index else GlimpsePhase_Try2.imputed_vcf_index])

            File final_phase3_vcf = select_first([if defined(Glimpse3Phase_Try1.success_marker) then Glimpse3Phase_Try1.imputed_vcf else Glimpse3Phase_Try2.imputed_vcf])
            File final_phase3_vcf_index = select_first([if defined(Glimpse3Phase_Try1.success_marker) then Glimpse3Phase_Try1.imputed_vcf_index else Glimpse3Phase_Try2.imputed_vcf_index])
        }

        call GlimpseLigate {
            input:
                imputed_chunks = final_phase_vcf,
                imputed_chunks_indices = final_phase_vcf_index,
                output_basename = output_basename,
                docker = glimpse_docker
        }

        call Glimpse3Ligate {
            input:
                imputed_chunks = final_phase3_vcf,
                imputed_chunks_indices = final_phase3_vcf_index,
                output_basename = output_basename,
                docker = glimpse_docker
        }

        call Glimpse2LowPassImputationTasks.UpdateHeader {
            input:
                bcf = GlimpseLigate.imputed_bcf,
                ref_dict = ref_dict,
                pipeline_header_line = pipeline_header_line,
                output_basename = output_basename + "." + contigs[contig_index] + ".imputed",
                docker = glimpse_docker
        }

        call Glimpse2LowPassImputationTasks.UpdateHeader as Glimpse3UpdateHeader {
            input:
                bcf = Glimpse3Ligate.imputed_bcf,
                ref_dict = ref_dict,
                pipeline_header_line = pipeline_header_line,
                output_basename = output_basename + "." + contigs[contig_index] + ".imputed",
                docker = glimpse_docker
        }
    }

    output {
        Array[File] imputed_contig_ligated_bcfs = UpdateHeader.output_bcf
        Array[File] imputed_contig_ligated_bcf_indices = UpdateHeader.output_bcf_idx
        Array[File] updated_headers = UpdateHeader.updated_header

        Array[File] glimpse3_imputed_contig_ligated_bcfs = Glimpse3UpdateHeader.output_bcf
        Array[File] glimpse3_imputed_contig_ligated_bcf_indices = Glimpse3UpdateHeader.output_bcf_idx
        Array[File] glimpse3_updated_headers = Glimpse3UpdateHeader.updated_header
        Int total_samples = SplitCramManifestIntoBatchesOfStrings.total_samples
    }
}

struct MachineTier {
    Int mem_gb                  # memory of the machine type, in GiB
    String machine_type         # GCP predefined machine type, e.g. "c3d-highmem-4"
}

task SplitCramManifestIntoBatchesOfStrings {
    input {
        Int batch_size
        File cram_manifest
    }

    command <<<
        set -euxo pipefail

        cat <<EOF > script.py
        import json
        import pandas as pd

        batch_size = ~{batch_size}

        # Read the manifest
        df = pd.read_csv("~{cram_manifest}", sep='\t')

        # Check for required columns
        required_cols = ['cram_path', 'cram_index_path']
        missing_cols = [col for col in required_cols if col not in df.columns]

        if missing_cols:
            print(f"Missing required columns in the CRAM manifest: {', '.join(missing_cols)}.", file=sys.stderr)
            exit(1)

        crams = df['cram_path'].tolist()
        cram_indices = df['cram_index_path'].tolist()

        crams_batches = [crams[i:i + batch_size] for i in range(0, len(crams), batch_size)]
        cram_indices_batches = [cram_indices[i:i + batch_size] for i in range(0, len(cram_indices), batch_size)]

        with open('crams.json', 'w') as json_file:
            json.dump(crams_batches, json_file)
        with open('cram_indices.json', 'w') as json_file:
            json.dump(cram_indices_batches, json_file)

        with open('total_samples.txt', 'w') as total_sample_file:
            total_sample_file.write(str(len(crams)))
        EOF
        python3 script.py
    >>>

    runtime {
        docker: "us.gcr.io/broad-dsde-methods/python-data-slim:1.0"
        cpu: 1
        disks: "local-disk 10 HDD"
        memory: "1 GiB"
        preemptible: 3
        maxRetries: 1
        noAddress: true
    }

    output {
        Array[Array[String]] crams_batches = read_json('crams.json')
        Array[Array[String]] cram_indices_batches = read_json('cram_indices.json')
        Int total_samples = read_int("total_samples.txt")
    }
}

task ComputeShardsAndMemoryPerShard {
    input {
        File reference_chunks_memory
    }

    command <<<
        set -euxo pipefail

        python3 << EOF
        import pandas as pd
        import numpy as np


        df = pd.read_csv('~{reference_chunks_memory}', sep='\t', header=None, usecols=[0,1,2], names=['contig', 'reference_shard', 'base_gb'])

        # write out reference shards to process
        df['reference_shard'].to_csv('reference_shard_file_paths.tsv', sep='\t', index=False, header=None)

        # calculate memory usage and save to file
        df['mem_gb'] = df['base_gb']
        df['mem_gb'] = df['mem_gb'].apply(lambda x: min(240, int(np.ceil(x))))  # cap at 240 GB to match C3D VM tier
        df['mem_gb'].to_csv('memory_per_chunk.tsv', sep='\t', index=False, header=None)
        EOF
    >>>

    runtime {
        docker : "us.gcr.io/broad-dsde-methods/python-data-slim:1.0"
        maxRetries: 1
        noAddress: true
    }

    output {
        Array[String] reference_chunk_file_paths = read_lines("reference_shard_file_paths.tsv")
        Array[Int] mem_gb_per_chunk = read_lines("memory_per_chunk.tsv")
    }
}

task SplitCramIntoContigChunks {
    input {
        File cram
        File cram_index
        Array[String] contigs

        File ref_fasta
        File ref_fasta_index
    }
    Int disk_size_gb = ceil(2.2*size(cram, "GiB") + size(ref_fasta, "GiB")) + 10

    command <<<
        set -euxo pipefail

        mkdir -p chunked

        # Make the CRAM and CRAM index live next to eachother
        ln -sf ~{cram} "$(basename ~{cram})"
        ln -sf ~{cram_index} "$(basename ~{cram}).crai"

        : > crams_chunked_by_contig.txt
        : > cram_indices_chunked_by_contig.txt

        i=0
        for contig in ~{sep=' ' contigs}; do
            output_cram=$(printf "chunked/%06d.cram" "${i}")

            samtools view \
                -C \
                -T ~{ref_fasta} \
                -o "${output_cram}" \
                "$(basename ~{cram})" \
                "${contig}"

            samtools index "${output_cram}"

            i=$((i + 1))
        done
    >>>

    runtime {
        docker : "us.gcr.io/broad-dsp-lrma/lr-gcloud-samtools:0.1.23.1"
        disks: "local-disk " + disk_size_gb + " HDD"
        memory: "4 GiB"
        cpu: 1
        preemptible: 3
        maxRetries: 1
        noAddress: true
    }

    output {
        Array[File] crams_chunked_by_contig = glob("chunked/*.cram")
        Array[File] cram_indices_chunked_by_contig = glob("chunked/*.crai")
    }
}

task BcftoolsMpileup {
    input {
        Array[File] crams
        Array[File] cram_indices
        File fasta
        File fasta_index
        Boolean call_indels

        File sites_vcf

        Int seed = 12345
        Int mem_gb = 6
        Int cpu = 1
        Int preemptible = 0
        Int max_retries = 3
    }

    Int disk_size_gb = ceil(2.5*size(crams, "GiB") + size(fasta, "GiB") + size(sites_vcf, "GiB")) + 10

    command <<<
        set -xeuo pipefail

        bcftools mpileup -f ~{fasta} ~{if !call_indels then "-I" else ""} --seed ~{seed} -E -a 'FORMAT/DP,FORMAT/AD' -T ~{sites_vcf} -Ob -o mpileup.bcf.gz ~{sep=" " crams}
        bcftools index mpileup.bcf.gz
    >>>

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        disks: "local-disk " + disk_size_gb + " HDD"
        memory: mem_gb + " GiB"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        noAddress: true
    }

    output {
        File output_bcf = "mpileup.bcf.gz"
        File output_bcf_index = "mpileup.bcf.gz.csi"
    }
}

task BcftoolsCall {
    input {
        File mpileup_bcf
        File mpileup_bcf_index

        File sites_table
        File sites_table_index

        Int mem_gb = 12
        Int cpu = 1
        Int preemptible = 3
        Int max_retries = 3
    }

    Int disk_size_gb = ceil(3*size(mpileup_bcf, "GiB") + size(sites_table, "GiB")) + 10

    command <<<
        set -xeuo pipefail

        bcftools call -Am -C alleles -T ~{sites_table} -Oz ~{mpileup_bcf} -o calls.bcf.gz
        bcftools index calls.bcf.gz
    >>>

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        disks: "local-disk " + disk_size_gb + " SSD"
        memory: mem_gb + " GiB"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        noAddress: true
    }

    output {
        File output_bcf = "calls.bcf.gz"
        File output_bcf_index = "calls.bcf.gz.csi"
    }
}

task BcftoolsNorm {
    input {
        File calls_bcf
        File calls_bcf_index

        Int mem_gb = 6
        Int cpu = 1
        Int preemptible = 3
        Int max_retries = 3
    }

    Int disk_size_gb = ceil(2*size(calls_bcf, "GiB")) + 10

    command <<<
        set -xeuo pipefail


        bcftools norm -m -both -Oz -o normalized.vcf.gz ~{calls_bcf}
        bcftools index -t normalized.vcf.gz
    >>>

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        disks: "local-disk " + disk_size_gb + " SSD"
        memory: mem_gb + " GiB"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        noAddress: true
    }

    output {
        File output_vcf = "normalized.vcf.gz"
        File output_vcf_index = "normalized.vcf.gz.tbi"
    }
}

task BcftoolsMerge {
    input {
        Array[File] vcfs
        Array[File] vcf_indices
        Int mem_gb = 6
        Int cpu = 1
        Int preemptible = 0
        Int max_retries = 3

        String output_basename
    }

    Int disk_size_gb = ceil(3*size(vcfs, "GiB")) + 50

    command <<<
        set -euxo pipefail
        bcftools merge -O z -o ~{output_basename}.bcftools.merged.vcf.gz ~{sep=" " vcfs}
        bcftools index -t ~{output_basename}.bcftools.merged.vcf.gz
    >>>

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        disks: "local-disk " + disk_size_gb + " HDD"
        memory: mem_gb + " GiB"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        noAddress: true
    }

    output {
        File merged_vcf = "~{output_basename}.bcftools.merged.vcf.gz"
        File merged_vcf_index = "~{output_basename}.bcftools.merged.vcf.gz.tbi"
    }
}

# Chooses the machine type for each GLIMPSE2 phase shard, and the machine type to rerun it on after an OOM.
# Each shard gets the smallest tier whose mem_gb covers its requested memory (the largest tier if none does);
# the retry machine is retry_tier_step tiers further up, capped at the largest tier.
# This task is identical in Glimpse2LowPassImputationBatch.wdl and Glimpse2SVImputationBatch.wdl; keep them in sync.
task SelectGlimpsePhaseMachineTypes {
    input {
        Array[Int] requested_mem_gb     # per shard, in GiB; shards beyond the end of this array use default_mem_gb
        Int num_shards
        Int default_mem_gb = 16
        Array[MachineTier] machine_tiers
        Int retry_tier_step
    }

    command <<<
        set -euxo pipefail

        python3 << EOF
        import json

        with open('~{write_json(machine_tiers)}') as f:
            tiers = sorted(json.load(f), key=lambda tier: tier['mem_gb'])
        with open('~{write_json(requested_mem_gb)}') as f:
            requested_mem_gb = json.load(f)

        if not tiers:
            raise SystemExit('machine_tiers must contain at least one tier')

        largest = len(tiers) - 1
        retry_tier_step = max(~{retry_tier_step}, 0)

        with open('machine_types.txt', 'w') as first, open('retry_machine_types.txt', 'w') as retry:
            for shard in range(~{num_shards}):
                mem_gb = requested_mem_gb[shard] if shard < len(requested_mem_gb) else ~{default_mem_gb}
                tier = next((i for i, t in enumerate(tiers) if t['mem_gb'] >= mem_gb), largest)
                first.write(tiers[tier]['machine_type'] + '\n')
                retry.write(tiers[min(tier + retry_tier_step, largest)]['machine_type'] + '\n')
        EOF
    >>>

    runtime {
        docker: "us.gcr.io/broad-dsde-methods/python-data-slim:1.0"
        cpu: 1
        disks: "local-disk 10 HDD"
        memory: "1 GiB"
        preemptible: 3
        maxRetries: 1
        noAddress: true
    }

    output {
        Array[String] machine_types = read_lines("machine_types.txt")
        # equal to machine_types for a shard that has no larger tier to move to (or when retry_tier_step is 0)
        Array[String] retry_machine_types = read_lines("retry_machine_types.txt")
    }
}

task GlimpsePhase {
    input {
        File input_vcf
        File input_vcf_index
        File reference_chunk

        Boolean impute_reference_only_variants
        Boolean call_indels
        Int? n_burnin
        Int? n_main
        Int? effective_population_size
        Int seed = 15052011

        Int cpu = 4 # note that setting cpu > 1 will introduce non-determinism in GLIMPSE Phase due to multi-threading
        String machine_type
        # return codes Cromwell treats as success; if this includes an OOM code, check success_marker before using outputs
        Array[Int] allowed_return_codes = [0]
        # checkpoint_for_retry from an earlier attempt of the same shard that ran out of memory; must be a valid checkpoint
        File? checkpoint_from_previous_attempt
        Int disk_size_gb = ceil(size(input_vcf, "GiB") + size(reference_chunk, "GiB") + size(checkpoint_from_previous_attempt, "GiB") + 30)
        Int preemptible = 0
        # retries after a failure that is not a preemption
        Int max_retries = 0
        String docker
    }

    parameter_meta {
        input_vcf: {
                   localization_optional: false
               }
        input_vcf_index: {
                          localization_optional: false
                      }
    }

    meta {
        volatile: true
    }

    command <<<
        set -euo pipefail

        # fetch the access token before turning on command tracing, so that it is not written to the task log
        export GCS_OAUTH_TOKEN=$(/google-cloud-sdk/bin/gcloud auth application-default print-access-token)
        set -x

        cmd="/usr/local/bin/GLIMPSE2_phase \
        --input-gl ~{input_vcf} \
        --reference ~{reference_chunk} \
        --output phase_output.bcf \
        --threads ~{cpu} \
        --seed ~{seed} \
        ~{if impute_reference_only_variants then "--impute-reference-only-variants" else ""} ~{if call_indels then "--call-indels" else ""} \
        ~{"--burnin " + n_burnin} ~{"--main " + n_main} \
        ~{"--ne " + effective_population_size} \
        --checkpoint-file-out checkpoint.bin"

        # Resume from this call's own checkpoint if Cromwell restored one (e.g. after a preemption); otherwise from
        # the checkpoint handed over by a previous attempt that ran out of memory, if there is one.
        if [ -s "checkpoint.bin" ]; then
            cmd="$cmd --checkpoint-file-in checkpoint.bin"
        else
            cmd="$cmd ~{"--checkpoint-file-in " + checkpoint_from_previous_attempt}"
        fi



        #check for read error which corresponds exactly to end of cram/bam block.
        #This currently triggers a warning message from htslib, but doesn't return any error.
        #We need to make sure that stderr is maintained since cromwell looks for oom strings
        #in stderr

        glimpse_rc=0
        eval $cmd 2> >(tee glimpse_stderr.log >&2) || glimpse_rc=$?

        if [ "$glimpse_rc" -ne 0 ]; then
            # Expose the latest checkpoint so that a retry on a larger machine can resume from it (see allowed_return_codes).
            if [ -s "checkpoint.bin" ]; then
                ln checkpoint.bin checkpoint_for_retry.bin || cp checkpoint.bin checkpoint_for_retry.bin
            fi
            exit "$glimpse_rc"
        fi

        if grep -q "EOF marker is absent" glimpse_stderr.log; then
            echo "An input file appears to be truncated.  This may be either a truly truncated file which needs to be fixed, or a networking error which can just be retried."
        exit 1
        fi

        # written last: its presence tells the workflow that this attempt completed (see allowed_return_codes)
        touch success_marker.txt
    >>>

    runtime {
        docker: "us.gcr.io/broad-dsde-methods/jsotobroad/glimpse2:v2.1"
        disks: "local-disk " + disk_size_gb + " SSD"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        checkpointFile: "checkpoint.bin"
        noAddress: true
        # machine_type sets both memory and vCPUs; on GCP it takes precedence over cpu, which is kept for other backends
        predefinedMachineType: machine_type
        continueOnReturnCode: allowed_return_codes
    }

    output {
        # optional because an attempt that ends with a tolerated OOM return code produces no (complete) outputs
        File? imputed_vcf = "phase_output.bcf"
        File? imputed_vcf_index = "phase_output.bcf.csi"
        File? success_marker = "success_marker.txt"
        # only present when GLIMPSE exited non-zero after writing a checkpoint
        File? checkpoint_for_retry = "checkpoint_for_retry.bin"
    }
}

task GlimpseLigate {
    input {
        Array[File] imputed_chunks
        Array[File] imputed_chunks_indices
        String output_basename

        Int mem_gb = 4
        Int cpu = 2
        Int disk_size_gb = ceil(3 * size(imputed_chunks, "GiB") + 100)
        Int preemptible = 0
        Int max_retries = 0
        String docker
    }

    meta {
        volatile: true
    }

    command <<<
        set -xeuo pipefail

        NPROC=$(nproc)
        echo "nproc reported ${NPROC} CPUs, using that number as the threads argument for GLIMPSE."

        /usr/local/bin/GLIMPSE2_ligate --input ~{write_lines(imputed_chunks)} --output ~{output_basename}.imputed.bcf --threads ${NPROC}

        # GLIMPSE2_ligate creates an index, but it is not compatible with GATK tools so we regenerate it with tabix
        bcftools index -f ~{output_basename}.imputed.bcf
    >>>

    runtime {
        docker: "us.gcr.io/broad-dsde-methods/jsotobroad/glimpse2:v2.1"
        disks: "local-disk " + disk_size_gb + " HDD"
        memory: mem_gb + " GiB"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        noAddress: true
    }

    output {
        File imputed_bcf = "~{output_basename}.imputed.bcf"
        File imputed_bcf_index = "~{output_basename}.imputed.bcf.csi"
    }
}

task Glimpse3Phase {
    input {
        File input_vcf
        File input_vcf_index
        File reference_chunk
        File ser_helper_file

        Boolean impute_reference_only_variants
        Boolean call_indels
        Int? n_burnin
        Int? n_main
        Int? effective_population_size
        Int seed = 15052011

        Int cpu = 4 # note that setting cpu > 1 will introduce non-determinism in GLIMPSE Phase due to multi-threading
        String machine_type
        # return codes Cromwell treats as success; if this includes an OOM code, check success_marker before using outputs
        Array[Int] allowed_return_codes = [0]
        # checkpoint_for_retry from an earlier attempt of the same shard that ran out of memory; must be a valid checkpoint
        File? checkpoint_from_previous_attempt
        Int disk_size_gb = ceil(size(input_vcf, "GiB") + size(reference_chunk, "GiB") + size(checkpoint_from_previous_attempt, "GiB") + 30)
        Int preemptible = 0
        # retries after a failure that is not a preemption
        Int max_retries = 0
        String docker
    }

    meta {
        volatile: true
    }

    parameter_meta {
        input_vcf: {
                       localization_optional: false
                   }
        input_vcf_index: {
                             localization_optional: false
                         }
    }

    command <<<
        set -euo pipefail

        # fetch the access token before turning on command tracing, so that it is not written to the task log
        export GCS_OAUTH_TOKEN=$(/google-cloud-sdk/bin/gcloud auth application-default print-access-token)
        set -x

        cmd="/app/phase/bin/GLIMPSE2_phase \
        --input-gl ~{input_vcf} \
        --reference ~{reference_chunk} \
        --output phase_output.bcf \
        --threads ~{cpu} \
        --seed ~{seed} \
        --mupbwt \
        ~{if impute_reference_only_variants then "--impute-reference-only-variants" else ""} ~{if call_indels then "--call-indels" else ""} \
        ~{"--burnin " + n_burnin} ~{"--main " + n_main} \
        ~{"--ne " + effective_population_size} \
        --checkpoint-file-out checkpoint.bin"

        # Resume from this call's own checkpoint if Cromwell restored one (e.g. after a preemption); otherwise from
        # the checkpoint handed over by a previous attempt that ran out of memory, if there is one.
        if [ -s "checkpoint.bin" ]; then
            cmd="$cmd --checkpoint-file-in checkpoint.bin"
        else
            cmd="$cmd ~{"--checkpoint-file-in " + checkpoint_from_previous_attempt}"
        fi



        #check for read error which corresponds exactly to end of cram/bam block.
        #This currently triggers a warning message from htslib, but doesn't return any error.
        #We need to make sure that stderr is maintained since cromwell looks for oom strings
        #in stderr

        glimpse_rc=0
        eval $cmd 2> >(tee glimpse_stderr.log >&2) || glimpse_rc=$?

        if [ "$glimpse_rc" -ne 0 ]; then
            # Expose the latest checkpoint so that a retry on a larger machine can resume from it (see allowed_return_codes).
            if [ -s "checkpoint.bin" ]; then
                ln checkpoint.bin checkpoint_for_retry.bin || cp checkpoint.bin checkpoint_for_retry.bin
            fi
            exit "$glimpse_rc"
        fi

        if grep -q "EOF marker is absent" glimpse_stderr.log; then
            echo "An input file appears to be truncated.  This may be either a truly truncated file which needs to be fixed, or a networking error which can just be retried."
        exit 1
        fi

        # written last: its presence tells the workflow that this attempt completed (see allowed_return_codes)
        touch success_marker.txt
    >>>

    runtime {
        docker: "us.gcr.io/broad-dsde-methods/jsotobroad/glimpse3:46abb379e2f83ae42210c61899b95f468f99ac9b"
        disks: "local-disk " + disk_size_gb + " SSD"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        checkpointFile: "checkpoint.bin"
        noAddress: true
        # machine_type sets both memory and vCPUs; on GCP it takes precedence over cpu, which is kept for other backends
        predefinedMachineType: machine_type
        continueOnReturnCode: allowed_return_codes
    }

    output {
        # optional because an attempt that ends with a tolerated OOM return code produces no (complete) outputs
        File? imputed_vcf = "phase_output.bcf"
        File? imputed_vcf_index = "phase_output.bcf.csi"
        File? success_marker = "success_marker.txt"
        # only present when GLIMPSE exited non-zero after writing a checkpoint
        File? checkpoint_for_retry = "checkpoint_for_retry.bin"
    }
}

task Glimpse3Ligate {
    input {
        Array[File] imputed_chunks
        Array[File] imputed_chunks_indices
        String output_basename

        Int mem_gb = 4
        Int cpu = 2
        Int disk_size_gb = ceil(3 * size(imputed_chunks, "GiB") + 100)
        Int preemptible = 0
        Int max_retries = 0
        String docker
    }

    meta {
        volatile: true
    }

    command <<<
        set -xeuo pipefail

        NPROC=$(nproc)
        echo "nproc reported ${NPROC} CPUs, using that number as the threads argument for GLIMPSE."

        /app/ligate/bin/GLIMPSE2_ligate --input ~{write_lines(imputed_chunks)} --output ~{output_basename}.imputed.bcf --threads ${NPROC}

        # GLIMPSE2_ligate creates an index, but it is not compatible with GATK tools so we regenerate it with tabix
        bcftools index -f ~{output_basename}.imputed.bcf
    >>>

    runtime {
        docker: "us.gcr.io/broad-dsde-methods/jsotobroad/glimpse3:46abb379e2f83ae42210c61899b95f468f99ac9b"
        disks: "local-disk " + disk_size_gb + " HDD"
        memory: mem_gb + " GiB"
        cpu: cpu
        preemptible: preemptible
        maxRetries: max_retries
        noAddress: true
    }

    output {
        File imputed_bcf = "~{output_basename}.imputed.bcf"
        File imputed_bcf_index = "~{output_basename}.imputed.bcf.csi"
    }
}
