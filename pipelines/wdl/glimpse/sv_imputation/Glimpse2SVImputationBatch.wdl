version 1.0

import "../../../../tasks/wdl/Glimpse2SVImputationTasks.wdl" as Glimpse2SVImputationTasks

workflow Glimpse2SVImputationBatch {
    # if this changes, update the batch_pipeline_version value in Glimpse2SVImputation.wdl
    String pipeline_version = "1.1.0"

    input {
        File input_preprocessed_joint_vcf_or_bcf
        File input_preprocessed_joint_vcf_or_bcf_idx

        Array[String] chromosomes
        File genetic_maps_tsv
        File chunked_panel_json
        File ref_dict

        String? extra_phase_args
        # override for cpu used for glimpse phase task. Mostly used to set to 1 for determinism in testing, defaults to 4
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

        String output_basename

        # inputs for PopAndMarginalizeCollisions
        File pop_glimpse2_panel_resources_json

        # optional additional header line to add to the output VCF
        String? pipeline_header_line

        String glimpse2_docker
    }

    Map[String, ChunkedPanelChromosome] chunked_panel = read_json(chunked_panel_json)

    Map[String, String] genetic_maps_dict = read_map(genetic_maps_tsv)
    Map[String, PopAndMarginalizePanelResourcesChromosome] pop_glimpse2_panel_resources = read_json(pop_glimpse2_panel_resources_json)

    # we need to define this here so that it can be used in nested scatters below. Cromwell doesn't understand optional inputs
    # to tasks that are inside nested scatters, so we need to define a non-optional variable that we can use to pass the
    # value down to the GlimpsePhase task. If not defined, Cromwell fails the workflow
    Int defined_glimpse_phase_cpu_override = select_first([glimpse_phase_cpu_override, 4])

    scatter (chromosome in chromosomes) {
        String genetic_map = genetic_maps_dict[chromosome]

        Array[String] input_regions = chunked_panel[chromosome].input_regions
        Array[String] output_regions = chunked_panel[chromosome].output_regions
        Array[File] panel_split_chunk_bins = chunked_panel[chromosome].panel_split_chunk_bins
        Array[Int] defined_phase_base_mem_values = select_first([chunked_panel[chromosome].phase_base_mem, []])

        File panel_bubble_split_sites_only_vcf = pop_glimpse2_panel_resources[chromosome].panel_bubble_split_sites_only_vcf
        File panel_bubble_split_sites_only_vcf_idx = pop_glimpse2_panel_resources[chromosome].panel_bubble_split_sites_only_vcf_idx
        File panel_popped_sites_only_vcf_gz = pop_glimpse2_panel_resources[chromosome].panel_popped_sites_only_vcf_gz
        File panel_popped_sites_only_vcf_gz_tbi = pop_glimpse2_panel_resources[chromosome].panel_popped_sites_only_vcf_gz_tbi
        Array[String] pop_regions = select_first([pop_glimpse2_panel_resources[chromosome].pop_regions, output_regions])

        call SelectGlimpsePhaseMachineTypes {
            input:
                requested_mem_gb = defined_phase_base_mem_values,
                num_shards = length(output_regions),
                machine_tiers = glimpse_phase_machine_tiers,
                retry_tier_step = glimpse_phase_oom_retry_tier_step
        }

        scatter (k in range(length(output_regions))) {

            call GLIMPSE2Phase as ChunkedGLIMPSE2Phase_Try1 {
                input:
                    input_vcf_or_bcf = input_preprocessed_joint_vcf_or_bcf,
                    input_vcf_or_bcf_idx = input_preprocessed_joint_vcf_or_bcf_idx,
                    panel_split_chunk_bin = panel_split_chunk_bins[k],
                    input_region = input_regions[k],
                    output_region = output_regions[k],
                    genetic_map = genetic_map,
                    output_basename = output_basename + ".shard-" + k + ".glimpse2.phased",
                    extra_phase_args = extra_phase_args,
                    docker = glimpse2_docker,
                    machine_type = SelectGlimpsePhaseMachineTypes.machine_types[k],
                    threads = defined_glimpse_phase_cpu_override,
                    # an OOM is only tolerated if there is a larger machine to rerun on; otherwise it is a real failure
                    allowed_return_codes = if SelectGlimpsePhaseMachineTypes.retry_machine_types[k] != SelectGlimpsePhaseMachineTypes.machine_types[k] then glimpse_phase_allowed_return_codes else [0]
            }

            # A tolerated OOM leaves no success marker; rerun on the retry machine, resuming from the first attempt's
            # checkpoint if it wrote one. Only success is accepted here.
            if (!defined(ChunkedGLIMPSE2Phase_Try1.success_marker)) {
                call GLIMPSE2Phase as ChunkedGLIMPSE2Phase_Try2 {
                    input:
                        input_vcf_or_bcf = input_preprocessed_joint_vcf_or_bcf,
                        input_vcf_or_bcf_idx = input_preprocessed_joint_vcf_or_bcf_idx,
                        panel_split_chunk_bin = panel_split_chunk_bins[k],
                        input_region = input_regions[k],
                        output_region = output_regions[k],
                        genetic_map = genetic_map,
                        output_basename = output_basename + ".shard-" + k + ".glimpse2.phased",
                        extra_phase_args = extra_phase_args,
                        docker = glimpse2_docker,
                        machine_type = SelectGlimpsePhaseMachineTypes.retry_machine_types[k],
                        checkpoint_from_previous_attempt = ChunkedGLIMPSE2Phase_Try1.checkpoint_for_retry,
                        threads = defined_glimpse_phase_cpu_override,
                        allowed_return_codes = [0]
                }
            }

            # check for existence of success_marker before accepting Try1 output
            # (to avoid truncated or erroneous output from bad attempts that hit an allowed return code)
            File final_phased_bcf = select_first([if defined(ChunkedGLIMPSE2Phase_Try1.success_marker) then ChunkedGLIMPSE2Phase_Try1.phased_bcf else ChunkedGLIMPSE2Phase_Try2.phased_bcf])
            File final_phased_bcf_idx = select_first([if defined(ChunkedGLIMPSE2Phase_Try1.success_marker) then ChunkedGLIMPSE2Phase_Try1.phased_bcf_idx else ChunkedGLIMPSE2Phase_Try2.phased_bcf_idx])
        }

        call GLIMPSE2Ligate {
            input:
                phased_vcfs_or_bcfs = final_phased_bcf,
                phased_vcf_or_bcf_idxs = final_phased_bcf_idx,
                output_basename = output_basename + ".glimpse2.bubble",
                docker = glimpse2_docker
        }

        # Update VCF header with reference dictionary
        call UpdateHeader {
            input:
                to_be_reheadered_bcf = GLIMPSE2Ligate.ligated_bcf,
                source_header_vcf_or_bcf = input_preprocessed_joint_vcf_or_bcf,
                ref_dict = ref_dict,
                output_basename = output_basename +  "." + chromosome + ".glimpse2.bubble.updated_header",
                docker = glimpse2_docker,
                pipeline_header_line = pipeline_header_line
        }

        scatter (k in range(length(pop_regions))) {
            call PopAndMarginalizeCollisions {
                input:
                    posteriors_vcf_or_bcf = UpdateHeader.output_bcf,
                    posteriors_vcf_or_bcf_idx = UpdateHeader.output_bcf_index,
                    panel_bubble_split_sites_only_vcf = panel_bubble_split_sites_only_vcf,
                    panel_bubble_split_sites_only_vcf_idx = panel_bubble_split_sites_only_vcf_idx,
                    panel_popped_sites_only_vcf_gz = panel_popped_sites_only_vcf_gz,
                    panel_popped_sites_only_vcf_gz_tbi = panel_popped_sites_only_vcf_gz_tbi,
                    region = pop_regions[k],
                    output_basename = output_basename + ".shard-" + k + ".glimpse2.popped"
            }
        }

        call Glimpse2SVImputationTasks.ConcatBcfs as ConcatPopAndMarginalizeCollisions {
            input:
                bcfs = PopAndMarginalizeCollisions.popped_bcf,
                bcf_idxs = PopAndMarginalizeCollisions.popped_bcf_idx,
                output_basename = output_basename + "." + chromosome + ".glimpse2.popped",
                extra_args = "--naive",
        }
    }

    output {
        Array[File] glimpse2_bubble_posteriors_vcf = UpdateHeader.output_bcf
        Array[File] glimpse2_bubble_posteriors_vcf_idx = UpdateHeader.output_bcf_index
        Array[File] glimpse2_popped_posteriors_vcf = ConcatPopAndMarginalizeCollisions.concatenated_bcf
        Array[File] glimpse2_popped_posteriors_vcf_idx = ConcatPopAndMarginalizeCollisions.concatenated_bcf_idx
    }
}

struct RuntimeAttr {
    Float? mem_gb
    Int? cpu_cores
    Int? disk_gb
    Int? boot_disk_gb
    Boolean? use_ssd
    Int? preemptible_tries
    Int? max_retries
    String? docker
}

struct MachineTier {
    Int mem_gb                  # memory of the machine type, in GiB
    String machine_type         # GCP predefined machine type, e.g. "c3d-highmem-4"
}

struct ChunkedPanelChromosome {
    Array[String] input_regions
    Array[String] output_regions
    Array[String] panel_split_chunk_bins
    Array[Int]? phase_base_mem
}

struct PopAndMarginalizePanelResourcesChromosome {
    String panel_bubble_split_sites_only_vcf
    String panel_bubble_split_sites_only_vcf_idx
    String panel_popped_sites_only_vcf_gz
    String panel_popped_sites_only_vcf_gz_tbi
    Array[String]? pop_regions              # non-overlapping, if not provided then GLIMPSE2 chunks will be used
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

# checkpoint implementation borrowed from https://github.com/broadinstitute/palantir-workflows/blob/main/GlimpseImputationPipeline/Glimpse2Imputation.wdl
task GLIMPSE2Phase {
    input {
        File input_vcf_or_bcf
        File input_vcf_or_bcf_idx
        File panel_split_chunk_bin
        String input_region
        String output_region
        File genetic_map
        String output_basename
        Int seed = 15052011
        Int threads = 4
        String machine_type
        # return codes Cromwell treats as success; if this includes an OOM code, check success_marker before using outputs
        Array[Int] allowed_return_codes = [0]
        # checkpoint_for_retry from an earlier attempt of the same shard that ran out of memory; must be a valid checkpoint
        File? checkpoint_from_previous_attempt
        String? extra_phase_args

        String docker

        RuntimeAttr? runtime_attr_override
    }

    parameter_meta {
        input_vcf_or_bcf: {
            localization_optional: true
        }
        input_vcf_or_bcf_idx: {
            localization_optional: true
        }
    }

    Int disk_size_gb = 2*ceil(size(input_vcf_or_bcf, "GiB") + size(panel_split_chunk_bin, "GiB") + size(genetic_map, "GiB") + size(checkpoint_from_previous_attempt, "GiB") + 30)

    command <<<
        set -euo pipefail

        # fetch the access token before turning on command tracing, so that it is not written to the task log
        export GCS_OAUTH_TOKEN=$(/google-cloud-sdk/bin/gcloud auth application-default print-access-token)
        set -x

        cmd="/bin/GLIMPSE2_phase \
                --input-gl ~{input_vcf_or_bcf} \
                -R ~{panel_split_chunk_bin} \
                ~{extra_phase_args} \
                --output ~{output_basename}.bcf \
                --threads ~{threads} \
                --seed ~{seed} \
                --checkpoint-file-out checkpoint.bin"

        # Resume from this call's own checkpoint if Cromwell restored one (e.g. after a preemption); otherwise from
        # the checkpoint handed over by a previous attempt that ran out of memory, if there is one.
        if [ -s "checkpoint.bin" ]; then
            cmd="$cmd --checkpoint-file-in checkpoint.bin"
        else
            cmd="$cmd ~{"--checkpoint-file-in " + checkpoint_from_previous_attempt}"
        fi

        # Check for read error which corresponds exactly to end of cram/bam block.
        # This currently triggers a warning message from htslib, but doesn't return any error.
        # We need to make sure that stderr is maintained since Cromwell looks for oom strings
        # in stderr
        glimpse_rc=0
        eval "$cmd" 2> >(tee glimpse_stderr.log >&2) || glimpse_rc=$?

        if [ "$glimpse_rc" -ne 0 ]; then
            # Expose the latest checkpoint so that a retry on a larger machine can resume from it (see allowed_return_codes).
            if [ -s "checkpoint.bin" ]; then
                ln checkpoint.bin checkpoint_for_retry.bin || cp checkpoint.bin checkpoint_for_retry.bin
            fi
            exit "$glimpse_rc"
        fi

        if grep -q "EOF marker is absent" glimpse_stderr.log; then
            echo "An input file appears to be truncated. This may be either a truly truncated file which needs to be fixed, or a networking error which can just be retried."
            exit 1
        fi

        bcftools index -f ~{output_basename}.bcf

        # written last: its presence tells the workflow that this attempt completed (see allowed_return_codes)
        touch success_marker.txt
    >>>

    output {
        # optional because an attempt that ends with a tolerated OOM return code produces no (complete) outputs
        File? phased_bcf = "~{output_basename}.bcf"
        File? phased_bcf_idx = "~{output_basename}.bcf.csi"
        File? success_marker = "success_marker.txt"
        # only present when GLIMPSE exited non-zero after writing a checkpoint
        File? checkpoint_for_retry = "checkpoint_for_retry.bin"
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          threads,
        disk_gb:            disk_size_gb,
        use_ssd:            true,
        preemptible_tries:  30,
        # retries after a failure that is not a preemption
        max_retries:        3,
        docker:             docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + if select_first([runtime_attr.use_ssd, default_attr.use_ssd]) then " SSD" else " HDD"
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
        checkpointFile:         "checkpoint.bin"
        noAddress: true
        # machine_type sets both memory and vCPUs; on GCP it takes precedence over cpu, which is kept for other backends
        predefinedMachineType: machine_type
        continueOnReturnCode: allowed_return_codes
    }
}

task GLIMPSE2Ligate {
    input {
        Array[File] phased_vcfs_or_bcfs
        Array[File] phased_vcf_or_bcf_idxs
        String output_basename
        Int cpu = 2

        String docker

        RuntimeAttr? runtime_attr_override
    }

    Int disk_size_gb = ceil(2.1*size(phased_vcfs_or_bcfs, "GB")) + 10

    command <<<
        set -euxo pipefail

        /bin/GLIMPSE2_ligate --input ~{write_lines(phased_vcfs_or_bcfs)} --output ~{output_basename}.bcf --threads ~{cpu}

        # the index generated by ligate appears to be corrupt for both bcf and vcf.gz output (possibly due to https://github.com/samtools/htslib/issues/1740), so we regenerate with bcftools
        bcftools index -f ~{output_basename}.bcf
    >>>

    output {
        File ligated_bcf = "~{output_basename}.bcf"
        File ligated_bcf_idx = "~{output_basename}.bcf.csi"
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          cpu,
        mem_gb:             18,
        disk_gb:            disk_size_gb,
        use_ssd:            true,
        preemptible_tries:  0,
        max_retries:        1,
        docker:             docker
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + if select_first([runtime_attr.use_ssd, default_attr.use_ssd]) then " SSD" else " HDD"
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
        noAddress: true
    }
}

task PopAndMarginalizeCollisions {
    input {
        # all VCFs should be split to biallelic
        File posteriors_vcf_or_bcf
        File posteriors_vcf_or_bcf_idx
        File panel_bubble_split_sites_only_vcf          # source of bubble IDs
        File panel_bubble_split_sites_only_vcf_idx
        File panel_popped_sites_only_vcf_gz             # source of constituent IDs and RAF; panel popping script currently requires vcf.gz, so we also use that here
        File panel_popped_sites_only_vcf_gz_tbi

        String region
        String output_basename

        RuntimeAttr? runtime_attr_override
    }

    Int disk_gb = ceil(3*size(posteriors_vcf_or_bcf, "GB")) + ceil(size([panel_bubble_split_sites_only_vcf, panel_popped_sites_only_vcf_gz], "GB")) + 10

    command <<<
        set -euxo pipefail

        # this now only works for pop-glimpse2-joint-opt.rs;
        # the sort may also be extraneous, but we keep it in to guard against getting out of sync with the popped panel
        bcftools view -r ~{region} --regions-overlap 0 ~{panel_bubble_split_sites_only_vcf} -Oz -o panel.bubble.split.sites.shard.vcf.gz
        bcftools view -r ~{region} --regions-overlap 0 ~{posteriors_vcf_or_bcf} | \
            /usr/local/bin/pop-glimpse2 ~{panel_popped_sites_only_vcf_gz} panel.bubble.split.sites.shard.vcf.gz | \
            bcftools sort --max-mem=2G -W -Ob -o ~{output_basename}.bcf
    >>>

    output {
        File popped_bcf = "~{output_basename}.bcf"
        File popped_bcf_idx = "~{output_basename}.bcf.csi"
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          2,
        mem_gb:             10,
        disk_gb:            disk_gb,
        use_ssd:            true,
        preemptible_tries:  2,
        max_retries:        1,
        docker:             "us.gcr.io/broad-gotc-prod/sv-imputation-rust-tools:1.1.0-243ccdd-1790181847"
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + if select_first([runtime_attr.use_ssd, default_attr.use_ssd]) then " SSD" else " HDD"
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
        noAddress: true
    }
}

task UpdateHeader {
    input {
        File source_header_vcf_or_bcf
        File to_be_reheadered_bcf
        File ref_dict
        String output_basename
        String? pipeline_header_line

        Int mem_gb = 2
        Int cpu = 1
        Int disk_size_gb = ceil(2.1 * size(to_be_reheadered_bcf, "GiB")) + 10
        Int max_retries = 1
        String docker
    }

    parameter_meta {
        source_header_vcf_or_bcf : {
            localization_optional : true
        }
    }

    command <<<
        set -euo pipefail

        # fetch the access token before turning on command tracing, so that it is not written to the task log
        export GCS_OAUTH_TOKEN=$(/google-cloud-sdk/bin/gcloud auth application-default print-access-token)
        set -x

        # Set correct reference dictionary

        # take input VCF header and add GLIMPSE INFO and FORMAT lines (GLIMPSE header only contains a single chromosome and breaks bcftools concat --naive)
        bcftools view --no-version -h ~{source_header_vcf_or_bcf} | grep '^##' > input.header.txt
        bcftools view --no-version -h ~{to_be_reheadered_bcf} | grep -E '^##INFO|^##FORMAT|^##NMAIN|^##FPLOIDY' > glimpse2.header.txt
        bcftools view --no-version -h ~{to_be_reheadered_bcf} | grep '^#CHROM' > glimpse2.columns.txt
        cat input.header.txt glimpse2.header.txt glimpse2.columns.txt > header.vcf

        # Add pipeline_header_line if provided
        if [ -n "~{default="" pipeline_header_line}" ]; then
            TOTAL_LINES=$(wc -l < "header.vcf")
            REMOVED_COMMENT_CHARACTER_HEADER_LINE=$(echo "~{pipeline_header_line}" | sed 's/^#*//')
            sed -i "${TOTAL_LINES}i\##${REMOVED_COMMENT_CHARACTER_HEADER_LINE}" header.vcf
        fi

        java -jar /picard.jar UpdateVcfSequenceDictionary -I header.vcf --SD ~{ref_dict} -O updated_header.vcf

        bcftools reheader -h updated_header.vcf ~{to_be_reheadered_bcf} -o ~{output_basename}.bcf
        bcftools index ~{output_basename}.bcf
    >>>

    runtime {
        docker: docker
        disks: "local-disk " + disk_size_gb + " SSD"
        memory: mem_gb + " GiB"
        cpu: cpu
        maxRetries: max_retries
        preemptible: 3
        noAddress: true
    }

    output {
        File output_bcf = "~{output_basename}.bcf"
        File output_bcf_index = "~{output_basename}.bcf.csi"
    }
}
