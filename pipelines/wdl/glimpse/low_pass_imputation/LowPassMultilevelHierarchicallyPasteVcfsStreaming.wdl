version 1.0

# NOTE: We assume we are merging squared-off VCFs (enforced by checking that the number of records in each VCF is identical when localizing shards with bcftools view)

workflow MultilevelHierarchicallyMergeVcfs {
    # This was forked from version 1.0.6 of ../sv_imputation/MultilevelHierarchicallyPasteVcfsStreaming.wdl.
    # It may be treated as independent code, but consider applying changes in both places when appropriate.

    # if this changes, update the multilevel_merge_pipeline_version value in Glimpse2LowPassImputation.wdl
    String pipeline_version = "1.0.1"

    input {
        Array[String]? vcfs_or_bcfs_array
        Array[String]? vcf_or_bcf_idxs_array
        File? vcfs_or_bcfs_fofn
        File? vcf_or_bcf_idxs_fofn
        Array[String] regions   # bcftools regions, e.g. ["chr1,chr2,chr3", "chr4,chr5,chr6", ...]
        Array[Int] batch_sizes  # Parameterizable hierarchical levels, e.g., [100, 50]
        Array[Boolean] do_localization # Whether to localize at each corresponding level
        Array[Int] timeouts_min  # Timeouts in minutes per level. Set to 0 to disable. e.g., [720, 720]
        String output_basename

        String extra_merge_args = "--info RAF --format GT,DS,GP"

        String extra_concat_args = "--naive"
    }

    Array[String] vcfs_in = if defined(vcfs_or_bcfs_array) then select_first([vcfs_or_bcfs_array]) else read_lines(select_first([vcfs_or_bcfs_fofn]))
    Array[String] vcf_idxs_in = if defined(vcf_or_bcf_idxs_array) then select_first([vcf_or_bcf_idxs_array]) else read_lines(select_first([vcf_or_bcf_idxs_fofn]))

    call CreateBatches as L0_Batches {
        input:
            vcfs_or_bcfs = vcfs_in,
            vcf_or_bcf_idxs = vcf_idxs_in,
            batch_size = batch_sizes[0]
    }

    # Scatter by region FIRST to isolate chunks and reduce combinatorial explosion
    scatter (j in range(length(regions))) {
        String region = regions[j]
        String region_prefix = output_basename + ".region-" + j

        # ==========================================
        # LEVEL 0
        # ==========================================
        scatter (i in range(length(L0_Batches.vcf_or_bcf_batch_fofns))) {
            call MergeVcfs as L0_Merge {
                input:
                    vcfs_or_bcfs_localize = if do_localization[0] then read_lines(L0_Batches.vcf_or_bcf_batch_fofns[i]) else [],
                    vcf_or_bcf_idxs_localize = if do_localization[0] then read_lines(L0_Batches.vcf_or_bcf_idx_batch_fofns[i]) else [],
                    vcfs_or_bcfs_stream = if !do_localization[0] then read_lines(L0_Batches.vcf_or_bcf_batch_fofns[i]) else [],
                    vcf_or_bcf_idxs_stream = if !do_localization[0] then read_lines(L0_Batches.vcf_or_bcf_idx_batch_fofns[i]) else [],
                    timeout_min = timeouts_min[0],
                    region = region,
                    output_basename = region_prefix + ".L0-" + i,
                    extra_args = "-r " + region + " " + extra_merge_args
            }
        }

        Array[File] l0_bcfs = L0_Merge.merged_bcf
        Array[File] l0_idxs = L0_Merge.merged_bcf_idx

        # ==========================================
        # LEVEL 1
        # ==========================================
        if (length(batch_sizes) > 1) {
            call CreateBatches as L1_Batches {
                input:
                    vcfs_or_bcfs = l0_bcfs,
                    vcf_or_bcf_idxs = l0_idxs,
                    batch_size = batch_sizes[1]
            }

            scatter (i in range(length(L1_Batches.vcf_or_bcf_batch_fofns))) {
                call MergeVcfs as L1_Merge {
                    input:
                        vcfs_or_bcfs_localize = if do_localization[1] then read_lines(L1_Batches.vcf_or_bcf_batch_fofns[i]) else [],
                        vcf_or_bcf_idxs_localize = if do_localization[1] then read_lines(L1_Batches.vcf_or_bcf_idx_batch_fofns[i]) else [],
                        vcfs_or_bcfs_stream = if !do_localization[1] then read_lines(L1_Batches.vcf_or_bcf_batch_fofns[i]) else [],
                        vcf_or_bcf_idxs_stream = if !do_localization[1] then read_lines(L1_Batches.vcf_or_bcf_idx_batch_fofns[i]) else [],
                        timeout_min = timeouts_min[1],
                        region = region,
                        output_basename = region_prefix + ".L1-" + i,
                        extra_args = "-r " + region + " " + extra_merge_args
                }
            }
        }

        Array[File] l1_bcfs = select_first([L1_Merge.merged_bcf, l0_bcfs])
        Array[File] l1_idxs = select_first([L1_Merge.merged_bcf_idx, l0_idxs])

        # ==========================================
        # LEVEL 2
        # ==========================================
        if (length(batch_sizes) > 2) {
            call CreateBatches as L2_Batches {
                input:
                    vcfs_or_bcfs = l1_bcfs,
                    vcf_or_bcf_idxs = l1_idxs,
                    batch_size = batch_sizes[2]
            }

            scatter (i in range(length(L2_Batches.vcf_or_bcf_batch_fofns))) {
                call MergeVcfs as L2_Merge {
                    input:
                        vcfs_or_bcfs_localize = if do_localization[2] then read_lines(L2_Batches.vcf_or_bcf_batch_fofns[i]) else [],
                        vcf_or_bcf_idxs_localize = if do_localization[2] then read_lines(L2_Batches.vcf_or_bcf_idx_batch_fofns[i]) else [],
                        vcfs_or_bcfs_stream = if !do_localization[2] then read_lines(L2_Batches.vcf_or_bcf_batch_fofns[i]) else [],
                        vcf_or_bcf_idxs_stream = if !do_localization[2] then read_lines(L2_Batches.vcf_or_bcf_idx_batch_fofns[i]) else [],
                        timeout_min = timeouts_min[2],
                        region = region,
                        output_basename = region_prefix + ".L2-" + i,
                        extra_args = "-r " + region + " " + extra_merge_args
                }
            }
        }

        Array[File] l2_bcfs = select_first([L2_Merge.merged_bcf, l1_bcfs])
        Array[File] l2_idxs = select_first([L2_Merge.merged_bcf_idx, l1_idxs])

        # ==========================================
        # FINAL REGION COLLAPSE
        # ==========================================
        # Safety Net: Defaults to localizing workspace intermediate files, no timeout applied (0).
        if (length(l2_bcfs) > 1) {
            call MergeVcfs as FinalRegionMerge {
                input:
                    vcfs_or_bcfs_localize = l2_bcfs,
                    vcf_or_bcf_idxs_localize = l2_idxs,
                    timeout_min = 0,
                    region = region,
                    output_basename = region_prefix + ".final",
                    extra_args = "-r " + region + " " + extra_merge_args
            }
        }

        # Select exactly 1 file for this region to pass to the final concat step
        File final_region_bcf = select_first([FinalRegionMerge.merged_bcf, l2_bcfs[0]])
        File final_region_idx = select_first([FinalRegionMerge.merged_bcf_idx, l2_idxs[0]])
    }

    # concatenate all regions together
    call ConcatBcfs {
        input:
            bcfs = final_region_bcf,
            bcf_idxs = final_region_idx,
            output_basename = output_basename,
            extra_args = extra_concat_args
    }

    output {
        File merged_bcf = ConcatBcfs.concatenated_bcf
        File merged_bcf_idx = ConcatBcfs.concatenated_bcf_idx
    }
}

struct RuntimeAttr {
    Float? mem_gb
    Int? cpu_cores
    Int? disk_gb
    Int? boot_disk_gb
    String? disk_type
    Int? preemptible_tries
    Int? max_retries
    String? docker
}

task CreateBatches {
    input {
        Array[String] vcfs_or_bcfs
        Array[String] vcf_or_bcf_idxs
        Int batch_size

        RuntimeAttr? runtime_attr_override
    }

    command <<<
        set -euxo pipefail

        # Split with -a 4 guarantees strict alphanumeric ordering up to 456,976 batches
        cat ~{write_lines(vcfs_or_bcfs)} | split -a 4 -l ~{batch_size} - vcf_batch_
        cat ~{write_lines(vcf_or_bcf_idxs)} | split -a 4 -l ~{batch_size} - vcf_idx_batch_
    >>>

    output {
        Array[File] vcf_or_bcf_batch_fofns = glob("vcf_batch_*")
        Array[File] vcf_or_bcf_idx_batch_fofns = glob("vcf_idx_batch_*")
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          1,
        mem_gb:             2,
        disk_gb:            10,
        disk_type:          "HDD",
        preemptible_tries:  2,
        max_retries:        1,
        docker:             "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + " " + select_first([runtime_attr.disk_type, default_attr.disk_type])
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
        noAddress: true
    }
}

task MergeVcfs {
    input {
        Array[File] vcfs_or_bcfs_localize = []
        Array[File] vcf_or_bcf_idxs_localize = []
        Array[String] vcfs_or_bcfs_stream = []
        Array[String] vcf_or_bcf_idxs_stream = []

        Int timeout_min
        String? region
        String output_basename
        String? extra_args
        Int cpu = 2

        RuntimeAttr? runtime_attr_override
    }

    # Dynamically sizes disk if localizing, defaults to 50GB if streaming
    Int disk_gb = if length(vcfs_or_bcfs_localize) > 0 then ceil(2.1*size(vcfs_or_bcfs_localize, "GiB")) + 10 else ceil(1.1*size(vcfs_or_bcfs_stream, "GiB")) + 10

    command <<<
        set -euxo pipefail

        if [ ~{length(vcfs_or_bcfs_localize)} -gt 0 ]; then
            echo "Localizing files natively via Cromwell..."
            cat ~{write_lines(vcfs_or_bcfs_localize)} > merge_list.txt
        else
            echo "Slice-and-downloading regions via bcftools view..."
            set +x
            export GCS_OAUTH_TOKEN=$(gcloud auth application-default print-access-token)
            set -x

            mkdir -p localized_subsets

            # Stitch the VCF and IDX strings together using htslib's explicit index syntax
            paste \
                ~{write_lines(vcfs_or_bcfs_stream)} \
                ~{write_lines(vcf_or_bcf_idxs_stream)} \
                | awk '{print $1"##idx##"$2}' > remote_list.txt

            # Prepend the line number (NR) using awk, separated by a pipe, and pass to xargs
            awk '{print NR"|"$0}' remote_list.txt | xargs -P ~{cpu} -I {} bash -c '
                set -euxo pipefail

                # Split the line number and the URL
                IFS="|" read -r LINE_NUM URL <<< "{}"

                # Extract the base filename, ignoring the index syntax
                BASENAME=$(basename "${URL%%##idx##*}")
                OUT_BCF="localized_subsets/${LINE_NUM}_${BASENAME}"

                # Setup timeout prefix if timeout_min > 0
                TIMEOUT_CMD=""
                if [ ~{timeout_min} -gt 0 ]; then
                    TIMEOUT_CMD="timeout ~{timeout_min}m"
                fi

                # Retry loop to catch transient network hangs
                MAX_RETRIES=3
                for i in $(seq 1 $MAX_RETRIES); do
                    echo "Attempt $i for ${BASENAME}..."

                    # Wrap in timeout and use --write-index to generate the .csi simultaneously
                    if ${TIMEOUT_CMD} bcftools view \
                        ~{if defined(region) then "--regions-overlap 0 -r " + region else ""} \
                        --write-index \
                        "${URL}" -Ob -o "${OUT_BCF}"; then

                        exit 0
                    else
                        echo "WARNING: Download failed or timed out for ${URL}. Retrying in 5 seconds..." >&2
                        sleep 5
                    fi
                done

                echo "FATAL: Failed to download ${URL} after $MAX_RETRIES attempts." >&2
                exit 1
            '

            # Build the merge list matching the exact 1-based line number (NR) prefix we just created
            awk -F '##idx##' '{
                n = split($1, a, "/");
                print "localized_subsets/" NR "_" a[n]
            }' remote_list.txt > merge_list.txt

            # ==========================================
            # FAST RECORD COUNT ASSERTION
            # ==========================================
            echo "Verifying record counts via .csi indices..."
            EXPECTED_RECORDS=""

            while IFS= read -r file; do
                # Dynamically extract record counts from either a CSI or a Tabix index mapping safely
                if [[ "$file" == *.vcf.gz ]]; then
                    RECORDS=$(bcftools index -n "$file" 2>/dev/null || tabix -l "$file" | wc -l)
                else
                    RECORDS=$(bcftools index -n "$file")
                fi

                if [ -z "$EXPECTED_RECORDS" ]; then
                    EXPECTED_RECORDS=$RECORDS
                    echo "Baseline established: Expecting exactly $EXPECTED_RECORDS records per file."
                elif [ "$RECORDS" != "$EXPECTED_RECORDS" ]; then
                    echo "FATAL: Record count mismatch! $file has $RECORDS records, expected $EXPECTED_RECORDS." >&2
                    exit 1
                fi
            done < merge_list.txt

            echo "SUCCESS: All localized subsets perfectly match at $EXPECTED_RECORDS records."
        fi

        # ==========================================
        # EXECUTE CUSTOM MERGE
        # ==========================================
        # Execute the compiled tool, pasting positional inputs straight from our list
        /usr/local/bin/paste-vcfs \
            --threads ~{cpu} \
            ~{extra_args} \
            -o ~{output_basename}.bcf \
            $(cat merge_list.txt)

        bcftools index ~{output_basename}.bcf
    >>>

    output {
        File merged_bcf = "~{output_basename}.bcf"
        File merged_bcf_idx = "~{output_basename}.bcf.csi"
    }

    #########################
    RuntimeAttr default_attr = object {
        cpu_cores:          cpu,
        mem_gb:             4,
        disk_gb:            disk_gb,
        disk_type:          "SSD",
        preemptible_tries:  3,
        max_retries:        1,
        docker:             "us.gcr.io/broad-gotc-prod/sv-imputation-rust-tools:1.1.0-243ccdd-1790181847"
    }
    RuntimeAttr runtime_attr = select_first([runtime_attr_override, default_attr])
    runtime {
        cpu:                    select_first([runtime_attr.cpu_cores,         default_attr.cpu_cores])
        memory:                 select_first([runtime_attr.mem_gb,            default_attr.mem_gb]) + " GiB"
        disks: "local-disk " +  select_first([runtime_attr.disk_gb,           default_attr.disk_gb]) + " " + select_first([runtime_attr.disk_type, default_attr.disk_type])
        preemptible:            select_first([runtime_attr.preemptible_tries, default_attr.preemptible_tries])
        maxRetries:             select_first([runtime_attr.max_retries,       default_attr.max_retries])
        docker:                 select_first([runtime_attr.docker,            default_attr.docker])
        noAddress: true
    }
}

task ConcatBcfs {
    input{
        Array[File] bcfs
        Array[File] bcf_idxs
        String output_basename
        String? extra_args

        Int preemptible = 3
    }

    Int disk_gb = ceil(2.1 * size(bcfs, "GiB")) + 10

    command <<<
        set -euox pipefail

        bcftools concat \
            -f ~{write_lines(bcfs)} \
            ~{extra_args} \
            -Ob -o ~{output_basename}.bcf
        bcftools index ~{output_basename}.bcf
    >>>

    output {
        File concatenated_bcf = "~{output_basename}.bcf"
        File concatenated_bcf_idx = "~{output_basename}.bcf.csi"
    }

    runtime {
        cpu: 1
        memory: "4 GiB"
        disks: "local-disk " + disk_gb + " SSD"
        preemptible: preemptible
        maxRetries: 1
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        noAddress: true
    }
}
