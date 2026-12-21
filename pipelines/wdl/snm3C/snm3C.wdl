version 1.0
import "../../../tasks/wdl/Utilities.wdl" as utils


workflow snm3C {

    input {
        Array[File] fastq_input_read1
        Array[File] fastq_input_read2
        File random_primer_indexes
        String plate_id
        String cloud_provider
        # mapping inputs
        File tarred_index_files
        File genome_fa
        File chromosome_sizes
        # Reference .cz of every cytosine position in genome_fa. Supplied as an
        # input; the pipeline never builds one. Like tarred_index_files it has
        # to correspond to genome_fa: mc_cov mode takes coordinates from it, and
        # a mismatch decodes to the wrong positions silently. See the snM3C
        # docs for reference_cz.
        File reference_cz

        String r1_adapter = "AGATCGGAAGAGCACACGTCTGAAC"
        String r2_adapter = "AGATCGGAAGAGCGTCGTGTAGGGA"
        Int r1_left_cut = 10
        Int r1_right_cut = 10
        Int r2_left_cut = 10
        Int r2_right_cut = 10
        Int min_read_length = 30
        Int num_upstr_bases = 0
        Int num_downstr_bases = 2
        Int batch_number = 6
    }
    #docker images
    String m3c_yap_hisat_docker = "m3c-yap-hisat:2.7.0-2.2.1-1796843255@sha256:b3661c5b7a6d765f50829e06573f56f5debf9c331cb1bdaee0eec6802301f952"
    # WARP no longer runs snm3C on Azure. The ACR prefix is gone and images are
    # pinned as <tag>@sha256:<digest>, which is a GCR manifest address and would
    # not resolve in another registry. cloud_provider is kept as an input so that
    # existing configurations still submit, but only "gcp" is accepted.
    String gcr_docker_prefix = "us.gcr.io/broad-gotc-prod/"
    String docker_prefix = gcr_docker_prefix
    String cromwell_root_dir = "/mnt/disks/cromwell_root"

    if (cloud_provider != "gcp") {
        call utils.ErrorWithMessage as ErrorMessageIncorrectInput {
        input:
            message = "cloud_provider must be supplied with 'gcp'. snm3C no longer runs on Azure."
        }
    }

    # Where consumers can fetch the reference; written into every .cz header and
    # into cz_reference_metadata. Derived from reference_cz rather than declared
    # separately so it cannot name a file other than the one actually read. A
    # workflow-level File still holds the submitted URI; only a task's File is
    # rewritten to a localized path.
    String reference_cz_uri = reference_cz

    # A non-URI value would record a location nobody else can fetch from, and
    # would also mean the coercion above yielded a localized path. This does not
    # make the value shell-safe: ".+" matches a command substitution, and the
    # task does not depend on this call, so it runs regardless.
    if (sub(reference_cz_uri, "^[a-zA-Z0-9+.-]+://.+$", "") != "") {
        call utils.ErrorWithMessage as ErrorMessageInvalidReferenceUri {
        input:
            message = "reference_cz must be supplied as a URI of the form <scheme>://<path>, e.g. gs://bucket/hg38_allc.cz, because its location is recorded in every .cz output."
        }
    }

    # version of the pipeline
    String pipeline_version = "5.0.0"

    call ReferenceMetadata {
        input:
            reference_cz = reference_cz,
            reference_cz_uri = reference_cz_uri,
            genome_fa = genome_fa,
            plate_id = plate_id,
            pipeline_version = pipeline_version,
            num_upstr_bases = num_upstr_bases,
            num_downstr_bases = num_downstr_bases,
            docker = docker_prefix + m3c_yap_hisat_docker
    }

    call Demultiplexing {
        input:
            fastq_input_read1 = fastq_input_read1,
            fastq_input_read2 = fastq_input_read2,
            random_primer_indexes = random_primer_indexes,
            plate_id = plate_id,
            batch_number = batch_number,
            docker = docker_prefix + m3c_yap_hisat_docker,
    }

    scatter(tar in Demultiplexing.tarred_demultiplexed_fastqs) {
        call Hisat_paired_end as Hisat_paired_end {
          input:
                tarred_demultiplexed_fastqs = tar,
                tarred_index_files = tarred_index_files,
                genome_fa = genome_fa,
                chromosome_sizes = chromosome_sizes,
                min_read_length = min_read_length,
                r1_adapter = r1_adapter,
                r2_adapter = r2_adapter,
                r1_left_cut = r1_left_cut,
                r1_right_cut = r1_right_cut,
                r2_left_cut = r2_left_cut,
                r2_right_cut = r2_right_cut,
                plate_id = plate_id,
                docker = docker_prefix + m3c_yap_hisat_docker,
                cromwell_root_dir = cromwell_root_dir,
                cloud_provider = cloud_provider,
        }

        call Hisat_single_end as Hisat_single_end {
            input:
                split_fq_tar = Hisat_paired_end.split_fq_tar,
                tarred_index_files = tarred_index_files,
                genome_fa = genome_fa,
                plate_id = plate_id,
                docker = docker_prefix + m3c_yap_hisat_docker,
                cromwell_root_dir = cromwell_root_dir,
                cloud_provider = cloud_provider
        }
        call Merge_sort_analyze as Merge_sort_analyze {
            input:
               paired_end_unique_tar = Hisat_paired_end.unique_bam_tar,
               read_overlap_tar = Hisat_single_end.remove_overlaps_output_bam_tar,
               genome_fa = genome_fa,
               chromosome_sizes = chromosome_sizes,
               reference_cz = reference_cz,
               reference_cz_uri = reference_cz_uri,
               num_upstr_bases = num_upstr_bases,
               num_downstr_bases = num_downstr_bases,
               plate_id = plate_id,
               batch_id = basename(tar, ".cutadapt_output_files.tar.gz"),
               docker = docker_prefix + m3c_yap_hisat_docker,
               cromwell_root_dir = cromwell_root_dir,
               cloud_provider = cloud_provider
        }
    }

    call Summary_PerCellOutput {
       input:
            name_sorted_bams = Merge_sort_analyze.name_sorted_bam,
            cz = Merge_sort_analyze.cz,
            all_reads_3C_contacts = Merge_sort_analyze.all_reads_3C_contacts,
            plate_id = plate_id,
            docker = docker_prefix + m3c_yap_hisat_docker
    }

    call Summary {
        input:
            trimmed_stats = Hisat_paired_end.trim_stats_tar,
            hisat3n_stats = Hisat_paired_end.hisat3n_paired_end_stats_tar,
            r1_hisat3n_stats = Hisat_single_end.hisat3n_dna_split_reads_summary_R1_tar,
            r2_hisat3n_stats = Hisat_single_end.hisat3n_dna_split_reads_summary_R2_tar,
            dedup_stats = Merge_sort_analyze.dedup_stats_tar,
            chromatin_contact_stats = Merge_sort_analyze.chromatin_contact_stats,
            cz_counts = Merge_sort_analyze.cz_count,
            plate_id = plate_id,
            docker = docker_prefix + m3c_yap_hisat_docker,
            cromwell_root_dir = cromwell_root_dir,
            cloud_provider = cloud_provider
    }

    meta {
        allowNestedInputs: true
    }

    output {
        File MappingSummary = Summary.mapping_summary
        Array[File] reference_version = Hisat_paired_end.reference_version
        Array[File] name_sorted_bam_array = Summary_PerCellOutput.name_sorted_bam_array
        Array[File] all_reads_3C_contacts_array = Summary_PerCellOutput.all_reads_3C_contacts_array
        Array[File] cz_array = Summary_PerCellOutput.cz_array
        Array[File] cz_count_tar_array = Merge_sort_analyze.cz_count
        File cz_reference_metadata = ReferenceMetadata.metadata
    }
}

task Demultiplexing {
  input {
    Array[File] fastq_input_read1
    Array[File] fastq_input_read2
    File random_primer_indexes
    String plate_id
    Int batch_number
    Int min_threshold = 100
    Int max_threshold = 6000000
    String docker

    Int disk_size = 1000
    Int mem_size = 10
    Int preemptible_tries = 2
    Int cpu = 8
  }

  command <<<
    set -euo pipefail
    WORKING_DIR=`pwd`

    # Cat files for each r1, r2
    cat ~{sep=' ' fastq_input_read1} > $WORKING_DIR/r1.fastq.gz
    cat ~{sep=' ' fastq_input_read2} > $WORKING_DIR/r2.fastq.gz

    # Run cutadapt
    /opt/conda/bin/cutadapt -Z -e 0.01 --no-indels -j 8 \
    -g file:~{random_primer_indexes} \
    -o ~{plate_id}-{name}-R1.fq.gz \
    -p ~{plate_id}-{name}-R2.fq.gz \
    $WORKING_DIR/r1.fastq.gz \
    $WORKING_DIR/r2.fastq.gz \
    > $WORKING_DIR/~{plate_id}.stats.txt

    # Remove the fastq files that end in unknown-R1.fq.gz and unknown-R2.fq.gz
    rm $WORKING_DIR/*-unknown-R{1,2}.fq.gz

    python3 <<CODE
    import re
    import os

    # Parsing stats.txt file
    working_dir = os.getcwd()
    stats_file_path = os.path.join(working_dir, '~{plate_id}.stats.txt')
    adapter_counts = {}
    with open(stats_file_path, 'r') as file:
        content = file.read()

    adapter_matches = re.findall(r'=== First read: Adapter (\w+) ===\n\nSequence: .+; Type: .+; Length: \d+; Trimmed: (\d+) times', content)
    for adapter_match in adapter_matches:
        adapter_name = adapter_match[0]
        trimmed_count = int(adapter_match[1])
        adapter_counts[adapter_name] = trimmed_count

    # Removing fastq files with trimmed reads greater than 10000000 or less than 100
    for filename in os.listdir(working_dir):
        if filename.endswith('.fq.gz'):
            file_path = os.path.join(working_dir, filename)
            adapter_name = re.search(r'([A-Za-z]\d+)-R', filename).group(1)
            if adapter_name:
                if adapter_name in adapter_counts:
                    if adapter_counts[adapter_name] < ~{min_threshold} or adapter_counts[adapter_name] > ~{max_threshold}:
                        print("Removing ", file_path, " with count equal to ", adapter_counts[adapter_name])
                        os.remove(file_path)
    CODE
    
    # Check if the number of *R1.fq.gz files is 0
    if [[ $(ls | grep "\-R1.fq.gz" | wc -l) -eq 0 ]]; then
        echo "Error: No files found. All fastq files were removed. Exiting."
        exit 1
    fi

    # Batch the fastq files into folders of batch_number size
    R1_files=($(ls $WORKING_DIR | grep "\-R1.fq.gz"))
    R2_files=($(ls $WORKING_DIR | grep "\-R2.fq.gz"))
    batch_number=~{batch_number}
    total_files=${#R1_files[@]}
    echo "Total files: $total_files"

    if [[ $total_files -lt $batch_number ]]; then
        echo "Warning: Number of files is less than the batch number. Updating batch number to $total_files."
        batch_number=$total_files
    fi

    for i in $(seq 1 "${batch_number}"); do  # Use seq for reliable brace expansion
        mkdir -p "batch${i}"  # Combine batch and i, use -p to create parent dirs
    done

    # Counter for the folder index and create emptycells file
    folder_index=1

    # Distribute the FASTQ files and create TAR files
    for file in "${R1_files[@]}"; do
        sample_id=$(basename "$file" "-R1.fq.gz")
        r2_file="${sample_id}-R2.fq.gz"
         
        mv $WORKING_DIR/$file batch$((folder_index))/$file
        mv $WORKING_DIR/$r2_file batch$((folder_index))/$r2_file
        # Increment the counter
        folder_index=$(( (folder_index % $batch_number) + 1 ))
    done

    # Tar up files per batch
    echo "TAR files"
    for i in $(seq 1 "${batch_number}"); do
        tar -cf - $WORKING_DIR/batch${i}/*.fq.gz | pigz > ~{plate_id}.${i}.cutadapt_output_files.tar.gz
    done
  >>>
  
  runtime {
    docker: docker
    disks: "local-disk ${disk_size} SSD"
    cpu: cpu
    memory: "${mem_size} GiB"
    preemptible: preemptible_tries
  }

  output {
    Array[File] tarred_demultiplexed_fastqs = glob("*.tar.gz")
    File stats = "~{plate_id}.stats.txt"
    }
}

task Hisat_paired_end {
    input {
        File tarred_demultiplexed_fastqs
        File tarred_index_files
        File genome_fa
        File chromosome_sizes
        String plate_id
        String docker
        String cromwell_root_dir
        String cloud_provider

        String r1_adapter
        String r2_adapter
        Int r1_left_cut
        Int r1_right_cut
        Int r2_left_cut
        Int r2_right_cut
        Int min_read_length
        Int disk_size = 1000
        Int cpu = 48
        Int mem_size = 64
        Int preemptible_tries = 2
        String cpu_platform =  "Intel Ice Lake"
    }

    command <<<
        set -euo pipefail
        set -x
        lscpu
        WORKING_DIR=`pwd`

        # check genomic reference version and print to output txt file
        STRING=~{genome_fa}
        BASE=$(basename $STRING .fa)

        echo "The reference is $BASE" > ~{plate_id}.reference_version.txt

        # untar the index files for hisat task
        start=$(date +%s)
        echo "Untarring tarred_index_files"
        pigz -dc ~{tarred_index_files} | tar -xf -
        rm ~{tarred_index_files}
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to untar tarred_index_files: $elapsed seconds"

        # get the basename of the genome_fa file
        cp ~{genome_fa} .
        genome_fa_basename=$(basename ~{genome_fa} .fa)

        start=$(date +%s)
        echo "samtools faidx $genome_fa_basename.fa"
        samtools faidx $genome_fa_basename.fa
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to samtools faidx: $elapsed seconds"

        min_read_length=~{min_read_length}

        # untar the demultiplexed fastqs for sort and trim task
        start=$(date +%s)
        echo "Untar demultiplexed fastqs"
        pigz -dc ~{tarred_demultiplexed_fastqs} | tar -xf -
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to untar: $elapsed seconds"

        if [ ~{cloud_provider} = "gcp" ]; then
            batch_dir="~{cromwell_root_dir}~{cromwell_root_dir}/batch*/"
        else
            batch_dir="~{cromwell_root_dir}/*/*/*/*/*~{cromwell_root_dir}/*/*/*/*/batch*/"
        fi

        task() {
          local file=$1
          sample_id=$(basename "$file" "-R1.fq.gz")
          echo $sample_id

          r2_file="${sample_id}-R2.fq.gz"
          r1_file="${sample_id}-R1.fq.gz"
          cp $batch_dir/"$r1_file" .
          cp $batch_dir/"$r2_file" .

          # sort
          start=$(date +%s)
          echo "Run sort r1"
          zcat "$r1_file" | paste - - - - | sort -k1,1 -t " " | tr "\t" "\n" > "${sample_id}-R1_sorted.fq"
          end=$(date +%s)
          elapsed=$((end - start))
          echo "Elapsed time to run sort r1: $elapsed seconds"

          # sort
          start=$(date +%s)
          echo "Run sort r2"
          zcat "$r2_file" | paste - - - - | sort -k1,1 -t " " | tr "\t" "\n" > "${sample_id}-R2_sorted.fq"
          end=$(date +%s)
          elapsed=$((end - start))
          echo "Elapsed time to run sort r2: $elapsed seconds"

          # trim using cutadapt
          start=$(date +%s)
          echo "Run cutadapt"
          /opt/conda/bin/cutadapt \
          -a R1Adapter=~{r1_adapter} \
          -A R2Adapter=~{r2_adapter} \
          --report=minimal -O 6 -q 20 \
          -u ~{r1_left_cut} \
          -u -~{r1_right_cut} \
          -U ~{r2_left_cut} \
          -U -~{r2_right_cut} \
          -Z \
          -m ${min_read_length}:${min_read_length} \
          --pair-filter 'both' \
          -o ${sample_id}-R1_trimmed.fq.gz \
          -p ${sample_id}-R2_trimmed.fq.gz \
          ${sample_id}-R1_sorted.fq ${sample_id}-R2_sorted.fq \
          > ${sample_id}.trimmed.stats.txt
          end=$(date +%s)
          elapsed=$((end - start))
          echo "Elapsed time to run cutadapt: $elapsed seconds"

          # hisat run
          start=$(date +%s)
          echo "Run hisat"
          if [ ~{cloud_provider} = "gcp" ]; then
            hisat_index_file_dir="~{cromwell_root_dir}/$genome_fa_basename"
          else
            hisat_index_file_dir="$WORKING_DIR/$genome_fa_basename"
          fi

          hisat-3n $hisat_index_file_dir \
          -q \
          -1 ${sample_id}-R1_trimmed.fq.gz \
          -2 ${sample_id}-R2_trimmed.fq.gz \
          --directional-mapping-reverse --base-change C,T \
          --no-repeat-index \
          --no-spliced-alignment \
          --no-temp-splicesite \
          -t \
          --new-summary \
          --summary-file ${sample_id}.hisat3n_dna_summary.txt \
          --threads 8 | samtools view -b -q 0 -o "${sample_id}.hisat3n_dna.unsort.bam"
          end=$(date +%s)
          elapsed=$((end - start))
          echo "Elapsed time to run hisat: $elapsed seconds"

          # call separate_unique_and_multi_align_reads
          start=$(date +%s)
          echo "Run separate_unique_and_multi_align_reads"
          python3 -c 'from cemba_data.hisat3n import separate_unique_and_multi_align_reads;separate_unique_and_multi_align_reads(in_bam_path="'"$sample_id"'.hisat3n_dna.unsort.bam", out_unique_path="'"$sample_id"'.hisat3n_dna.unique_aligned.bam", out_multi_path="'"$sample_id"'.hisat3n_dna.multi_aligned.bam", out_unmappable_path="'"$sample_id"'.hisat3n_dna.unmapped.fastq", unmappable_format="fastq", mapq_cutoff=10, qlen_cutoff='"$min_read_length"')'
          end=$(date +%s)
          elapsed=$((end - start))
          echo "Elapsed time to run separate_unique_and_multi_align_reads: $elapsed seconds"

          # call split_hisat3n_unmapped_reads
          start=$(date +%s)
          echo "Run split_hisat3n_unmapped_reads"
          python3 -c 'from cemba_data.hisat3n import *;split_hisat3n_unmapped_reads(fastq_path="'"$sample_id"'.hisat3n_dna.unmapped.fastq",output_prefix="'"$sample_id"'.hisat3n_dna.split_reads",min_length='"$min_read_length"')'
          end=$(date +%s)
          elapsed=$((end - start))
          echo "Elapsed time to run split_hisat3n_unmapped_reads: $elapsed seconds"

          rm ${sample_id}-R1.fq.gz ${sample_id}-R2.fq.gz
          rm ${sample_id}-R1_sorted.fq ${sample_id}-R2_sorted.fq
          rm ${sample_id}-R1_trimmed.fq.gz ${sample_id}-R2_trimmed.fq.gz
          rm ${sample_id}.hisat3n_dna.unsort.bam ${sample_id}.hisat3n_dna.multi_aligned.bam
          rm ${sample_id}.hisat3n_dna.unmapped.fastq
       }


      R1_files=($(ls $batch_dir | grep "\-R1.fq.gz"))
      R2_files=($(ls $batch_dir | grep "\-R2.fq.gz"))

      # run 6 instances of task in parallel
      for file in "${R1_files[@]}"; do
        (
          echo "starting task $file.."
          task "$file"
          sleep $(( (RANDOM % 3) + 1))
        ) &
        # allow to execute up to 6 jobs in parallel
        if [[ $(jobs -r -p | wc -l) -ge 6 ]]; then
          wait -n
        fi
      done

      wait
      echo "Tasks all done."
      du -h *

      ####################################
      ## make sure that the number of output bams equals the length of R1_files
      # Count the number of *.hisat3n_dna.unique_aligned.bam files
      bam_count=$(find . -maxdepth 1 -type f -name '*.hisat3n_dna.unique_aligned.bam' | wc -l)
      fastq_counts=$(find . -maxdepth 1 -type f -name '*.split_reads*.fastq' | wc -l)

      # Get the length of the array ${R1_files[@]}
      array_length=${#R1_files[@]}

      # Check if the count of *.hisat3n_dna.unique_aligned.bam files matches the length of the array ${R1_files[@]}
      if [ "$bam_count" -ne "$array_length" ]; then
         echo "Error: Number of BAM files does not match the length of the array."
         exit 1
      fi

      # Check if the count of FASTQ files matches the length of the array ${R1_files[@]}
      if [ "$fastq_counts" -ne  "$((2 * array_length))" ]; then
         echo "Error: Number of FASTQ files: $fastq_count does not match the 2 * length of the array: ${#R1_files[@]}."
         exit 1
      fi

      echo "Number of BAM and FASTQ files matches the length of the array."
      ####################################

      # tar up stats
      echo "Tar up stats"
      start=$(date +%s)
      tar -cf - *.trimmed.stats.txt | pigz > ~{plate_id}.trimmed_stats_files.tar.gz
      tar -cf - *.hisat3n_dna_summary.txt | pigz > ~{plate_id}.hisat3n_paired_end_stats_files.tar.gz
      end=$(date +%s)
      elapsed=$((end - start))
      echo "Elapsed time to run tar stats $elapsed seconds"

      # tar up the uniqe bams
      echo "Tar up unique bams"
      start=$(date +%s)
      tar -cf - *.hisat3n_dna.unique_aligned.bam | pigz > ~{plate_id}.hisat3n_paired_end_unique_bam_files.tar.gz
      end=$(date +%s)
      elapsed=$((end - start))
      echo "Elapsed time to run tar unique bams $elapsed seconds"

      # tar up the split fastq files
      echo "Tar up fastqs"
      start=$(date +%s)
      tar -cf - *.split_reads*.fastq | pigz > ~{plate_id}.hisat3n_paired_end_split_fastq_files.tar.gz
      end=$(date +%s)
      elapsed=$((end - start))
      echo "Elapsed time to run tar fastqs $elapsed seconds"

    >>>

    runtime {
        docker: docker
        disks: "local-disk ${disk_size} SSD"
        cpu: cpu
        memory: "${mem_size} GiB"
        cpuPlatform: cpu_platform
        preemptible: preemptible_tries
    }

    output {
        File trim_stats_tar = "~{plate_id}.trimmed_stats_files.tar.gz"
        File hisat3n_paired_end_stats_tar = "~{plate_id}.hisat3n_paired_end_stats_files.tar.gz"
        File unique_bam_tar = "~{plate_id}.hisat3n_paired_end_unique_bam_files.tar.gz"
        File split_fq_tar = "~{plate_id}.hisat3n_paired_end_split_fastq_files.tar.gz"
        File reference_version = "~{plate_id}.reference_version.txt"
    }
}

task Hisat_single_end {
    input {
        File split_fq_tar
        File genome_fa
        File tarred_index_files
        String plate_id
        String docker
        String cromwell_root_dir
        String cloud_provider

        Int disk_size = 1000
        Int mem_size = 64
        Int cpu = 32
        Int preemptible_tries = 2
        String cpu_platform =  "Intel Ice Lake"
    }

    command <<<
        set -euo pipefail
        set -x
        lscpu
        WORKING_DIR=`pwd`

        # untar the tarred index files
        echo "Untar tarred_index_files"
        start=$(date +%s)
        pigz -dc ~{tarred_index_files} | tar -xf -
        rm ~{tarred_index_files}
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to untar tarred_index_files: $elapsed seconds"

        cp ~{genome_fa} .

        #get the basename of the genome_fa file
        echo "samtools faidx"
        start=$(date +%s)
        genome_fa_basename=$(basename ~{genome_fa} .fa)
        samtools faidx $genome_fa_basename.fa
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to samtools faidx: $elapsed seconds"

        # untar the unmapped fastq files
        echo "Untar split_fq_tar"
        start=$(date +%s)
        pigz -dc ~{split_fq_tar} | tar -xf -
        rm ~{split_fq_tar}
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to untar split_fq_tar: $elapsed seconds"

        # make directories
        mkdir -p ~{cromwell_root_dir}/merged_sort_bams
        mkdir -p ~{cromwell_root_dir}/read_overlap

        # define lists of r1 and r2 fq files
        R1_files=($(ls | grep "\.hisat3n_dna.split_reads.R1.fastq"))
        R2_files=($(ls | grep "\.hisat3n_dna.split_reads.R2.fastq"))

        task() {
          BASE=$(basename "$file" ".hisat3n_dna.split_reads.R1.fastq")
          echo $BASE
          echo "Running hisat on sample_id_R1" $BASE

          echo "Hisat 3n R1"
          start=$(date +%s)

          if [ ~{cloud_provider} = "gcp" ]; then
            hisat_index_file_dir="~{cromwell_root_dir}/$genome_fa_basename"
          else
            hisat_index_file_dir="$WORKING_DIR/$genome_fa_basename"
          fi


          # hisat on R1 single end
          hisat-3n $hisat_index_file_dir \
          -q \
          -U ${BASE}.hisat3n_dna.split_reads.R1.fastq \
          -S ${BASE}.hisat3n_dna.split_reads.R1.sam --directional-mapping-reverse --base-change C,T \
          --no-repeat-index \
          --no-spliced-alignment \
          --no-temp-splicesite \
          -t \
          --new-summary \
          --summary-file ${BASE}.hisat3n_dna_split_reads_summary.R1.txt \
          --threads 8

         end=$(date +%s)
         elapsed=$((end - start))
         echo "Elapsed time to run $elapsed seconds"
         echo "Finish running hisat on sample_id_R1" $BASE

         echo "Hisat 3n R2"
         start=$(date +%s)
         echo "Running hisat on sample_id_R2" $BASE

         # hisat on R2 single end
         hisat-3n $hisat_index_file_dir \
         -q \
         -U ${BASE}.hisat3n_dna.split_reads.R2.fastq \
         -S ${BASE}.hisat3n_dna.split_reads.R2.sam --directional-mapping --base-change C,T \
         --no-repeat-index \
         --no-spliced-alignment \
         --no-temp-splicesite \
         -t --new-summary \
         --summary-file ${BASE}.hisat3n_dna_split_reads_summary.R2.txt \
         --threads 8

         end=$(date +%s)
         elapsed=$((end - start))
         echo "Elapsed time to run $elapsed seconds"
         echo "Finish running hisat on sample_id_R2" $BASE

         # samtools merge
         echo "samtools merge R1 and R2"
         start=$(date +%s)
         samtools merge -o ${BASE}.name_merged.sam ${BASE}.hisat3n_dna.split_reads.R1.sam ${BASE}.hisat3n_dna.split_reads.R2.sam -@8
         end=$(date +%s)
         elapsed=$((end - start))
         echo "Elapsed time to run samtools merge $elapsed seconds"

         # samtools sort
         echo "samtools sort R1 and R2"
         start=$(date +%s)
         samtools sort -n -@8 -m1g ${BASE}.name_merged.sam -o ${BASE}.name_sorted.bam
         end=$(date +%s)
         elapsed=$((end - start))
         echo "Elapsed time to run samtools sort $elapsed seconds"

         # samtools filter bam
         echo "samtools -q 10"
         start=$(date +%s)
         samtools view -q 10 ${BASE}.name_sorted.bam -o ${BASE}.name_sorted.filtered.bam
         end=$(date +%s)
         elapsed=$((end - start))
         echo "Elapsed time to run samtools -q 10 $elapsed seconds"

         if [ ~{cloud_provider} = "gcp" ]; then
            bam_path_prefix="~{cromwell_root_dir}"
         else
            bam_path_prefix=$WORKING_DIR
         fi

         # remove_overlap_read_parts
         echo "call remove_overlap_read_parts"
         start=$(date +%s)
         python3 -c 'from cemba_data.hisat3n import *;import os;remove_overlap_read_parts(in_bam_path="'"$BASE"'.name_sorted.filtered.bam",out_bam_path="'"$BASE"'.hisat3n_dna.split_reads.read_overlap.bam")'
         end=$(date +%s)
         elapsed=$((end - start))
         echo "Elapsed time to run remove overlap $elapsed seconds"

         # remove files
         rm ${BASE}.hisat3n_dna.split_reads.R1.fastq ${BASE}.hisat3n_dna.split_reads.R2.fastq
         rm ${BASE}.hisat3n_dna.split_reads.R1.sam ${BASE}.hisat3n_dna.split_reads.R2.sam
         rm ${BASE}.name_merged.sam
         rm ${BASE}.name_sorted.bam
         rm ${BASE}.name_sorted.filtered.bam
        }

        # run 4 instances in parallel each with 8 threads
        for file in "${R1_files[@]}"; do
          (
            echo "starting task $file.."
            task "$file"
            sleep $(( (RANDOM % 3) + 1))
          ) &
          if [[ $(jobs -r -p | wc -l) -ge 4 ]]; then
            wait -n
          fi
        done

        wait
        echo "All done running tasks."
        du -h *

        ####################################
        ## make sure that the number of output bams equals the length of R1_files
        # Count the number of bam files
        bam_count=$(find . -maxdepth 1 -type f -name '*read_overlap.bam' | wc -l)

        # Get the length of the array ${R1_files[@]}
        array_length=${#R1_files[@]}

        # Check if the count of bams matches the length of the array ${R1_files[@]}
        if [ "$bam_count" -ne "$array_length" ]; then
           echo "Error: Number of BAM files does not match the length of the array."
           exit 1
        fi
        echo "Number of BAM files matches the length of the array."
        ####################################

        echo "Tar up summary text files"
        start=$(date +%s)
        # tar up the r1 and r2 stats files -p to set number of threads
        tar -cf - *.hisat3n_dna_split_reads_summary.R1.txt | pigz > ~{plate_id}.hisat3n_dna_split_reads_summary.R1.tar.gz
        tar -cf - *.hisat3n_dna_split_reads_summary.R2.txt | pigz > ~{plate_id}.hisat3n_dna_split_reads_summary.R2.tar.gz
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to run tar summary text files $elapsed seconds"

        # tar up read overlap files
        echo "Tar up read_overlap bams"
        start=$(date +%s)
        tar -cf - *read_overlap.bam | pigz > ~{plate_id}.remove_overlap_read_parts.tar.gz
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to tar read_overlap bams $elapsed seconds"
    >>>

    runtime {
        docker: docker
        disks: "local-disk ${disk_size} SSD"
        cpu: cpu
        memory: "${mem_size} GiB"
        cpuPlatform: cpu_platform
        preemptible: preemptible_tries
    }

    output {
         File hisat3n_dna_split_reads_summary_R1_tar = "~{plate_id}.hisat3n_dna_split_reads_summary.R1.tar.gz"
         File hisat3n_dna_split_reads_summary_R2_tar = "~{plate_id}.hisat3n_dna_split_reads_summary.R2.tar.gz"
         File remove_overlaps_output_bam_tar = "~{plate_id}.remove_overlap_read_parts.tar.gz"

    }
}

task Merge_sort_analyze {
    input {
        String plate_id
        # <plate_id>.<batch>, from the name of this shard's demultiplexed tar.
        # Every other output of this task is named for the plate alone and so
        # carries the same name on every shard, which is harmless while they stay
        # in their own execution directories. cz_count is a workflow output, so
        # it is also copied into one flat destination, where identically named
        # shards overwrite each other and all but one batch's counts are lost.
        String batch_id
        File paired_end_unique_tar
        File read_overlap_tar
        String docker
        String cromwell_root_dir
        String cloud_provider

        #input for bam_to_cz
        File genome_fa
        String genome_base = basename(genome_fa)
        # Contigs the pileup and count tables are restricted to; must be the
        # list reference_cz was built from. Passed to bam_to_cz as chroms, the
        # way allcools bam-to-allc took --chrom_size_path.
        File chromosome_sizes
        File reference_cz
        # Recorded in the header of every .cz written below.
        String reference_cz_uri
        Int num_upstr_bases
        Int num_downstr_bases

        String cpu_platform = "Intel Ice Lake"
        Int disk_size = 1000
        Int mem_size = 40
        Int cpu = 16
        Int preemptible_tries = 2
    }

    command <<<
      set -euo pipefail
      set -x
      lscpu

      WORKING_DIR=`pwd`

      # Cromwell substitutes WDL placeholders into this script as text before
      # bash runs (do not write one literally in a comment -- it is still
      # parsed), so a URI reaching bash as part of a command is subject to
      # expansion: an
      # object name holding $(...) or backticks would be executed and the
      # recorded location would be the result rather than the path, and object
      # names may legally contain both. A quoted heredoc delimiter stops bash
      # expanding the body; it does not stop WDL interpolation, which has
      # already happened. The body must stay unindented -- leading whitespace
      # would become part of the value.
cat <<'REFERENCE_URI' > "$WORKING_DIR/reference_cz_uri.txt"
~{reference_cz_uri}
REFERENCE_URI

      # unzip tars
      echo "Untar paired_end_unique_tar"
      start=$(date +%s)
      pigz -dc ~{paired_end_unique_tar} | tar -xf -
      rm ~{paired_end_unique_tar}
      end=$(date +%s)
      elapsed=$((end - start))
      echo "Elapsed time to untar paired_end_unique_tar: $elapsed seconds"

      echo "Untar read_overlap_tar"
      start=$(date +%s)
      pigz -dc ~{read_overlap_tar} | tar -xf -
      rm ~{read_overlap_tar}
      end=$(date +%s)
      elapsed=$((end - start))
      echo "Elapsed time to untar read_overlap_tar: $elapsed seconds"

      # reference and index
      start=$(date +%s)
      echo "Reference and index fasta"
      mkdir reference
      cp ~{genome_fa} reference
      ls reference
      samtools faidx reference/*.fa
      end=$(date +%s)
      elapsed=$((end - start))
      echo "Elapsed time to index fasta $elapsed seconds"

      # define lists of r1 and r2 fq files
      UNIQUE_BAMS=($(ls | grep "\.hisat3n_dna.unique_aligned.bam"))
      SPLIT_BAMS=($(ls | grep "\.hisat3n_dna.split_reads.read_overlap.bam"))

      # make directories
      mkdir ~{cromwell_root_dir}/output_bams
      mkdir ~{cromwell_root_dir}/temp

      task() {
        local file=$1
        sample_id=$(basename "$file" ".hisat3n_dna.unique_aligned.bam")
        echo $sample_id

        start=$(date +%s)
        echo "Merge all unique_aligned and read_overlap"
        samtools merge -f "${sample_id}.hisat3n_dna.all_reads.bam" "${sample_id}.hisat3n_dna.unique_aligned.bam" "${sample_id}.hisat3n_dna.split_reads.read_overlap.bam" -@4
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to run merge $elapsed seconds"

        start=$(date +%s)
        echo "Sort all reads by name"
        samtools sort -n -@4 -m1g -o "${sample_id}.hisat3n_dna.all_reads.name_sort.bam" "${sample_id}.hisat3n_dna.all_reads.bam"
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to run sort by name $elapsed seconds"

        start=$(date +%s)
        echo "Sort all reads by position"
        samtools sort -O BAM -@4 -m1g -o "${sample_id}.hisat3n_dna.all_reads.pos_sort.bam" "${sample_id}.hisat3n_dna.all_reads.name_sort.bam"
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to run sort by pos $elapsed seconds"

        start=$(date +%s)
        echo "Call Picard remove duplicates"
        name=${sample_id}.hisat3n_dna.all_reads.deduped
        picard MarkDuplicates I=${sample_id}.hisat3n_dna.all_reads.pos_sort.bam O=~{cromwell_root_dir}/output_bams/${name}.bam \
        M=~{cromwell_root_dir}/output_bams/${name}.matrix.txt \
        REMOVE_DUPLICATES=true TMP_DIR=~{cromwell_root_dir}/temp
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to run picard $elapsed seconds"

        start=$(date +%s)
        echo "Call samtools index"
        samtools index ~{cromwell_root_dir}/output_bams/${name}.bam
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to samtools index $elapsed seconds"

        start=$(date +%s)
        echo "Call chromatin contacts from name sorted bams"
        python3 -c 'from cemba_data.hisat3n import *;import os;import glob;call_chromatin_contacts(bam_path="'"$sample_id"'.hisat3n_dna.all_reads.name_sort.bam",contact_prefix="'"$sample_id"'.hisat3n_dna.all_reads",save_raw=False,save_hic_format=True)'
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to chromatin contacts $elapsed seconds"

        if [ ~{cloud_provider} = "gcp" ]; then
            reference_fasta="~{cromwell_root_dir}/reference/~{genome_base}"
          else
            reference_fasta="$WORKING_DIR/reference/~{genome_base}"
        fi

        # chroms restricts the pileup and the count tables to the contigs in
        # chromosome_sizes; without it they accumulate over every contig in
        # genome_fa, alt and unplaced included. It must not name the chrL
        # spike-in: cytozip piles chrL up for the Lambda* columns of
        # MappingSummary on its own whenever genome_fa holds the contig, and
        # listing it here additionally folds the unmethylated spike-in into the
        # ordinary genomic mc/cov totals. count_fmt is cytozip's own default,
        # passed explicitly because the one-byte mc/cov encoding is deliberate
        # for per-cell data.
        start=$(date +%s)
        echo "Call bam_to_cz from deduped.bams"

        python3 <<CODE

import sys
import cytozip.bam as cz_bam
from cytozip import Reader

# read, not interpolated: the unquoted CODE delimiter means bash expands
# this heredoc before python sees it
with open("$WORKING_DIR/reference_cz_uri.txt") as _f:
    uri = _f.read().strip()
output = "${sample_id}.cz"

_Writer = cz_bam.Writer
cz_bam.Writer = lambda *a, **k: _Writer(*a, **{**k, "message": uri})

cz_bam.bam_to_cz(
    bam_path="~{cromwell_root_dir}/output_bams/${name}.bam",
    genome="$reference_fasta",
    reference="~{reference_cz}",
    output=output,
    mode="mc_cov",
    count_fmt="B",
    chroms="~{chromosome_sizes}",
    num_upstr_bases=~{num_upstr_bases},
    num_downstr_bases=~{num_downstr_bases},
    save_count_df=True,
)

stamped = Reader(output).header["message"]
if stamped != uri:
    sys.exit(
        "cytozip no longer honors the Writer message override: %s records %r, "
        "expected %r" % (output, stamped, uri)
    )
CODE
        end=$(date +%s)
        elapsed=$((end - start))
        echo "Elapsed time to bam_to_cz $elapsed seconds"

        echo "Remove some bams"
        rm ${sample_id}.hisat3n_dna.all_reads.bam
        rm ${sample_id}.hisat3n_dna.all_reads.pos_sort.bam
        rm ~{cromwell_root_dir}/${sample_id}.hisat3n_dna.split_reads.read_overlap.bam
        rm ~{cromwell_root_dir}/${sample_id}.hisat3n_dna.unique_aligned.bam
      }

      # A worker runs under `set -e`, so it exits at the first failing command
      # and never reaches its marker. Counting markers is what catches that: the
      # bare `wait` below always returns 0, so the exit status of any worker it
      # reaps is lost, and the bam and contact counts further down cannot stand
      # in for it -- both of those files are written before bam_to_cz runs, so a
      # cell whose conversion or header check failed still passes them and is
      # simply missing from the .cz archive.
      mkdir worker_done

      # run 4 instances of task in parallel
      for file in "${UNIQUE_BAMS[@]}"; do
        (
          echo "starting task $file.."
          task "$file"
          sleep $(( (RANDOM % 3) + 1))
          touch "worker_done/$(basename "$file")"
        ) &
        # allow to execute up to 4 jobs in parallel
        if [[ $(jobs -r -p | wc -l) -ge 4 ]]; then
          wait -n
        fi
      done

      wait
      echo "Tasks all done."

      done_count=$(find worker_done -maxdepth 1 -type f | wc -l)
      if [ "$done_count" -ne "${#UNIQUE_BAMS[@]}" ]; then
          echo "Error: $(( ${#UNIQUE_BAMS[@]} - done_count )) of ${#UNIQUE_BAMS[@]} cells did not finish; see the log above for the failing cell."
          exit 1
      fi

      du -h *

      ####################################
      ## make sure that the number of output bams equals the length of UNIQUE_BAMS
      # Count the number of *.hisat3n_dna.unique_aligned.bam files
      bam_count=$(find . -maxdepth 1 -type f -name '*.hisat3n_dna.all_reads.name_sort.bam' | wc -l)
      contact_count=$(find . -maxdepth 1 -type f -name '*.hisat3n_dna.all_reads.3C.contact.tsv.gz' | wc -l)

      # Get the length of the array ${UNIQUE_BAMS[@]}
      array_length=${#UNIQUE_BAMS[@]}

      # Check if the count of bams matches the length of the array ${UNIQUE_BAMS[@]}
      if [ "$bam_count" -ne "$array_length" ]; then
          echo "Error: Number of BAM files does not match the length of the array."
          exit 1
      fi
      # Check if the count of tsv files matches the length of the array ${UNIQUE_BAMS[@]}
      if [ "$contact_count" -ne "$array_length" ]; then
          echo "Error: Number of hisat3n_dna.all_reads.3C.contact.tsv.gz files does not match the length of the array."
          exit 1
      fi
      echo "Number of output files matches the length of the array."
      ####################################

      echo "recursively ls'sing cromwell root again"
      ls -lR ~{cromwell_root_dir}

      echo "Tar files."
      tar -cf - ~{cromwell_root_dir}/output_bams/*.matrix.txt | pigz > ~{plate_id}.dedup_unique_bam_and_index_unique_bam_stats.tar.gz
      tar -cf - *.hisat3n_dna.all_reads.name_sort.bam | pigz > ~{plate_id}.hisat3n_dna.all_reads.name_sort.tar.gz

      # tar outputs of call_chromatin_contacts
      tar -cf - *.hisat3n_dna.all_reads.3C.contact.tsv.gz | pigz > ~{plate_id}.hisat3n_dna.all_reads.3C.contact.tar.gz
      tar -cf - *.hisat3n_dna.all_reads.dedup_contacts.tsv.gz | pigz > ~{plate_id}.hisat3n_dna.all_reads.dedup_contacts.tar.gz
      tar -cf - *.hisat3n_dna.all_reads.contact_stats.csv | pigz > ~{plate_id}.chromatin_contact_stats.tar.gz

      # tar outputs of bam_to_cz
      tar -cf - *.cz | pigz > ~{plate_id}.cz.tar.gz
      tar -cf -  *.cz.count.csv | pigz > ~{batch_id}.cz.count.tar.gz
    >>>

    runtime {
        docker: docker
        disks: "local-disk ${disk_size} SSD"
        cpu: cpu
        memory: "${mem_size} GiB"
        cpuPlatform: cpu_platform
        preemptible: preemptible_tries
    }

     output {
        File cz = "~{plate_id}.cz.tar.gz"
        File all_reads_dedup_contacts = "~{plate_id}.hisat3n_dna.all_reads.dedup_contacts.tar.gz"
        File all_reads_3C_contacts = "~{plate_id}.hisat3n_dna.all_reads.3C.contact.tar.gz"
        File name_sorted_bam = "~{plate_id}.hisat3n_dna.all_reads.name_sort.tar.gz"
        File dedup_stats_tar = "~{plate_id}.dedup_unique_bam_and_index_unique_bam_stats.tar.gz"
        File chromatin_contact_stats = "~{plate_id}.chromatin_contact_stats.tar.gz"
        File cz_count = "~{batch_id}.cz.count.tar.gz"
     }
}

task Summary_PerCellOutput {
    input {
        # to generate list of files per file type
        Array[File] name_sorted_bams
        Array[File] cz
        Array[File] all_reads_3C_contacts

        String docker
        String plate_id
        Int disk_size = 1000
        Int mem_size = 30
        Int cpu = 16
    }

    command <<<
        set -euo pipefail
        set -x

        # Set root_dir to current working directory
        root_dir=$(pwd)
        echo "This is the root directory " $root_dir

        extract_and_remove() {
            if [ $# -eq 0 ];
                then
                    echo "No files exist"
                    return
            fi

            for tarred_file in "${@}"; do
                dir_name=`basename "${tarred_file%.tar.gz}"`
                echo $dir_name
                mkdir -p "$root_dir"/"$dir_name"
                pigz -dc "$tarred_file" | tar -xvf - -C "$root_dir"/"$dir_name"
                rm "$tarred_file"
            done
        }

        # output files at a cell level
        echo "Untar files needed at per cell level"
        extract_and_remove ~{sep=' ' name_sorted_bams}
        extract_and_remove ~{sep=' ' cz}
        extract_and_remove ~{sep=' ' all_reads_3C_contacts}

    >>>

    runtime {
        docker: docker
        disks: "local-disk ${disk_size} SSD"
        cpu: cpu
        memory: "${mem_size} GiB"
    }

    output {
        Array[File] name_sorted_bam_array = glob("~{plate_id}.hisat3n_dna.all_reads.name_sort/*")
        Array[File] cz_array = glob("~{plate_id}.cz/*")
        Array[File] all_reads_3C_contacts_array = glob("~{plate_id}.hisat3n_dna.all_reads.3C.contact/*")
    }
}

task Summary {
    input {
        Array[File] trimmed_stats
        Array[File] hisat3n_stats
        Array[File] r1_hisat3n_stats
        Array[File] r2_hisat3n_stats
        Array[File] dedup_stats
        Array[File] chromatin_contact_stats
        Array[File] cz_counts
        String plate_id
        String cromwell_root_dir
        String cloud_provider

        String docker
        Int disk_size = 80
        Int mem_size = 5
        Int preemptible_tries = 3
        Int cpu = 4
    }
    command <<<
        set -euo pipefail

        WORKING_DIR=`pwd`

        if [ ~{cloud_provider} = "gcp" ]; then
            base_directory=~{cromwell_root_dir}
            matrix_files_dir="~{cromwell_root_dir}~{cromwell_root_dir}/output_bams"
        else
            base_directory=$WORKING_DIR
            matrix_files_dir="$WORKING_DIR~{cromwell_root_dir}/output_bams"
        fi

        mkdir $base_directory/fastq
        mkdir $base_directory/bam
        mkdir $base_directory/cz
        mkdir $base_directory/hic

        extract_and_remove() {
            if [ $# -eq 0 ];
                then
                    echo "No files exist"
                    return
            fi
            for tar in "${@}"; do
                tar -xvf "$tar"
                rm "$tar"
            done
        }

        extract_and_remove ~{sep=' ' trimmed_stats}
        extract_and_remove ~{sep=' ' hisat3n_stats}
        extract_and_remove ~{sep=' ' r1_hisat3n_stats}
        extract_and_remove ~{sep=' ' r2_hisat3n_stats}
        extract_and_remove ~{sep=' ' dedup_stats}
        extract_and_remove ~{sep=' ' chromatin_contact_stats}
        extract_and_remove ~{sep=' ' cz_counts}

        mv *.trimmed.stats.txt $base_directory/fastq
        mv *.hisat3n_dna_summary.txt *.hisat3n_dna_split_reads_summary.R1.txt *.hisat3n_dna_split_reads_summary.R2.txt $base_directory/bam
        mv $matrix_files_dir/*.hisat3n_dna.all_reads.deduped.matrix.txt $base_directory/bam
        mv *.hisat3n_dna.all_reads.contact_stats.csv $base_directory/hic
        mv *.cz.count.csv $base_directory/cz

        python3 -c 'from cemba_data.hisat3n import *;snm3c_summary(mc_format="cz")'
        mv MappingSummary.csv.gz ~{plate_id}_MappingSummary.csv.gz

    >>>
    runtime {
        docker: docker
        disks: "local-disk ${disk_size} HDD"
        cpu: cpu
        memory: "${mem_size} GiB"
        preemptible: preemptible_tries
    }
    output {
        File mapping_summary = "~{plate_id}_MappingSummary.csv.gz"
    }
}

# Identifies the reference_cz the .cz outputs cannot be read without: its URI,
# md5, and per-chromosome cytosine counts, which an mc_cov .cz reproduces
# exactly and so can be checked against with `czip summary`. See the snM3C docs.
task ReferenceMetadata {
    input {
        File reference_cz
        # The published reference location.
        String reference_cz_uri
        File genome_fa
        String plate_id
        String pipeline_version
        Int num_upstr_bases
        Int num_downstr_bases
        String docker
    }

    # kept as one expression: a private declaration that references another
    # private declaration is not reliably in scope when Cromwell evaluates the
    # runtime block
    Int disk_size = ceil((size(reference_cz, "GiB") + size(genome_fa, "GiB")) * 2) + 20

    command <<<
        set -euo pipefail

        out="~{plate_id}.cz_reference_metadata.txt"

        # A quoted heredoc delimiter stops bash expanding the body, so a URI
        # holding $(...) or backticks is recorded as written rather than as the
        # result of running it; WDL interpolation has already happened by then.
        # The body must stay unindented. A variable's value is not re-expanded,
        # so ref_uri stays literal from here on.
cat <<'REFERENCE_URI' > reference_cz_uri.txt
~{reference_cz_uri}
REFERENCE_URI
        ref_uri=$(cat reference_cz_uri.txt)
        ref_md5=$(md5sum ~{reference_cz} | cut -d' ' -f1)
        ref_size=$(stat -c %s ~{reference_cz})
        # the cytozip that BUILT the reference, which need not be the one that
        # wrote these outputs; builds from different versions hold identical
        # content in a different byte layout
        ref_builder=$(czip header -I ~{reference_cz} | awk '$1=="version"{print $3}')
        fa_md5=$(md5sum ~{genome_fa} | cut -d' ' -f1)
        cz_ver=$(python3 -c 'import cytozip; print(cytozip.__version__)')


        {
            echo "# snm3C cytozip reference metadata"
            echo "#"
            echo "# These .cz outputs are in cytozip mc_cov mode: they store only mc and"
            echo "# cov. Position, strand and context come from the reference .cz below,"
            echo "# so the outputs cannot be read, or converted back to ALLC, without it."
            echo
            echo "plate_id             ~{plate_id}"
            echo "pipeline_version     ~{pipeline_version}"
            # literal: must match mode= in Merge_sort_analyze's bam_to_cz call
            echo "cz_mode              mc_cov"
            echo "num_upstr_bases      ~{num_upstr_bases}"
            echo "num_downstr_bases    ~{num_downstr_bases}"
            echo "cytozip_version      ${cz_ver}"
            echo
            echo "## reference_cz -- required to read the .cz outputs"
            echo "# published_uri is also written into the header of every output .cz,"
            echo "# readable with \`czip header -I <cell>.cz\`, so a cell file on its own"
            echo "# still names the reference it was encoded against."
            echo "# built_by_cytozip is the reference's own header stamp, which encodes"
            echo "# 0.4.5 as \"0.45\"; read it against cytozip_version with that in mind."
            echo "published_uri        ${ref_uri}"
            echo "reference_md5        ${ref_md5}"
            echo "size_bytes           ${ref_size}"
            echo "built_by_cytozip     ${ref_builder}"
            echo "genome_fa_md5        ${fa_md5}"
            echo
            echo "## Confirming you have the right reference"
            echo "#"
            echo "# reference_md5 above is the identity check: md5sum the file you"
            echo "# fetched and compare. A match settles it."
            echo "#"
            echo "# A mismatch does not on its own mean the content differs -- a reference"
            echo "# rebuilt by a different cytozip version holds the same cytosines in a"
            echo "# different byte layout. For that case compare per-chromosome cytosine"
            echo "# counts, which an mc_cov .cz reproduces exactly:"
            echo "#"
            echo "#     czip summary -I <reference>.cz | awk '{print \$1, \$NF}'"
            echo "#     czip summary -I <any_cell>.cz  | awk '{print \$1, \$NF}'"
            echo "#"
            echo "# That is a structural check, not proof of identity: two references can"
            echo "# carry equal counts at different positions or contexts, and a cell omits"
            echo "# any chromosome it has no covered site on, so compare only the"
            echo "# chromosomes the cell itself reports."
            echo "#"
            echo "# Primary-chromosome counts for the reference above:"
            czip summary -I ~{reference_cz} \
              | awk '$1 ~ /^chr([0-9]+|X|Y|M)$/ {print $1"\t"$NF}' \
              | sort -V \
              | awk '{printf "    %-6s %s\n", $1, $2}'
            echo
            echo "## Converting a .cz output back to ALLC"
            echo "#"
            echo "#     czip to_bgzip -I <cell>.cz -O <cell>.allc.tsv.gz \\"
            echo "#         -r <reference>.cz --cov_col cov --allc_format"
        } > "$out"

        echo "Wrote $out"
        cat "$out"
    >>>

    runtime {
        docker: docker
        disks: "local-disk " + disk_size + " HDD"
        cpu: 1
        memory: "4 GiB"
        preemptible: 2
    }

    output {
        File metadata = "~{plate_id}.cz_reference_metadata.txt"
    }
}
