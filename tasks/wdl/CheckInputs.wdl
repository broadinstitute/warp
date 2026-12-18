version 1.0

task checkInputArrays {
  input {
    Boolean paired_end
    Array[String] input_ids
    Array[String]? input_names
    Array[String] fastq1_input_files
    Array[String] fastq2_input_files
  }

  Int len_input_ids = length(input_ids)
  Int len_fastq1_input_files = length(fastq1_input_files)
  Int len_fastq2_input_files = length(fastq2_input_files)
  Int len_input_names = if defined(input_names) then length(select_first([input_names])) else 0
  Int disk = 10

  meta {
    description: "checks input arrays to ensure that all arrays are the same length"
  }

  command {
    set -e

    if [[ ~{len_input_ids} != ~{len_fastq1_input_files} ]]
      then
      echo "ERROR: Different number of arguments for input_id and fastq1 files"
      exit 1;
    fi

    if [[ ~{len_input_names} != 0 && ~{len_input_ids} != ~{len_input_names} ]]
        then
        echo "ERROR: Different number of arguments for input_name and input_id"
        exit 1;
    fi

    if  ~{paired_end} && [[ ~{len_fastq2_input_files} != ~{len_input_ids} ]]
      then
      echo "ERROR: Different number of arguments for sample names and fastq1 files"
      exit 1;
    fi
    exit 0;
  }

  runtime {
    docker: "bashell/alpine-bash@sha256:965a718a07c700a5204c77e391961edee37477634ce2f9cf652a8e4c2db858ff"
    cpu: 1
    memory: "1 GiB"
    disks: "local-disk ~{disk} HDD"
    disk: disk + " GB" # TES
  }

}


task checkOptimusInput {
  input {
    File r1_fastq
    String counting_mode
    Boolean force_no_check
    String star_strand_mode
    Int disk = ceil(size(r1_fastq, "GiB")) + 50
    Int machine_mem_mb = 1000
    Int cpu = 1
    Int tenx_chemistry_version
    String? tenx_chemistry_subversion
    String whitelist_v2
    String whitelist_v3
    String whitelist_v4
    String whitelist_v4_TRU
    Boolean ignore_r1_read_length
    String alpine_docker_path
  }

  meta {
    description: "checks optimus input values and fails the pipeline immediately"
  }

  command <<<
    set -e

    ## Set pass to true
    pass="true"
    
    ## Need to gunzip the r1_fastq
    zcat ~{r1_fastq} | head -n2 > r1.fastq
    FASTQ=r1.fastq
    echo 'this is the fastq:' $FASTQ
    R1=$(awk 'NR==2' $FASTQ)
    COUNT=$(echo ${#R1})
    echo 'this is the read:' $R1
    echo 'this is the UMI/barcode count:' $COUNT

    ## Perform checks
    if [[ ! ("~{counting_mode}" == "sc_rna" || "~{counting_mode}" == "sn_rna") ]]
    then
      pass="false"
      echo "ERROR: Invalid value \"~{counting_mode}\" for input \"counting_mode\""
    fi

    if [[ ! ("~{star_strand_mode}" == "Forward" || "~{star_strand_mode}" == "Reverse" || "~{star_strand_mode}" == "Unstranded") ]]
    then
      pass="false"
      echo "ERROR: Invalid value \"~{star_strand_mode}\" for input \"star_strand_mode\". Should be Forward, Reverse, or Unstranded."
    fi

    # Check for chemistry version to produce read structure and whitelist.
    # This runs before the force_no_check exit because the task outputs read
    # whitelist.txt and read_struct.txt, so both files must exist either way.
    if [[ ~{tenx_chemistry_version} == 2 ]]
      then
      WHITELIST="~{whitelist_v2}"
      echo "WHITELIST:" $WHITELIST
      echo $WHITELIST > whitelist.txt
      echo 16C10M > read_struct.txt
    elif [[ ~{tenx_chemistry_version} == 3 ]]
      then
      WHITELIST="~{whitelist_v3}"
      echo "WHITELIST:" $WHITELIST
      echo $WHITELIST > whitelist.txt
      echo 16C12M > read_struct.txt
    elif [[ ~{tenx_chemistry_version} == 4 ]]
      then
      # v4 subversion selects the whitelist:
      #   "v4"                   -> Cell Ranger v8.0/v8.0.1 whitelist
      #   "v4_TRU" / unspecified -> Cell Ranger v9.0+ whitelist (documented default)
      # Any other value is invalid and fails fast rather than silently defaulting.
      if [[ "~{tenx_chemistry_subversion}" == "v4" ]]
      then
        WHITELIST="~{whitelist_v4}"
      elif [[ "~{tenx_chemistry_subversion}" == "v4_TRU" || "~{tenx_chemistry_subversion}" == "" ]]
      then
        WHITELIST="~{whitelist_v4_TRU}"
      else
        pass="false"
        echo "ERROR: Invalid value \"~{tenx_chemistry_subversion}\" for input \"tenx_chemistry_subversion\". Must be \"v4\" or \"v4_TRU\" (or leave unspecified to default to v4_TRU)."
      fi
      echo "WHITELIST:" $WHITELIST
      echo $WHITELIST > whitelist.txt
      echo 16C12M > read_struct.txt
    else
      pass="false"
      echo "ERROR: Chemistry version must be 2, 3, or 4"
    fi

    if [[ -z "${WHITELIST:-}" ]]
    then
      echo "ERROR: No whitelist selected for the requested chemistry inputs"
      exit 1
    fi

    if [[ ~{force_no_check} == "true" ]]
    then
       echo "force_no_check is set: Ignoring input checks"
       exit 0;
    fi

    # Read 1 length check. There is no else branch: a failure from an earlier
    # check must stand, so this block can only set pass to false.
    if [[ ~{tenx_chemistry_version} == 2 && $COUNT != 26 && ~{ignore_r1_read_length} == "false" ]]
      then
      pass="false"
      echo "Read1 FASTQ does not match v2 chemistry; to override set ignore_r1_read_length to true"
    elif [[ ~{tenx_chemistry_version} == 3 && $COUNT != 28 && ~{ignore_r1_read_length} == "false" ]]
      then
      pass="false"
      echo "Read1 FASTQ does not match v3 chemistry; to override set ignore_r1_read_length to true"
    elif [[ ~{tenx_chemistry_version} == 4 && $COUNT != 28 && ~{ignore_r1_read_length} == "false" ]]
      then
      pass="false"
      echo "Read1 FASTQ does not match v4 chemistry; to override set ignore_r1_read_length to true"
    fi


    ## fail if any tests failed, ignore if force_no_check is set
    if [[ $pass == "true" ]]
    then
      exit 0;
    else
      exit 1;
    fi

    exit 0;
  >>>

  output {
    String whitelist_out = read_string("whitelist.txt")
    String read_struct_out = read_string("read_struct.txt")
  }
  runtime {
    docker: alpine_docker_path
    cpu: cpu
    memory: "~{machine_mem_mb} MiB"
    disks: "local-disk ~{disk} HDD"
    disk: disk + " GB" # TES
  } 
}
