# Given a split dense Hail MT (post sc4_export_dense_bed_MTs_to_split_dense_MTs.py), export it as a VCF
# per callset/chromosome. This is the first time this pipeline produces a VCF output -- there is no
# equivalent VDS-input script to mirror.
#
# Reads SC4's split-dense-MT json manifest and writes one VCF per BED name. Output granularity is
# per-chromosome by way of the pipeline running per-chromosome end to end (one chromosome's phased VCF in
# at SC1, one chromosome's data throughout) -- this script does not split by contig itself.
#
# STATUS: validated end to end in Terra 2026-11-16 on phased chr21 data. Wrote all three VCFs at
# 602/5/2020 rows, every genotype phased (`|`, never `/`), sample totals exactly 535,662. Open items:
#   - SC4's calculate_info() rebuilds `info` from scratch as {AC, AF, AN, homozygote_count}, dropping
#     GQ/AVSAD. Confirmed from that real export: Hail does NOT emit header lines for metadata fields
#     absent from the data, so the AVSAD/GQ entries declared below are silently skipped -- there is no
#     false-advertising risk. The exported INFO is therefore exactly {AC, AF, AN, homozygote_count}.
#     FIXED 2026-12-02: the metadata below is keyed `homozygote_count` to match what SC1 and SC4
#     actually write, so it now ships as Number=R with a real description rather than the former
#     `##INFO=<ID=homozygote_count,Number=.,Type=Integer,Description="">` (blank description, Number=.,
#     because the metadata had been keyed HC and so never matched). If GQ/AVSAD are ever wanted in the
#     output, make SC4 merge into `info` rather than replace it.
#   - The LowQual/ExcessHet/NO_HQ_GENOTYPES FILTER definitions describe nothing in this data (SC4 drops
#     any row with a non-empty `filters` field, and zero rows were ever dropped). Harmless to keep.
#   - `##reference=` is not emitted by Hail and has no metadata slot -- would need post-processing, and
#     it is not yet established that anything downstream wants it.
#   - Hail emits the full GRCh38 contig list, alt scaffolds included, into a single-chromosome file.
#   - Indexing is deliberately NOT done here. Per guidance, index separately with tabix/bcftools as its
#     own cheap non-Hail task rather than Hail's tabix=True.
#
# Deviation from the sibling scripts worth knowing: this one does not accept --staging_bucket. Every
# sibling parses it and then never references it; rather than carry a vestigial required argument, it is
# omitted here and correspondingly not passed by the WDL.
#
# See all_of_us/phasing/AoU_VCF_v9.py and all_of_us/phasing/remove_phased_samples_X.py
# (build_default_metadata) for the reference conventions this is based on.


import argparse
import hail as hl
from typing import Dict
import json
import subprocess


def hail_init(executor_memory: str, executor_cores: str, driver_memory: str, reference_genome: str) -> None:
    """
    Initialize Hail with specific Spark configuration settings.

    Parameters:
    executor_memory (str): Memory assigned to each Spark executor, e.g., "10g".
    executor_cores (str): Number of cores assigned to each Spark executor, e.g., "4".
    driver_memory (str): Memory assigned to the Spark driver, e.g., "80g".
    reference_genome (str): Reference genome identifier, e.g., "GRCh38".
    """
    spark_conf = {
        "spark.executor.memory": executor_memory,
        "spark.executor.cores": executor_cores,
        "spark.driver.memory": driver_memory
    }
    hl.init(default_reference=reference_genome, idempotent=True, spark_conf=spark_conf,
            quiet=True, skip_logging_configuration=True)


def load_json_to_dict(input_split_dense_mts_json_path: str) -> Dict[str, str]:
    """
    Load SC4's split dense MTs manifest and return it as a dictionary.

    Parameters:
    input_split_dense_mts_json_path (str): gs:// URL of the json file written by SC4.

    Returns:
    Dict[str, str]: A dictionary mapping bed name to split dense MatrixTable path.
    """
    json_file_name_in_vm = "store_split_dense_mts_dict.json"
    subprocess.run(["gsutil", "-m", "cp", input_split_dense_mts_json_path, json_file_name_in_vm])
    with open(json_file_name_in_vm) as file:
        split_dense_mts_dict = json.load(file)
    print("successfully loaded split_dense_mts json as dict.")
    return split_dense_mts_dict


# The three BED names this pipeline is built around. SC2 hardcodes exactly these when it writes its
# manifest, so they are already an invariant of the pipeline -- this constant just makes the assumption
# explicit and checkable rather than implicit and silent.
EXPECTED_BEDS = {"acaf_threshold", "clinvar", "exome"}


def get_bed_names(split_dense_mts_dict: Dict[str, str]) -> list[str]:
    """
    Create a sorted list of BED names from the manifest's keys.

    Every output VCF name is built from these keys, so an unexpected manifest does not fail -- it
    silently redefines the work. A wrong-stage manifest handed to SC4 once propagated all the way here
    and produced a confidently-named but bogus VCF. Hence the guard.

    Parameters:
    split_dense_mts_dict (Dict[str, str]): Manifest dict from load_json_to_dict.

    Returns:
    list[str]: Sorted BED names, e.g. ["acaf_threshold", "clinvar", "exome"].

    Raises:
    ValueError: If the manifest keys are not exactly EXPECTED_BEDS.
    """
    bed_names = [k for k in sorted(list(split_dense_mts_dict.keys()))]
    if set(bed_names) != EXPECTED_BEDS:
        raise ValueError(
            "Manifest keys " + str(bed_names) + " are not the expected BED names " +
            str(sorted(EXPECTED_BEDS)) + ". This almost always means the wrong stage's manifest was "
            "passed: SC7 expects SC4's split-MT manifest, not SC1's or some other stage's.")
    return bed_names


VALID_CONTIGS = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY', 'chrM'}


def require_valid_chromosome(chromosome: str) -> None:
    """
    Reject a malformed chromosome label before any work starts.

    This exists because the chromosome now appears in the delivered filename and these runs are
    submitted by hand, 22 times over. A typo ('chr1 ', 'Chr1', '1') would otherwise ship a
    mislabelled deliverable that looks perfectly valid.

    Parameters:
    chromosome (str): The contig label, e.g. "chr1".

    Raises:
    ValueError: If `chromosome` is not a recognised GRCh38 primary contig.
    """
    if chromosome not in VALID_CONTIGS:
        raise ValueError(
            f"--chromosome must be one of chr1-chr22, chrX, chrY, chrM -- got: {chromosome!r}. "
            f"This value goes into the delivered filename, so a typo ships a mislabelled file."
        )


def create_output_vcfs_dict(version_label: str, chromosome: str, bed_names: list[str],
                            output_gs_url: str) -> Dict[str, str]:
    """
    Build the output VCF path for each BED name.

    Layout set by Liz, 2026-11-18 -- outputs land in the Terra workspace bucket as:
        {bucket}/acaf_threshold_output/v9_phased_acaf_threshold_chr1.vcf.bgz
        {bucket}/exome_output/v9_phased_exome_chr1.vcf.bgz
    i.e. one directory per BED, and the chromosome carried in the filename. Because the chromosome is
    in the path, two chromosomes under the same version_label can no longer collide.

    Note the `.bgz` suffix: hl.export_vcf block-gzips based on the file extension, and tabix/bcftools
    indexing requires BGZF. A plain `.vcf` would be uncompressed, enormous at this sample count, and
    not indexable.

    Parameters:
    version_label (str): Version identifier, e.g. "v9_phased".
    chromosome (str): Contig label, e.g. "chr1".
    bed_names (list of str): BED names, e.g. ["acaf_threshold", "clinvar", "exome"].
    output_gs_url (str): Base gs:// URL -- the Terra workspace bucket.

    Returns:
    Dict[str, str]: A dictionary mapping bed name to output .vcf.bgz path.
    """
    vcfs_dict = dict()
    for bed_name in bed_names:
        vcfs_dict[bed_name] = (f'{output_gs_url}/{bed_name}_output/'
                               f'{version_label}_{bed_name}_{chromosome}.vcf.bgz')
    return vcfs_dict


def require_gs_path(path: str, label: str) -> None:
    """
    Raise if the given path is not a gs:// bucket path. Same rationale as
    sc1_create_basis_mt_from_vcf.py: a VCF export has to be written directly to a bucket.

    Parameters:
    path (str): The path to check.
    label (str): A human-readable label for the path, used in the error message.
    """
    if not path.startswith("gs://"):
        raise ValueError(f"{label} must be a gs:// bucket path -- got: {path}")


def check_output_does_not_exist(path: str, overwrite_existing_outputs: bool) -> None:
    """
    Guard against silently clobbering an existing output. Same convention as
    sc1_create_basis_mt_from_vcf.py.

    Parameters:
    path (str): The gs:// path to check.
    overwrite_existing_outputs (bool): If True, skip the check.

    Raises:
    FileExistsError: If `path` already exists and overwrite_existing_outputs is False.
    """
    if overwrite_existing_outputs:
        return
    if hl.hadoop_exists(path):
        raise FileExistsError(
            f"Output already exists at {path} and overwrite_existing_outputs is False. "
            f"Pick a new output path, or pass overwrite_existing_outputs=True if you really mean to "
            f"replace it."
        )


def check_planned_outputs(output_paths, overwrite_existing_outputs: bool) -> None:
    """
    Check every planned output BEFORE doing any work, so a collision fails in seconds rather than after
    the first (expensive) VCF has already been exported.

    Parameters:
    output_paths (iterable of str): Every gs:// path this run intends to write.
    overwrite_existing_outputs (bool): If True, skip the check.

    Raises:
    FileExistsError: If any path already exists and overwrite_existing_outputs is False.
    """
    paths = list(output_paths)
    for path in paths:
        check_output_does_not_exist(path, overwrite_existing_outputs)
    print(f"Output path check passed for {len(paths)} path(s).")


# Build the gs:// path of the json manifest this stage writes.
# Factored out so main() can fail-fast on it using the exact same expression write_dict_to_json uses --
# duplicating the f-string in two places is how this stage's WDL staging path once drifted from the
# python one, producing "CommandException: No URLs matched" after a fully successful Dataproc job.
def make_vcfs_json_url(output_gs_url: str, version_label: str, task_label: str, chromosome: str,
                       output_vcfs_json_file_name: str) -> str:
    """
    Returns:
    str: gs:// path of this stage's json manifest.
    """
    return (f'{output_gs_url}/{version_label}/{task_label}/'
            f'{version_label}.{task_label}.{chromosome}.{output_vcfs_json_file_name}')


def build_phased_vcf_metadata() -> dict:
    """
    VCF header metadata for the phased small-callset export.

    AC/AF/AN/homozygote_count are recomputed by this pipeline (post BED-filter, post split_multi_hts). GQ and AVSAD
    are carried forward unchanged from the original (pre-phasing) INFO field -- matching the convention
    established in all_of_us/phasing/AoU_VCF_v9.py and all_of_us/phasing/remove_phased_samples_X.py.

    FORMAT only declares GT -- confirmed via a real exported header that this phased VCF carries no other
    FORMAT fields (no AD, no phase-set field) worth declaring. Revisit if that ever changes.

    Returns:
    dict: suitable for hl.export_vcf(..., metadata=build_phased_vcf_metadata()).
    """
    return {
        "info": {
            "AC": {
                "Number": "A",
                "Type": "Integer",
                "Description": "Allele count in genotypes, for each ALT allele, in the same order as listed",
            },
            "AF": {
                "Number": "A",
                "Type": "Float",
                "Description": "Allele Frequency, for each ALT allele, in the same order as listed",
            },
            "AN": {
                "Number": "1",
                "Type": "Integer",
                "Description": "Total number of alleles in called genotypes",
            },
            "homozygote_count": {
                "Number": "R",
                "Type": "Integer",
                "Description": "Number of homozygotes per allele. One element per allele, including the reference.",
            },
            "AVSAD": {
                "Number": "1",
                "Type": "Float",
                "Description": "Mean sum of allelic depths. Proxies DP. Carried forward from the "
                               "pre-phasing callset, not recomputed by this pipeline.",
            },
            "GQ": {
                "Number": "1",
                "Type": "Float",
                "Description": "Mean Genotype Quality. Carried forward from the pre-phasing callset, "
                               "not recomputed by this pipeline.",
            },
        },
        "filter": {
            "LowQual": {"Description": "Low quality score"},
            "ExcessHet": {"Description": "Excess heterozygotes"},
            "NO_HQ_GENOTYPES": {"Description": "No high-quality genotypes"},
        },
        "format": {
            "GT": {
                "Number": "1",
                "Type": "String",
                "Description": "Genotype",
            },
        },
    }


def export_mt_to_vcf(mt: hl.MatrixTable, vcf_url: str, overwrite_existing_outputs: bool = False) -> None:
    """
    Export a Hail MatrixTable to a VCF, using this pipeline's header/metadata convention. Indexing is
    intentionally NOT done here (Hail's own tabix=True) -- per guidance, index separately with a cheaper
    non-Hail tool (tabix/bcftools) as its own task, not as part of this Dataproc/Hail step.

    Parameters:
    mt (hl.MatrixTable): The MatrixTable to export. Expected to already be BED-filtered, phase-preserved,
                        and have info.AC/AF/AN/homozygote_count recomputed (e.g. the output of
                        sc1_create_basis_mt_from_vcf.py, and eventually sc4's split/recompute step).
    vcf_url (str): gs:// path to write the VCF to (e.g. ending in .vcf.bgz).
    overwrite_existing_outputs (bool): If False (default), refuse to run if vcf_url already exists.

    Returns:
    None
    """
    require_gs_path(vcf_url, "vcf_url")
    check_output_does_not_exist(vcf_url, overwrite_existing_outputs)
    hl.export_vcf(mt, vcf_url, metadata=build_phased_vcf_metadata(), tabix=False)


def export_all_to_vcf(split_dense_mts_dict: Dict[str, str], bed_names: list[str],
                      vcfs_dict: Dict[str, str], overwrite_existing_outputs: bool) -> None:
    """
    Export each BED name's split dense MatrixTable to its own VCF.

    Parameters:
    split_dense_mts_dict (Dict[str, str]): bed name -> input split dense MT path (from SC4's manifest).
    bed_names (list[str]): BED names to process, from get_bed_names.
    vcfs_dict (Dict[str, str]): bed name -> output VCF path, from create_output_vcfs_dict.
    overwrite_existing_outputs (bool): If False, refuse to overwrite an existing VCF.

    Returns:
    None
    """
    for bed_name in bed_names:
        input_url = split_dense_mts_dict[bed_name]
        output_url = vcfs_dict[bed_name]
        print(f'Exporting VCF for {bed_name} ====\n- Input: {input_url}\n- Output: {output_url}\n')
        export_mt_to_vcf(hl.read_matrix_table(input_url), output_url, overwrite_existing_outputs)
        print(f'Successfully wrote VCF for {bed_name} to {output_url}\n')
    return


def write_dict_to_json(vcfs_dict: Dict[str, str], output_vcfs_json_file_name: str,
                       output_gs_url: str, task_label: str, version_label: str, chromosome: str,
                       overwrite_existing_outputs: bool) -> None:
    """
    Write the bed-name -> VCF path mapping to a json manifest in the output bucket, for the downstream
    indexing step to consume.

    Returns:
    None
    """
    vcfs_json_url = make_vcfs_json_url(output_gs_url, version_label, task_label, chromosome,
                                       output_vcfs_json_file_name)
    check_output_does_not_exist(vcfs_json_url, overwrite_existing_outputs)

    local_file = "store_vcfs_dict.json"
    with open(local_file, "w") as output_file:
        json.dump(vcfs_dict, output_file)
    print('finished writing json file.')
    subprocess.run(["cat", local_file])
    no_clobber_flag = [] if overwrite_existing_outputs else ["-n"]
    subprocess.run(["gsutil", "-m", "cp"] + no_clobber_flag + [local_file, vcfs_json_url])
    print('finished copying json file to workspace bucket')
    print(vcfs_json_url)
    return


# Command-line argument parsing
def parse_arguments() -> argparse.Namespace:
    """
    Parse command-line arguments.

    Returns:
    argparse.Namespace: Parsed arguments.
    """
    parser = argparse.ArgumentParser(description="Export split dense MatrixTables to per-BED VCFs.")
    parser.add_argument('--executor_memory', help='Memory assigned to each worker', required=True)
    parser.add_argument('--executor_cores', help='CPUs assigned to each worker', required=True)
    parser.add_argument('--driver_memory', help='Memory assigned to the driver (master)', required=True)
    parser.add_argument('--reference_genome', help='Reference genome, e.g., "GRCh38"', required=True)
    parser.add_argument('--input_split_dense_mts_json_path', help='gs:// URL of the split dense MTs json '
                                                                  'manifest written by SC4', required=True)
    parser.add_argument('--output_gs_url', help='Base gs:// URL for the output VCFs', required=True)
    parser.add_argument('--version_label', help='Version identifier for the output', required=True)
    parser.add_argument('--task_label', help='Task performed in the script, e.g.: "splitmts2vcf"', required=True)
    parser.add_argument('--chromosome', help='Contig this run covers, e.g. "chr1". Goes into the '
                                             'delivered filename.', required=True)
    parser.add_argument('--output_vcfs_json_file_name', help='File name of the output VCFs json manifest, '
                                                             'suffix should be .json', required=True)
    parser.add_argument('--overwrite_existing_outputs', type=lambda x: (str(x).lower() == 'true'), default=False,
                        help='If false (default), refuse to run if an output VCF or the manifest json '
                             'already exists. Set true to explicitly allow replacing them.', required=False)
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_arguments()

    # Outputs must be bucket paths -- Hail writes directly to GCS, there is no local intermediate.
    require_gs_path(args.output_gs_url, "--output_gs_url")
    require_gs_path(args.input_split_dense_mts_json_path, "--input_split_dense_mts_json_path")

    hail_init(args.executor_memory, args.executor_cores, args.driver_memory, args.reference_genome)

    # Read SC4's manifest to find the per-BED split dense MTs
    split_dense_mts_dict = load_json_to_dict(args.input_split_dense_mts_json_path)
    bed_names = get_bed_names(split_dense_mts_dict)

    # Build output VCF paths and export one VCF per BED name
    require_valid_chromosome(args.chromosome)
    vcfs_dict = create_output_vcfs_dict(args.version_label, args.chromosome, bed_names, args.output_gs_url)

    # Fail fast: validate and check every planned output before exporting anything -- all three VCFs and
    # the json manifest. Each VCF used to be checked only immediately before its own write, and the
    # manifest only after all three had been written, so a collision on the last VCF (or on the manifest)
    # went unreported until the expensive exports had already been paid for. BED names are sorted, so
    # acaf_threshold -- by far the largest -- is always exported first, which made that ordering as
    # costly as it could be.
    vcfs_json_url = make_vcfs_json_url(args.output_gs_url, args.version_label, args.task_label,
                                       args.chromosome, args.output_vcfs_json_file_name)
    planned_outputs = list(vcfs_dict.values()) + [vcfs_json_url]
    for planned_path in planned_outputs:
        require_gs_path(planned_path, "planned output")
    check_planned_outputs(planned_outputs, args.overwrite_existing_outputs)

    export_all_to_vcf(split_dense_mts_dict, bed_names, vcfs_dict, args.overwrite_existing_outputs)

    # Write the manifest of VCF paths for the downstream indexing step
    write_dict_to_json(vcfs_dict, args.output_vcfs_json_file_name, args.output_gs_url,
                       args.task_label, args.version_label, args.chromosome,
                       args.overwrite_existing_outputs)
