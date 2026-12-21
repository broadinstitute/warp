---
sidebar_position: 1
slug: /Pipelines/snm3C/README
---
# Single Nucleus Methyl-Seq and Chromatin Capture (snm3C) Overview

| Pipeline Version | Date Updated | Documentation Authors | Questions or Feedback |
| :----: | :---: | :----: | :--------------: |
| See [changelog](https://github.com/broadinstitute/warp/blob/develop/pipelines/wdl/snm3C/snm3C.changelog.md) for version information. | See changelog | Kaylee Mathews | Please [file an issue in WARP](https://github.com/broadinstitute/warp/issues).  |

![snm3C_diagram](snm3C_diagram.png)

## Introduction to snm3C

The Single Nucleus Methly-Seq and Chromatin Capture (snm3C) workflow is an open-source, cloud-optimized computational workflow for processing single-nucleus methylome and chromatin contact (snm3C) sequencing data. The workflow is designed to demultiplex and align raw sequencing reads, call chromatin contacts, and generate summary metrics. 

The workflow is developed in collaboration with Hanqing Liu, Wei Tian, Wubin Ding, Huaming Chen, Chongyuan Luo, Jingtian Zhou, and the entire laboratory of Joseph Ecker. Please see the [Acknowledgments](#acknowledgements) section below.

For more information about the snm3C tools and analysis, please see the [YAP documentation](https://hq-1.gitbook.io/mc/) or the cemba_data GitHub repositories created by [Hanqing Liu](https://github.com/lhqing/cemba_data) and [Wubin Ding](https://github.com/DingWB/cemba_data).

## Quickstart table
The following table provides a quick glance at the Multiome pipeline features:

| Pipeline features | Description | Source |
|--- | --- | --- |
| Assay type | single-nucleus methylome and chromatin contact (snm3C) sequencing data | [Lee et al. 2019](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6765423/) |
| Overall workflow | Read alignment and chromatin contact calling |
| Workflow language | WDL 1.0 | [openWDL](https://github.com/openwdl/wdl) |
| Genomic Reference Sequence | GRCh38 human genome primary sequence | GENCODE [human reference files](https://www.gencodegenes.org/human/release_43.html)|
| Aligner | HISAT-3N | [Zhang at al. 2021](https://genome.cshlp.org/content/31/7/1290) |
| Data input file format | File format in which sequencing data is provided | [FASTQ](https://academic.oup.com/nar/article/38/6/1767/3112533) |
| Data output file format | File formats in which snm3C output is provided | CSV, [FASTQ](https://academic.oup.com/nar/article/38/6/1767/3112533), [BAM](http://samtools.github.io/hts-specs/), and [ALLC](https://lhqing.github.io/ALLCools/intro.html) |


## Set-up

### snm3C installation

To download the latest snm3C release, see the release tags prefixed with "snm3C" on the WARP [releases page](https://github.com/broadinstitute/warp/releases). All snm3C pipeline releases are documented in the [snm3C changelog](https://github.com/broadinstitute/warp/blob/develop/pipelines/wdl/snm3C/snm3C.changelog.md). 

To discover and search releases, use the WARP command-line tool [Wreleaser](https://github.com/broadinstitute/warp/tree/master/wreleaser).

If you’re running a version of the snm3C workflow prior to the latest release, the accompanying documentation for that release may be downloaded with the source code on the WARP [releases page](https://github.com/broadinstitute/warp/releases) (see the source code folder `website/docs/Pipelines/snm3C`).

The snm3C workflow can be deployed using [Cromwell](https://cromwell.readthedocs.io/en/stable/), a GA4GH-compliant, flexible workflow management system that supports multiple computing platforms. The workflow can also be run in [Terra](https://app.terra.bio), a cloud-based analysis platform. 


### Inputs

The snm3C workflow requires a JSON configuration file specifying the input files and parameters for the analysis. Example configuration files can be found in the snm3C [`test_inputs`](https://github.com/broadinstitute/warp/tree/develop/pipelines/wdl/snm3C/test_inputs) directory in the WARP repository.

#### Input descriptions

| Parameter | Description |
| ---| --- |
| fastq_input_read1 | Array of multiplexed FASTQ files for read 1. |
| fastq_input_read2 | Array of multiplexed FASTQ files for read 2. |
| random_primer_indexes | File containing random primer indexes. |
| plate_id | String specifying the plate ID. |
| tarred_index_files | File containing tarred index files for hisat-3 mapping. |
| genome_fa | File containing the reference genome in FASTA format. | 
| chromosome_sizes | File containing the genome chromosome sizes. It also sets the contigs the cytozip pileup and the per-cell count tables are restricted to, so it must list the same chromosomes `reference_cz` was built from. Do not list the `chrL` lambda spike-in contig: cytozip counts `chrL` for the Lambda columns of MappingSummary on its own, and naming it here also folds the unmethylated spike-in into the ordinary genomic methylation totals. |
| reference_cz | Reference `.cz` listing every cytosine position in `genome_fa`. The pipeline does not create this file; it is supplied as an input, and like `tarred_index_files` it must correspond to the `genome_fa` and `chromosome_sizes` given for the same run. The pipeline writes `.cz` files in `mc_cov` mode, which stores only the `mc` and `cov` columns and recovers coordinates from this file, so it must also remain available to anyone reading the outputs. Supply it as a `<scheme>://<path>` URI, such as `gs://bucket/path/hg38_allc.cz`, because that location is recorded in every `.cz` output and in `cz_reference_metadata` so consumers can fetch it. |
| r1_adapter | Optional string describing the adapter sequence for read 1 paired-end reads to be used during adapter trimming with Cutadapt; default is "AGATCGGAAGAGCACACGTCTGAAC". |
| r2_adapter | Optional string describing the adapter sequence for read 2 paired-end reads to be used during adapter trimming with Cutadapt; default is  "AGATCGGAAGAGCGTCGTGTAGGGA". |
| r1_left_cut | Optional integer describing the number of bases to be trimmed from the beginning of read 1 with Cutadapt; default is 10. |
| r1_right_cut | Optional integer describing the number of bases to be trimmed from the end of read 1 with Cutadapt; default is 10. |
| r2_left_cut | Optional integer describing the number of bases to be trimmed from the beginning of read 2 with Cutadapt; default is 10. |
| r2_right_cut | Optional integer describing the number of bases to be trimmed from the end of read 2 with Cutadapt; default is 10. |
| min_read_length | Optional integer; if a read length is smaller than `min_read_length`, both paired-end reads will be discarded; default is 30.  |
| num_upstr_bases | Optional integer describing the number of bases upstream of the C base used to form the sequence contexts reported in the per-cell count tables and MappingSummary; default is 0. It does not change the contexts of decoded `.cz` records, which come from `reference_cz`. |
| num_downstr_bases | Optional integer describing the number of bases downstream of the C base used to form the sequence contexts reported in the per-cell count tables and MappingSummary; default is 2. It does not change the contexts of decoded `.cz` records, which come from `reference_cz`. |


## snm3C tasks and tools
The workflow contains several tasks described below.

Overall, the snm3C workflow:

1. Demultiplexes reads.
2. Sorts, filters, trims, and aligns paired-end reads, and separates unmapped, uniquely aligned, and multi-aligned reads.
3. Aligns unmapped, single-end reads and removes overlapping reads.
4. Merges mapped reads, calls chromatin contacts, and creates cytozip `.cz` files.
5. Creates summary output file.

The tools each snm3C task employs are detailed in the table below. 

To see specific tool parameters, select the [workflow WDL link](https://github.com/broadinstitute/warp/blob/develop/pipelines/wdl/snm3C/snm3C.wdl); then find the task and view the `command {}` section of the task in the WDL script. To view or use the exact tool software, see the task's Docker image which is specified in the task WDL `# runtime values` section as `docker: `. More details about these tools and parameters can be found in the [YAP documentation](https://hq-1.gitbook.io/mc/).

| Task name | Tool | Software | Description |
| --- | --- | --- | --- |
| Demultiplexing | Cutadapt | [Cutadapt](https://cutadapt.readthedocs.io/en/stable/) | Performs demultiplexing to cell-level FASTQ files based on random primer indices. |
| Hisat-paired-end | Cutadapt, HISAT-3N, [hisat3n_general.py](https://github.com/lhqing/cemba_data/blob/788e83cd66f3b556bdfacf3485bed9500d381f23/cemba_data/hisat3n/hisat3n_general.py), [hisat3n_m3c.py](https://github.com/lhqing/cemba_data/blob/bf6248239074d0423d45a67d83da99250a43e50c/cemba_data/hisat3n/hisat3n_m3c.py) | [Cutadapt](https://cutadapt.readthedocs.io/en/stable/), [HISAT-3N](https://daehwankimlab.github.io/hisat2/hisat-3n/), python3 | Sorts, filters, and trims reads using the `r1_adapter`, `r2_adapter`, `r1_left_cut`, `r1_right_cut`, `r2_left_cut`, and `r2_right_cut` input parameters; performs paired-end read alignment; imports 2 custom python3 scripts developed by Hanqing Liu and calls the `separate_unique_and_multi_align_reads()` and `split_hisat3n_unmapped_reads()` functions to separate unmapped, uniquely aligned, multi-aligned reads from HISAT-3N BAM file, then splits the unmapped reads FASTQ file by all possible enzyme cut sites and output new R1 and R2 FASTQ files; unmapped reads are stored in unmapped FASTQ files and uniquely and multi-aligned reads are stored in separate BAM files. |
| Hisat_single_end | HISAT-3N, [hisat3n_m3c.py](https://github.com/lhqing/cemba_data/blob/bf6248239074d0423d45a67d83da99250a43e50c/cemba_data/hisat3n/hisat3n_m3c.py) | [HISAT-3N](https://daehwankimlab.github.io/hisat2/hisat-3n/), python3 | Performs single-end alignment of unmapped reads to maximize read mapping, imports a custom python3 script developed by Hanqing Liu, and calls the `remove_overlap_read_parts()` function to remove overlapping reads from the split alignment BAM file produced during single-end alignment. |
| Merge_sort_analyze | merge, sort, MarkDuplicates, [hisat3n_m3c.py](https://github.com/lhqing/cemba_data/blob/bf6248239074d0423d45a67d83da99250a43e50c/cemba_data/hisat3n/hisat3n_m3c.py), bam_to_cz | [samtools](https://www.htslib.org/), [Picard](https://broadinstitute.github.io/picard/), python3, [cytozip](https://github.com/DingWB/cytozip) | Merges and sorts all mapped reads from the paired-end and single-end alignments; creates a position-sorted BAM file and a name-sorted BAM file; removes duplicate reads from the position-sorted, merged BAM file; imports a custom python3 script developed by Hanqing Liu and calls the `call_chromatin_contacts()` function to call chromatin contacts from the name-sorted, merged BAM file; reads are considered chromatin contacts if they are greater than 2,500 base pairs apart; creates a cytozip `.cz` file with a list of methylation points. |
| Summary_PerCellOutput | Custom function | bash | Untar files needed at per cell level. |
| Summary | [summary.py](https://github.com/lhqing/cemba_data/blob/788e83cd66f3b556bdfacf3485bed9500d381f23/cemba_data/hisat3n/summary.py) | python3 | Imports a custom python3 script developed by Hanqing Liu and calls the `snm3c_summary()` function to generate a single, summary file for the pipeline in CSV format; contains trimming, mapping, deduplication, chromatin contact, and AllC site statistics. |


#### 1. Demultiplexes reads
In the first step of the pipeline (`Demultiplexing`), raw sequencing reads are demultiplexed by random primer index into cell-level FASTQ files using [Cutadapt](https://cutadapt.readthedocs.io/en/stable/). For more information on barcoding, see the [YAP documentation](https://hq-1.gitbook.io/mc/tech-background/barcoding#two-round-of-barcoding). 

#### 2. Sorts, filters, trims, and aligns paired-end reads, and separates unmapped, uniquely aligned, and multi-aligned reads

**Sorts, filters, and trims reads**
After demultiplexing, the pipeline uses [Cutadapt](https://cutadapt.readthedocs.io/en/stable/) to sort, filter, and trim reads in the `hisat-paired-end` task. The R1 and R2 adapter sequences are removed, along with the number of bases specified by the `r1_left_cut`, `r1_right_cut`, `r2_left_cut`, and `r2_right_cut` input parameters. Any reads shorter than the specified `min_read_length` are filtered out in this step.

**Aligns paired-end reads**
Next, the task uses [HISAT-3N](https://daehwankimlab.github.io/hisat2/hisat-3n/) to perform paired-end read alignment to a reference genome FASTA file (`genome_fa`) and outputs an aligned BAM file. Additionally, the task outputs a stats file and a text file containing the genomic reference version used.

**Separates unmapped, uniquely aligned, and multi-aligned reads**
After paired-end alignment, the task imports a custom python3 script ([hisat3n_general.py](https://github.com/lhqing/cemba_data/blob/788e83cd66f3b556bdfacf3485bed9500d381f23/cemba_data/hisat3n/hisat3n_general.py)) developed by Hanqing Liu. The task calls the script's `separate_unique_and_multi_align_reads()` function to separate unmapped, uniquely aligned, and multi-aligned reads from the HISAT-3N BAM file. Three new files are output from this step of the pipeline: 

1. A FASTQ file that contains the unmapped reads (`unmapped_fastq_tar`)
2. A BAM file that contains the uniquely aligned reads (`unique_bam_tar`)
3. A BAM file that contains the multi-aligned reads (`multi_bam_tar`)

After separating reads, the task imports a custom python3 script ([hisat3n_m3c.py](https://github.com/lhqing/cemba_data/blob/bf6248239074d0423d45a67d83da99250a43e50c/cemba_data/hisat3n/hisat3n_m3c.py)) developed by Hanqing Liu and calls the script's `split_hisat3n_unmapped_reads()` function. This splits the FASTQ file containing the unmapped reads by all possible enzyme cut sites and outputs new R1 and R2 files. 

#### 3. Aligns unmapped, single-end reads and removes overlapping reads
In the next step of the pipeline, the `Hisat_single_end ` task uses [HISAT-3N](https://daehwankimlab.github.io/hisat2/hisat-3n/) to perform single-end read alignment of the previously unmapped reads to maximize read mapping and outputs a single, aligned BAM file.

After the second alignment step, the task imports a custom python3 script ([hisat3n_m3c.py](https://github.com/lhqing/cemba_data/blob/bf6248239074d0423d45a67d83da99250a43e50c/cemba_data/hisat3n/hisat3n_m3c.py)) developed by Hanqing Liu. The task calls the script's `remove_overlap_read_parts()` function to remove overlapping reads from the BAM file produced during single-end alignment and output another BAM file.

#### 4. Merges mapped reads, calls chromatin contacts, and creates cytozip `.cz` files

**Merged mapped reads**
The `Merge_sort_analyze` task uses [samtools](https://www.htslib.org/) to merge and sort all of the mapped reads from the paired-end and single-end alignments into a single BAM file. The BAM file is output as both a position-sorted and a name-sorted BAM file.

After merging, the task uses Picard's MarkDuplicates tool to remove duplicate reads from the position-sorted, merged BAM file and output a deduplicated BAM file.

**Calls chromatin contacts**
Next, the pipeline imports a custom python3 script ([hisat3n_m3c.py](https://github.com/lhqing/cemba_data/blob/bf6248239074d0423d45a67d83da99250a43e50c/cemba_data/hisat3n/hisat3n_m3c.py)) developed by Hanqing Liu. The task calls the script's `call_chromatin_contacts()` function to call chromatin contacts from the name-sorted, merged BAM file. If reads are greater than 2,500 base pairs apart, they are considered chromatin contacts. If reads are less than 2,500 base pairs apart, they are considered the same fragment. 

**Creates cytozip `.cz` files**
After calling chromatin contacts, the task uses [cytozip](https://github.com/DingWB/cytozip) `bam_to_cz` to create a `.cz` file from the deduplicated BAM file that contains a list of methylation points. The `num_upstr_bases` and `num_downstr_bases` input parameters define how many bases upstream and downstream of the C base are used to form the sequence contexts cytozip reports in the per-cell count tables, which in turn feed the mC columns of MappingSummary. The pileup and those count tables are restricted to the contigs in `chromosome_sizes`, passed as cytozip's `chroms` argument, so they cover the same chromosome list the reference was built from rather than every contig in `genome_fa`. The `chrL` lambda spike-in is the exception: cytozip piles it up for the `lambda_mc` and `lambda_cov` counts, which become the Lambda columns of MappingSummary, whenever `genome_fa` contains the contig and whether or not `chromosome_sizes` lists it. Listing `chrL` in `chromosome_sizes` is therefore unnecessary, and it is harmful: it adds the unmethylated spike-in to the ordinary genomic `mc` and `cov` totals and depresses the methylation fractions MappingSummary reports.

The task runs in `mc_cov` mode, which stores only the `mc` and `cov` columns and takes position, strand and context from the shared `reference_cz`. This makes the per-cell files roughly 78% smaller than the equivalent ALLC, against roughly 53% for the self-contained `full` mode, and lets downstream tools join cells by row index rather than by coordinate. The tradeoff is that an `mc_cov` file carries no coordinates of its own: reading it, or converting it back to ALLC with `czip to_bgzip -r <reference_cz>`, requires the same reference the pipeline encoded against. A reference built from a different `genome_fa` fails silently: the file decodes to plausible records at the wrong positions, with no error and nothing in the output to reveal it.

For the same reason, `num_upstr_bases` and `num_downstr_bases` do not change the contexts of the `.cz` records themselves. An `mc_cov` `.cz` stores no context column, so every decoded record takes its context from `reference_cz`, which carries a fixed context width; the `czip build_ref` command that produces such a reference has no context-window option. At the pipeline defaults, 0 upstream and 2 downstream, the two agree on a three-base context. A non-default window changes only the count tables and MappingSummary, which would then report contexts that the decoded `.cz` does not share.

The pipeline passes `count_fmt="B"`, cytozip's own default, which stores `mc` and `cov` as unsigned 8-bit integers. A site covered more than 255 times has both values capped and scaled together, preserving the `mc`/`cov` ratio but not the absolute counts. This is deliberate for per-cell data. On the nuclear genome a genuine per-site coverage above 255 does not occur in a single nucleus, and the sites that exceed it are mapping artefacts in collapsed repeats, satellite or rDNA arrays and blacklist regions, where the exact count carries no analytical value. The lambda spike-in on `chrL` is the one place coverage runs high, and it stays below the cap at typical snm3C sequencing depth. The per-context totals in the count tables are accumulated before any capping, so every MappingSummary column is exact regardless of `count_fmt`. Merged, pseudo-bulk or bulk `.cz` files are a different case and would need a wider format.

Because the reference is required to read the outputs, each `.cz` records which one it was encoded against: the pipeline writes the URI that `reference_cz` was supplied with into the header of every file it produces, so a single cell file separated from the rest of the run still names its reference. The location is taken from the input itself rather than declared separately, so it cannot disagree with the reference that was actually read.

```bash
czip header -I <cell_id>.cz
# message : gs://bucket/hg38_allc.cz
```

The URI is a record, not a lookup: decoding takes the reference explicitly through `czip to_bgzip -r`, so the location does not need to be reachable from the machine reading the file. The same identification, together with the reference md5 and its cytosine counts, is written once per plate to [cz_reference_metadata](#outputs).

#### 6. Creates summary output file
In the last step of the pipeline, the `summary` task imports a custom python3 script ([summary.py](https://github.com/lhqing/cemba_data/blob/788e83cd66f3b556bdfacf3485bed9500d381f23/cemba_data/hisat3n/summary.py)) developed by Hanqing Liu. The task calls the script's `snm3c_summary()` function to generate a single, summary file for the pipeline in CSV format; contains trimming, mapping, deduplication, chromatin contact, and AllC site statistics. This is the main output of the pipeline.

## Outputs

The following table lists the output variables and files produced by the pipeline.

| Output name | Filename, if applicable | Output format and description |
| ------ | ------ | ------ |
| MappingSummary | `<plate_id>_MappingSummary.csv.gz` | Mapping summary file in CSV format. |
| name_sorted_bams | `<plate_id>.hisat3n_dna.all_reads.name_sort.tar.gz` | Array of tarred files containing name-sorted, merged BAM files. |
| reference_version | `<plate_id>.reference_version.txt` | Array of tarred files containing the genomic reference version used. |
| all_reads_dedup_contacts | `<plate_id>.hisat3n_dna.all_reads.dedup_contacts.tar.gz` | Array of tarred TSV files containing deduplicated chromatin contacts. |
| all_reads_3C_contacts | `<plate_id>.hisat3n_dna.all_reads.3C.contact.tar.gz` | Array of tarred TSV files containing chromatin contacts in Hi-C format. |
| chromatin_contact_stats | `<plate_id>.chromatin_contact_stats.tar.gz` | Array of tarred files containing chromatin contact statistics. |
| cz_array | `<cell_id>.cz` | Array of per-cell [cytozip](https://github.com/DingWB/cytozip) `.cz` files, a compact columnar representation of the methylation calls. Produced with `bam_to_cz` in `mc_cov` mode, so they store only `mc` and `cov` and must be read against the `reference_cz` the run used. |
| cz_count_tar_array | `<plate_id>.<batch>.cz.count.tar.gz` | Array of tarred CSV files containing per-cell methylation counts by sequence context, as produced by cytozip. |
| cz_reference_metadata | `<plate_id>.cz_reference_metadata.txt` | Text file identifying the `reference_cz` the `.cz` outputs were encoded against: the `reference_cz_uri` it can be fetched from, its md5, the cytozip version that built it, the `genome_fa` md5, and its primary-chromosome cytosine counts. The md5 is the identity check. The cytosine counts are a structural cross-check for the case where a reference has been rebuilt and no longer matches byte for byte: an `mc_cov` `.cz` holds one row per reference cytosine, so per-chromosome counts can be compared with `czip summary`. Equal counts do not prove equal positions or contexts, and a cell omits any chromosome it has no covered site on, so compare only the chromosomes the cell itself reports. |


## Versioning

All snm3C pipeline releases are documented in the [pipeline changelog](https://github.com/broadinstitute/warp/blob/develop/pipelines/wdl/snm3C/snm3C.changelog.md).

## Citing the snm3C Pipeline

If you use the snm3C Pipeline in your research, please identify the pipeline in your methods section using the [snm3C SciCrunch resource identifier](https://scicrunch.org/resources/data/record/nlx_144509-1/SCR_025041/resolver?q=SCR_025041&l=SCR_025041&i=rrid:scr_025041).

* Ex: *snm3C Pipeline (RRID:SCR_025041)*

Please cite the following publications for the snm3C pipeline: 

Lee, DS., Luo, C., Zhou, J. et al. Simultaneous profiling of 3D genome structure and DNA methylation in single human cells. Nat Methods 16, 999–1006 (2019). https://doi.org/10.1038/s41592-019-0547-z

Liu, H., Zhou, J., Tian, W. et al. DNA methylation atlas of the mouse brain at single-cell resolution. Nature 598, 120–128 (2021). https://doi.org/10.1038/s41586-020-03182-8

Please cite the following preprint for the WARP repository and website:

Degatano, K., Awdeh, A., Cox III, R.S., Dingman, W., Grant, G., Khajouei, F., Kiernan, E., Konwar, K., Mathews, K.L., Palis, K., et al. Warp Analysis Research Pipelines: Cloud-optimized workflows for biological data processing and reproducible analysis. Bioinformatics 2025; btaf494. https://doi.org/10.1093/bioinformatics/btaf494


## Consortia support
This pipeline is supported by the [BRAIN Initiative](https://braininitiative.nih.gov/) (BICCN and BICAN). 

If your organization also uses this pipeline, we would like to list you! Please reach out to us by [filing an issue in WARP](https://github.com/broadinstitute/warp/issues).

## Acknowledgements
We are immensely grateful to the members of the BRAIN Initiative ([BICAN](https://brainblog.nih.gov/brain-blog/brain-issues-suite-funding-opportunities-advance-brain-cell-atlases-through-centers) Sequencing Working Group) and [SCORCH](https://nida.nih.gov/about-nida/organization/divisions/division-neuroscience-behavior-dnb/basic-research-hiv-substance-use-disorder/scorch-program) for their invaluable and exceptional contributions to this pipeline. Our heartfelt appreciation goes to our collaborators and the developers of these tools, Hanqing Liu, Wei Tian, Wubin Ding, Huaming Chen, Chongyuan Luo, Jingtian Zhou, and the entire laboratory of Joseph Ecker. 

## Feedback

For questions, suggestions, or feedback related to the snm3C pipeline, please [file an issue in WARP](https://github.com/broadinstitute/warp/issues). Your feedback is valuable for improving the pipeline and addressing any issues that may arise during its usage.
