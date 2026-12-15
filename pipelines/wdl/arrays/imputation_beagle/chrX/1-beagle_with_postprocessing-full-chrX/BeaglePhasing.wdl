version 1.0

# Phase chrX with Beagle, then split multiallelics and left-align, then build
# the panel outputs (bref3, markers, index) from the normalised VCF.
#
# One region of the chromosome, with its own genetic map: PAR1, non-PAR, PAR2.
# A region with more than shard_markers markers is phased as several overlapping
# shards, one Beagle job each (PlanShards); a smaller one is a single shard.
#
# Shards are joined by ligation (LigateVote, ChainFlips, LigateApply): for every
# sample, the two phasings of the stretch that adjacent shards share are compared at
# its heterozygous sites, and the sample's two haplotypes are swapped in the later
# shard, and in every shard after it, if they are in the opposite order. Each shard
# is then written out trimmed to its core range and the cores are concatenated.
# Genotypes are never changed. The tool (ligate.jar) is Ligate.java built on the
# VCF classes of the public Beagle 5.5 release, which it contains.
#
# Reshape (optional, run_reshape): the ligated VCF is cut into sample chunks,
# each chunk is shuffled along every region with haploshuffling_static, and the
# chunks are pasted back, all before multiallelics are split. Males keep their two
# identical non-PAR columns. Three switches choose what is built: run_reshape,
# make_original_panel, make_reshaped_panel.
struct Region {
    String name
    String interval    # chrom:start-end, 1-based inclusive
    File map
}

workflow BeaglePhasing {
    input {
        # Position-sorted, bgzipped, all-diploid, single-chromosome VCF.
        # No index is needed: regions are located by binary search.
        File input_vcf

        File beagle_jar = "gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/jar/beagle.jar"
        File bref3_jar = "gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/jar/bref3.jar"
        # Ligate.java plus the public Beagle 5.5 classes it uses; runs on Java 8 or later
        File ligate_jar = "gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/slee/beagle_phasing_full_chrX/ligate.jar"

        # Genetic maps for the separate regions
        File plink_map_par1 = "gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/maps/plink.chrchrX_par1.GRCh38.map"
        File plink_map_nonpar = "gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/maps/plink.chrchrX.GRCh38.map"
        File plink_map_par2 = "gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/maps/plink.chrchrX_par2.GRCh38.map"

        # Region intervals (GRCh38 PAR boundaries)
        String par1_interval = "chrX:1-2781479"
        String nonpar_interval = "chrX:2781480-155701382"
        String par2_interval = "chrX:155701383-156040895"

        # Which regions to extract and phase. Set to false for regions the input
        # does not cover (e.g. a 5 Mb snippet); a selected region with no records
        # fails in ExtractRegions, before any Beagle VM starts.
        Boolean run_par1 = true
        Boolean run_nonpar = true
        Boolean run_par2 = true

        Int window_markers = 3200000

        # Sharding. A region is cut into shards of at most shard_markers markers,
        # each starting shard_overlap_cm before the previous one ends, the way Beagle
        # lays out its own windows. Keep shard_markers <= window_markers so that each
        # shard is one Beagle window. To phase a region in one job, as before, set
        # shard_markers above its marker count.
        Int shard_markers = window_markers
        Float shard_overlap_cm = 2.0
        # Marker positions of input_vcf, used to place the shards: one position per
        # line, or lines with CHROM and POS first (plain or gzipped; '#' lines are
        # skipped). Optional: without it, the positions are read from input_vcf by
        # a parallel scan, which takes hours on a whole chromosome.
        File? shard_sites

        # ---- Resume after phasing ----
        # Phased shard VCFs from an earlier run of this workflow with the same input,
        # regions and shard settings (its phased_shard_vcfs output), in shard order.
        # If given, the shards are not extracted or phased again: the run continues
        # from ligation. Each file name must end in .<shard name>.vcf.gz.
        Array[File] resume_phased_shard_vcfs = []

        # ---- What to build ----
        # Panel from the ligated VCF: split, left-align, bref3, markers, index
        Boolean make_original_panel = true
        # Run Reshape on the ligated VCF
        Boolean run_reshape = false
        # Panel from the reshaped VCF (only if run_reshape)
        Boolean make_reshaped_panel = true

        # ---- Reshape ----
        # Genetic maps in the format haploshuffling_static reads, one per region.
        # Required for every region that is run when run_reshape is true.
        File? reshape_map_par1
        File? reshape_map_nonpar
        File? reshape_map_par2
        Int reshape_sample_chunk_size = 50000
        # The cut-and-paste steps work on pieces of the cores with at most this many
        # sites each, so that they run as many short tasks. At most 999 pieces in all.
        Int reshape_piece_markers = 100000
        Int reshape_generations = 8
        Int reshape_seed = 12345
        Int reshape_threads = 4
        String reshape_docker = "us.gcr.io/broad-dsde-methods/jsotobroad/theocavinato/reshape"
        # GNU cut and paste, bgzip
        String text_tools_docker = "us.gcr.io/broad-dsde-methods/ckachulis/bcftools_bgzip"

        # Reference for left-alignment (the .fai must match the FASTA)
        File ref_fasta
        File ref_fasta_index

        # Normalisation scatter: approximate compressed size of each chunk
        Float target_chunk_gb = 1.0
        # Must exceed the furthest any record can move when normalised
        Int pad_bp = 10000

        # Also index the merged phased VCF from before normalisation. Off by default:
        # indexing these files is a single-threaded pass of about 3 ms a record,
        # which is a day or more for a whole chromosome.
        Boolean index_phased_vcf = false
        # Also index the unphased shard VCFs that go into Beagle (nothing reads these)
        Boolean index_shard_vcfs = false

        # Copy compressed blocks instead of re-parsing every record. Requires
        # BGZF inputs with identical sample columns. Set to false if concat rejects them.
        Boolean naive_concat = true

        String chrom = "chrX"
        String prefix = "aou-anvil"

        Int preemptible_tries = 3
        # bref3, the index of a normalised VCF and the Reshape tool run for a day or two each on the whole chromosome
        # and cannot resume, so by default they do not try preemptible VMs
        Int long_task_preemptible_tries = 0
        # Beagle cannot resume, and large VMs are preempted often: one preemptible
        # attempt, then on-demand
        Int beagle_preemptible_tries = 1
    }

    # ---- Region list -------------------------------------------------------
    Array[Region] regions = [
        {"name": "par1", "interval": par1_interval, "map": plink_map_par1},
        {"name": "nonpar", "interval": nonpar_interval, "map": plink_map_nonpar},
        {"name": "par2", "interval": par2_interval, "map": plink_map_par2}
    ]
    Array[Boolean] run_region = [run_par1, run_nonpar, run_par2]

    scatter (i in range(length(regions))) {
        if (run_region[i]) {
            Region selected_or_none = regions[i]
        }
    }
    Array[Region] selected_regions = select_all(selected_or_none)

    scatter (r in selected_regions) {
        String selected_names = r.name
        String selected_intervals = r.interval
        File selected_maps = r.map
    }

    # ---- Plan the shards -----------------------------------------------------
    # Placing shards by marker count needs the marker positions of the input.
    if (!defined(shard_sites)) {
        call ExtractMarkers as ExtractInputMarkers {
            input:
                phased_vcf = input_vcf,
                chrom = chrom,
                prefix = prefix + ".input",
                preemptibles = preemptible_tries
        }
    }

    File sites_file = select_first([shard_sites, ExtractInputMarkers.markers_file])

    call PlanShards {
        input:
            sites = sites_file,
            region_names = selected_names,
            region_intervals = selected_intervals,
            region_maps = selected_maps,
            shard_markers = shard_markers,
            overlap_cm = shard_overlap_cm,
            prefix = prefix + "." + chrom,
            preemptibles = preemptible_tries
    }

    # One entry per shard, in genomic order
    Array[String] shard_names = PlanShards.shard_names
    Array[String] shard_intervals = PlanShards.shard_intervals
    Array[String] shard_cores = PlanShards.shard_cores
    Array[String] shard_regions = PlanShards.shard_regions
    # The stretch each shard shares with the previous shard of its region, or "none"
    Array[String] shard_overlaps = PlanShards.shard_overlaps

    # ---- Resume: use phased shards from an earlier run -------------------------
    Boolean resume = length(resume_phased_shard_vcfs) > 0
    if (resume) {
        call CheckResumeShards {
            input:
                shard_vcfs = resume_phased_shard_vcfs,
                shard_names = shard_names,
                preemptibles = preemptible_tries
        }
    }
    Boolean resume_checked = select_first([CheckResumeShards.ok, false])

    # ---- Extract every shard from one copy of the input ----------------------
    # Compressed blocks are copied as-is; nothing is decompressed except the
    # header and the two blocks at each shard's edges.
    if (!resume) {
        call ExtractRegions {
            input:
                input_vcf = input_vcf,
                region_names = shard_names,
                region_intervals = shard_intervals,
                prefix = prefix,
                preemptibles = preemptible_tries
        }
    }
    Array[File] no_files = []
    Array[File] shard_inputs = select_first([ExtractRegions.region_vcfs, no_files])

    # ---- Index the extracted shard VCFs (optional) -----------------------------
    # Nothing downstream reads these indices.
    if (index_shard_vcfs) {
        scatter (shard_vcf in shard_inputs) {
            call IndexVcf as IndexRegionVcf {
                input:
                    vcf = shard_vcf,
                    preemptibles = preemptible_tries
            }
        }
    }

    # ---- Phase each shard independently ---------------------------------------
    scatter (i in range(length(shard_names))) {
        File shard_map = if shard_regions[i] == "par1" then plink_map_par1 else if shard_regions[i] == "par2" then plink_map_par2 else plink_map_nonpar

        if (!resume) {
            call RunBeagle {
                input:
                    input_vcf = shard_inputs[i],
                    beagle_jar = beagle_jar,
                    plink_map = shard_map,
                    prefix = prefix + "." + shard_names[i],
                    window_markers = window_markers,
                    preemptibles = beagle_preemptible_tries
            }
        }
        if (resume_checked) {
            File resumed_shard = resume_phased_shard_vcfs[i]
        }
        File phased_shard = select_first([RunBeagle.phased_vcf, resumed_shard])
    }

    # ---- Ligate: vote at every join -------------------------------------------
    # The shared stretch is block-copied out of both shards, so only it is parsed.
    scatter (i in range(length(shard_names))) {
        if (shard_overlaps[i] != "none") {
            Int previous = i - 1
            call ExtractRegions as ExtractOverlapPrev {
                input:
                    input_vcf = phased_shard[previous],
                    region_names = [shard_names[i] + ".prev"],
                    region_intervals = [shard_overlaps[i]],
                    prefix = prefix + ".overlap",
                    preemptibles = preemptible_tries
            }
            call ExtractRegions as ExtractOverlapNext {
                input:
                    input_vcf = phased_shard[i],
                    region_names = [shard_names[i] + ".next"],
                    region_intervals = [shard_overlaps[i]],
                    prefix = prefix + ".overlap",
                    preemptibles = preemptible_tries
            }
            call LigateVote {
                input:
                    prev_vcf = ExtractOverlapPrev.region_vcfs[0],
                    next_vcf = ExtractOverlapNext.region_vcfs[0],
                    ligate_jar = ligate_jar,
                    prefix = prefix + "." + shard_names[i],
                    preemptibles = preemptible_tries
            }
        }
    }

    # Flips accumulate along a region: a sample swapped at one join stays swapped
    # in every later shard unless a later join swaps it back.
    call ChainFlips {
        input:
            votes = select_all(LigateVote.flips),
            shard_names = shard_names,
            shard_overlaps = shard_overlaps,
            prefix = prefix + "." + chrom,
            preemptibles = preemptible_tries
    }

    # ---- Ligate: write each shard's core with its samples' haplotypes in order ----
    scatter (i in range(length(shard_names))) {
        call LigateApply {
            input:
                phased_vcf = phased_shard[i],
                flips = ChainFlips.cumulative_flips[i],
                core = shard_cores[i],
                ligate_jar = ligate_jar,
                ref_fasta_index = ref_fasta_index,
                chrom = chrom,
                prefix = prefix + "." + shard_names[i] + ".core",
                preemptibles = preemptible_tries
        }
    }

    # ---- Join ---------------------------------------------------------------
    # The cores tile each region and the regions do not overlap, so plain
    # concatenation gives every record exactly once.
    call ConcatVcfs {
        input:
            phased_vcfs = LigateApply.core_vcf,
            out_prefix = prefix + "." + chrom + ".merged",
            naive = naive_concat,
            preemptibles = preemptible_tries
    }

    if (index_phased_vcf) {
        call IndexVcf {
            input:
                vcf = ConcatVcfs.merged_vcf,
                preemptibles = preemptible_tries
        }
    }

    if (make_original_panel) {
        # ---- Split multiallelics and left-align ---------------------------------
        # Each record is parsed and written once. Chunks are cut by block copy, read
        # with padding, normalised, then trimmed to their core range by final
        # position, so they tile the chromosome and can be joined by block copy.
        Int num_chunks = ceil(size(ConcatVcfs.merged_vcf, "GB") / target_chunk_gb)

        call CutChunks {
            input:
                input_vcf = ConcatVcfs.merged_vcf,
                ref_fasta_index = ref_fasta_index,
                num_chunks = num_chunks,
                pad_bp = pad_bp,
                preemptibles = preemptible_tries
        }

        scatter (i in range(length(CutChunks.chunk_vcfs))) {
            call NormalizeChunk {
                input:
                    chunk_vcf = CutChunks.chunk_vcfs[i],
                    core_interval = CutChunks.core_intervals[i],
                    ref_fasta = ref_fasta,
                    ref_fasta_index = ref_fasta_index,
                    output_basename = prefix + "." + chrom,
                    preemptibles = preemptible_tries
            }
        }

        call ConcatChunks {
            input:
                vcfs = NormalizeChunk.output_vcf,
                output_vcf_name = prefix + "." + chrom + ".phased.split.left_aligned.vcf.gz",
                preemptibles = preemptible_tries
        }

        # ---- Panel outputs, all from the normalised VCF, in parallel -------------
        call RunBref3 {
            input:
                phased_vcf = ConcatChunks.output_vcf,
                bref3_jar = bref3_jar,
                chrom = chrom,
                prefix = prefix,
                preemptibles = long_task_preemptible_tries
        }

        call ExtractMarkers {
            input:
                phased_vcf = ConcatChunks.output_vcf,
                chrom = chrom,
                prefix = prefix,
                preemptibles = preemptible_tries
        }

        call IndexVcf as IndexNormalizedVcf {
            input:
                vcf = ConcatChunks.output_vcf,
                preemptibles = long_task_preemptible_tries
        }
    }

    # ---- Reshape (optional) ---------------------------------------------------
    # Lists, so that nothing optional is referenced inside the blocks below
    Array[File] reshape_map_par1_list = select_all([reshape_map_par1])
    Array[File] reshape_map_nonpar_list = select_all([reshape_map_nonpar])
    Array[File] reshape_map_par2_list = select_all([reshape_map_par2])

    if (run_reshape) {
        # Cut every core into pieces by block copy
        call PlanPieces {
            input:
                sites = sites_file,
                piece_markers = reshape_piece_markers,
                shard_names = shard_names,
                shard_cores = shard_cores,
                shard_regions = shard_regions,
                prefix = prefix + "." + chrom,
                preemptibles = preemptible_tries
        }
        scatter (i in range(length(shard_names))) {
            call ExtractRegions as ExtractPieces {
                input:
                    input_vcf = LigateApply.core_vcf[i],
                    region_names = PlanPieces.names_by_core[i],
                    region_intervals = PlanPieces.intervals_by_core[i],
                    prefix = prefix + ".piece",
                    preemptibles = preemptible_tries
            }
        }
        # One entry per piece, in genomic order
        Array[File] pieces = flatten(ExtractPieces.region_vcfs)
        Array[String] piece_names = PlanPieces.piece_names
        Array[String] piece_intervals = PlanPieces.piece_intervals
        Array[String] piece_regions = PlanPieces.piece_regions

        # Each piece into sample chunks: one decompression, one cut per chunk
        scatter (p in range(length(pieces))) {
            call CutSampleColumns {
                input:
                    vcf = pieces[p],
                    sample_chunk_size = reshape_sample_chunk_size,
                    docker = text_tools_docker,
                    preemptibles = preemptible_tries
            }
        }
        # The pieces must hold exactly the records of the cores
        call CheckRecordCounts {
            input:
                expected = LigateApply.n_records,
                found = CutSampleColumns.n_records,
                what = "ligated cores and their pieces",
                preemptibles = preemptible_tries
        }
        Array[Array[File]] columns_by_chunk = transpose(CutSampleColumns.column_vcfs)

        # Each sample chunk: join its pieces along every region, shuffle each region
        # with that region's map, then cut the result back to the same pieces
        scatter (j in range(length(columns_by_chunk))) {
            call ConcatByRegion {
                input:
                    vcfs = columns_by_chunk[j],
                    shard_regions = piece_regions,
                    preemptibles = preemptible_tries
            }
            call ReshapeSampleChunk {
                input:
                    region_vcfs = ConcatByRegion.region_vcfs,
                    region_names = ConcatByRegion.region_names,
                    map_par1 = reshape_map_par1_list,
                    map_nonpar = reshape_map_nonpar_list,
                    map_par2 = reshape_map_par2_list,
                    chrom = chrom,
                    seed = reshape_seed,
                    generations = reshape_generations,
                    num_threads = reshape_threads,
                    docker = reshape_docker,
                    preemptibles = long_task_preemptible_tries
            }
            call ConcatVcfs as ConcatReshapedRegions {
                input:
                    phased_vcfs = ReshapeSampleChunk.reshaped_vcfs,
                    out_prefix = "reshaped.sample_chunk_" + j,
                    naive = true,
                    preemptibles = preemptible_tries
            }
            call ExtractRegions as SplitReshaped {
                input:
                    input_vcf = ConcatReshapedRegions.merged_vcf,
                    region_names = piece_names,
                    region_intervals = piece_intervals,
                    prefix = "reshaped.sample_chunk_" + j,
                    preemptibles = preemptible_tries
            }
        }
        Array[Array[File]] reshaped_by_piece = transpose(SplitReshaped.region_vcfs)

        # Each piece: paste the sample chunks back side by side
        scatter (p in range(length(pieces))) {
            call PasteSampleColumns {
                input:
                    vcfs = reshaped_by_piece[p],
                    expected_records = CutSampleColumns.n_records[p],
                    output_vcf_name = prefix + ".reshaped." + piece_names[p] + ".vcf.gz",
                    docker = text_tools_docker,
                    preemptibles = preemptible_tries
            }
        }

        call ConcatVcfs as ConcatReshaped {
            input:
                phased_vcfs = PasteSampleColumns.output_vcf,
                out_prefix = prefix + ".reshaped." + chrom + ".merged",
                naive = true,
                preemptibles = preemptible_tries
        }
    }

    if (run_reshape && make_reshaped_panel) {
        File reshaped_merged = select_first([ConcatReshaped.merged_vcf])

        # ---- Reshaped panel: split multiallelics, left-align, bref3, markers, index ----
        # Each record is parsed and written once. Chunks are cut by block copy, read
        # with padding, normalised, then trimmed to their core range by final
        # position, so they tile the chromosome and can be joined by block copy.
        Int num_chunks_reshaped = ceil(size(reshaped_merged, "GB") / target_chunk_gb)

        call CutChunks as CutChunksReshaped {
            input:
                input_vcf = reshaped_merged,
                ref_fasta_index = ref_fasta_index,
                num_chunks = num_chunks_reshaped,
                pad_bp = pad_bp,
                preemptibles = preemptible_tries
        }

        scatter (i in range(length(CutChunksReshaped.chunk_vcfs))) {
            call NormalizeChunk as NormalizeChunkReshaped {
                input:
                    chunk_vcf = CutChunksReshaped.chunk_vcfs[i],
                    core_interval = CutChunksReshaped.core_intervals[i],
                    ref_fasta = ref_fasta,
                    ref_fasta_index = ref_fasta_index,
                    output_basename = prefix + ".reshaped." + chrom,
                    preemptibles = preemptible_tries
            }
        }

        call ConcatChunks as ConcatChunksReshaped {
            input:
                vcfs = NormalizeChunkReshaped.output_vcf,
                output_vcf_name = prefix + ".reshaped." + chrom + ".phased.split.left_aligned.vcf.gz",
                preemptibles = preemptible_tries
        }

        # ---- Panel outputs, all from the normalised VCF, in parallel -------------
        call RunBref3 as RunBref3Reshaped {
            input:
                phased_vcf = ConcatChunksReshaped.output_vcf,
                bref3_jar = bref3_jar,
                chrom = chrom,
                prefix = prefix + ".reshaped",
                preemptibles = long_task_preemptible_tries
        }

        call ExtractMarkers as ExtractMarkersReshaped {
            input:
                phased_vcf = ConcatChunksReshaped.output_vcf,
                chrom = chrom,
                prefix = prefix + ".reshaped",
                preemptibles = preemptible_tries
        }

        call IndexVcf as IndexNormalizedVcfReshaped {
            input:
                vcf = ConcatChunksReshaped.output_vcf,
                preemptibles = long_task_preemptible_tries
        }
    }

    output {
        # Panel from the ligated VCF: phased, multiallelics split, left-aligned
        File? normalized_vcf = ConcatChunks.output_vcf
        File? normalized_vcf_tbi = IndexNormalizedVcf.vcf_tbi
        File? bref3_out = RunBref3.bref3_file
        File? markers_out = ExtractMarkers.markers_file
        # Normalised chunks, each indexed as it was written, with their core ranges
        Array[File]? normalized_chunk_vcfs = NormalizeChunk.output_vcf
        Array[File]? normalized_chunk_tbis = NormalizeChunk.output_vcf_tbi
        Array[String]? chunk_core_intervals = CutChunks.core_intervals

        # Panel from the reshaped VCF
        File? reshaped_normalized_vcf = ConcatChunksReshaped.output_vcf
        File? reshaped_normalized_vcf_tbi = IndexNormalizedVcfReshaped.vcf_tbi
        File? reshaped_bref3_out = RunBref3Reshaped.bref3_file
        File? reshaped_markers_out = ExtractMarkersReshaped.markers_file
        # Reshaped phased VCF before normalisation, and the pieces it was cut and pasted in
        File? reshaped_phased_vcf = ConcatReshaped.merged_vcf
        File? reshape_piece_plan = PlanPieces.plan

        # Ligated phased VCF, before normalisation
        File phased_vcf = ConcatVcfs.merged_vcf
        File? phased_vcf_tbi = IndexVcf.vcf_tbi
        # Empty when the run resumed from earlier phased shards
        Array[File] phased_logs = select_all(RunBeagle.phased_log)
        Array[File] beagle_gc_logs = select_all(RunBeagle.gc_log)
        # The shard plan: one row per shard with its interval, core, overlap and marker counts
        File shard_plan = PlanShards.plan
        Array[String] shard_core_intervals = shard_cores
        # One row per join: samples voting, flipped, tied and ambiguous
        File ligation_summary = ChainFlips.summary
        # Per-sample votes at each join, and the flips applied to each shard
        Array[File] ligation_votes = select_all(LigateVote.flips)
        Array[File] ligation_flips = ChainFlips.cumulative_flips
        # Phased shards as Beagle wrote them, overlaps included, in genomic order
        Array[File] phased_shard_vcfs = phased_shard
        # Unphased shard inputs to Beagle and (if requested) their indices
        Array[File] region_vcfs = shard_inputs
        Array[File]? region_vcf_tbis = IndexRegionVcf.vcf_tbi
    }
}

task PlanShards {
    input {
        File sites
        Array[String] region_names
        Array[String] region_intervals
        Array[File] region_maps
        Int shard_markers
        Float overlap_cm
        String prefix

        String machine_type = "c3d-standard-4"
        Int memory_gb = 16
        Int cpu = 4
        Int disk_size_gb = ceil(size(sites, "GB") * 2) + 20
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        NAMES=(~{sep=" " region_names})
        INTERVALS=(~{sep=" " region_intervals})
        MAPS=(~{sep=" " region_maps})
        if [ "${#NAMES[@]}" -eq 0 ]; then
            echo "No regions selected: set at least one run flag to true" >&2
            exit 1
        fi

        cat > plan_shards.py << 'PYEOF'
        #!/usr/bin/env python3
        # Plan the Beagle shards for each region of one chromosome.
        #
        # A region with at most SHARD_MARKERS markers is one shard. A longer region is cut
        # the way Beagle cuts its own windows: every shard holds SHARD_MARKERS markers, and
        # the next one starts OVERLAP_CM centimorgans before the previous one ends. Each
        # shard also gets a CORE range. The cores tile the region with no gaps or overlaps,
        # meeting at the marker in the middle of each overlap, so the phased shards can be
        # trimmed to their cores and joined by plain concatenation.
        #
        # No phase is matched across shards: where two cores meet, a sample's two
        # haplotypes may be in the opposite order on either side.
        #
        # Usage: plan_shards.py SITES SHARD_MARKERS OVERLAP_CM OUT_PREFIX NAME INTERVAL MAP [NAME INTERVAL MAP ...]
        #   SITES     marker positions of the VCF to be phased, plain or gzipped: either one
        #             position per line, or VCF-like lines with CHROM and POS first (a markers
        #             file works). Lines starting with '#' are skipped. Must be position-sorted.
        #   INTERVAL  chrom:start-end, 1-based inclusive
        #   MAP       PLINK map for that region (chrom, id, cM, bp)
        # Writes OUT_PREFIX.names.txt, .intervals.txt, .cores.txt, .regions.txt (one line per
        # shard, in genomic order) and OUT_PREFIX.plan.tsv.
        import bisect
        import gzip
        import sys
        from array import array


        def read_sites(path):
            pos = array("q")
            with open(path, "rb") as probe:
                gz = probe.read(2) == b"\x1f\x8b"
            opener = gzip.open if gz else open
            with opener(path, "rb") as f:
                for line in f:
                    if not line.strip() or line[:1] == b"#":
                        continue
                    fields = line.split(None, 2)
                    pos.append(int(fields[1] if len(fields) > 1 and not fields[0].isdigit() else fields[0]))
            for i in range(1, len(pos)):
                if pos[i] < pos[i - 1]:
                    raise SystemExit("%s is not sorted by position (line %d)" % (path, i + 1))
            return pos


        def read_map(path):
            bp, cm = [], []
            with open(path) as f:
                for line in f:
                    fields = line.split()
                    if len(fields) < 4:
                        continue
                    bp.append(int(fields[3]))
                    cm.append(float(fields[2]))
            if len(bp) < 2:
                raise SystemExit("genetic map %s has fewer than two rows" % path)
            order = sorted(range(len(bp)), key=bp.__getitem__)
            return [bp[i] for i in order], [cm[i] for i in order]


        def interpolate(positions, map_bp, map_cm):
            # cM at each position: linear between map rows, flat beyond the first and last row.
            # Both lists are sorted, so one pass over the map is enough.
            out = array("d")
            k, last = 0, len(map_bp) - 1
            for p in positions:
                while k < last and map_bp[k + 1] <= p:
                    k += 1
                if p <= map_bp[0]:
                    out.append(map_cm[0])
                elif k == last:
                    out.append(map_cm[last])
                else:
                    span = map_bp[k + 1] - map_bp[k]
                    out.append(map_cm[k] + (map_cm[k + 1] - map_cm[k]) * (p - map_bp[k]) / span)
            return out


        def plan_region(pos, cm, start, end, shard_markers, overlap_cm):
            # pos, cm: the region's markers. Returns [(first, last, core_start, core_end)] with
            # first/last as marker indices and the core as positions.
            n = len(pos)
            if n <= shard_markers:
                return [(0, n - 1, start, end)]
            shards = []
            i = 0
            while True:
                j = min(i + shard_markers, n) - 1
                # A shard is cut out by position, so it takes every record at its last position.
                # End it before a run of records sharing a position, to stay within the limit:
                # one marker over and Beagle would open a second window for the shard.
                while j < n - 1 and j > i and pos[j + 1] == pos[j]:
                    j -= 1
                shards.append([i, j])
                if j == n - 1:
                    break
                # last marker at least overlap_cm before the end of this shard
                nxt = max(i, bisect.bisect_right(cm, cm[j] - overlap_cm, i, j + 1) - 1)
                # keep whole positions together, and never start a shard at or after the cut
                while nxt > 0 and pos[nxt - 1] == pos[nxt]:
                    nxt -= 1
                if nxt - i < shard_markers // 10:
                    raise SystemExit(
                        "an overlap of %g cM covers %d of the %d markers of a shard near position %d: "
                        "raise the markers per shard or lower the overlap" % (overlap_cm, j - nxt + 1, shard_markers, pos[j]))
                i = nxt
            out = []
            core_start = start
            for k, (i, j) in enumerate(shards):
                if k == len(shards) - 1:
                    core_end = end
                else:
                    ni = shards[k + 1][0]
                    # last position of this core: the marker in the middle of the overlap
                    core_end = pos[(ni + j) // 2]
                    if not (pos[ni] <= core_end < pos[j]):
                        core_end = pos[ni]
                    if core_end < core_start or core_end >= pos[j]:
                        raise SystemExit("could not place a cut inside the overlap near position %d" % pos[j])
                out.append((i, j, core_start, core_end))
                core_start = core_end + 1
            return out


        def main():
            if len(sys.argv) < 8 or (len(sys.argv) - 5) % 3:
                raise SystemExit("usage: plan_shards.py SITES SHARD_MARKERS OVERLAP_CM OUT_PREFIX NAME INTERVAL MAP [...]")
            sites, shard_markers, overlap_cm, prefix = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
            regions = [sys.argv[k:k + 3] for k in range(5, len(sys.argv), 3)]
            if shard_markers < 1000:
                raise SystemExit("markers per shard must be at least 1000")
            all_pos = read_sites(sites)
            print("%d markers read from %s" % (len(all_pos), sites), file=sys.stderr)

            rows = []
            for name, interval, map_path in regions:
                chrom, span = interval.rsplit(":", 1)
                start, end = (int(x) for x in span.split("-"))
                lo, hi = bisect.bisect_left(all_pos, start), bisect.bisect_right(all_pos, end)
                pos = all_pos[lo:hi]
                if not len(pos):
                    raise SystemExit("region %s (%s) has no markers; set its run flag to false" % (name, interval))
                if len(pos) <= shard_markers:
                    cm = None
                    shards = plan_region(pos, None, start, end, shard_markers, overlap_cm)
                else:
                    cm = interpolate(pos, *read_map(map_path))
                    shards = plan_region(pos, cm, start, end, shard_markers, overlap_cm)
                for k, (i, j, core_start, core_end) in enumerate(shards):
                    first, last = k == 0, k == len(shards) - 1
                    shard_start = start if first else pos[i]
                    shard_end = end if last else pos[j]
                    n_core = bisect.bisect_right(pos, core_end) - bisect.bisect_left(pos, core_start)
                    overlap_next = "" if last else "%.3f" % (cm[j] - cm[shards[k + 1][0]])
                    rows.append({
                        "name": name if len(shards) == 1 else "%s_%02d" % (name, k),
                        "region": name,
                        "interval": "%s:%d-%d" % (chrom, shard_start, shard_end),
                        "core": "%s:%d-%d" % (chrom, core_start, core_end),
                        "markers": j - i + 1,
                        "core_markers": n_core,
                        "overlap_markers_with_next": "" if last else j - shards[k + 1][0] + 1,
                        "overlap_cm_with_next": overlap_next,
                        # the stretch this shard shares with the previous shard of its region
                        "overlap": "none" if first else "%s:%d-%d" % (chrom, pos[i], pos[shards[k - 1][1]]),
                    })
                print("%s: %d markers, %d shard(s)" % (name, len(pos), len(shards)), file=sys.stderr)

            for key in ("name", "interval", "core", "region", "overlap"):
                with open("%s.%ss.txt" % (prefix, key), "w") as f:
                    f.write("".join(r[key] + "\n" for r in rows))
            columns = list(rows[0])
            with open(prefix + ".plan.tsv", "w") as f:
                f.write("\t".join(columns) + "\n")
                for r in rows:
                    f.write("\t".join(str(r[c]) for c in columns) + "\n")
            sys.stderr.write(open(prefix + ".plan.tsv").read())


        if __name__ == "__main__":
            main()
        PYEOF

        args=()
        for i in "${!NAMES[@]}"; do
            args+=("${NAMES[$i]}" "${INTERVALS[$i]}" "${MAPS[$i]}")
        done

        python3 plan_shards.py ~{sites} ~{shard_markers} ~{overlap_cm} shards "${args[@]}"
        mv shards.plan.tsv ~{prefix}.shard_plan.tsv
    >>>

    output {
        Array[String] shard_names = read_lines("shards.names.txt")
        Array[String] shard_intervals = read_lines("shards.intervals.txt")
        Array[String] shard_cores = read_lines("shards.cores.txt")
        Array[String] shard_regions = read_lines("shards.regions.txt")
        Array[String] shard_overlaps = read_lines("shards.overlaps.txt")
        File plan = "~{prefix}.shard_plan.tsv"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task ExtractRegions {
    input {
        File input_vcf
        Array[String] region_names
        Array[String] region_intervals
        String prefix

        # Almost all of the work is copying bytes, so a small machine is enough
        String machine_type = "c3d-standard-4"
        Int memory_gb = 16
        Int cpu = 4
        # Input plus the extracted copies (about the input size again, plus the overlaps
        # between shards)
        Int disk_size_gb = ceil(size(input_vcf, "GB") * 2.5) + 50
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        NAMES=(~{sep=" " region_names})
        INTERVALS=(~{sep=" " region_intervals})
        if [ "${#NAMES[@]}" -eq 0 ]; then
            echo "No regions selected: set at least one run flag to true" >&2
            exit 1
        fi

        cat > bgzf_extract.py << 'PYEOF'
        #!/usr/bin/env python3
        # Extract position intervals from a position-sorted, single-chromosome BGZF VCF
        # by copying compressed blocks. No index is used. For each interval:
        #   1. binary-search the compressed file for the first record at or after the
        #      interval start, and the first record after the interval end
        #   2. write a fresh header, then copy every whole block between the two points
        #      byte for byte; only the two boundary blocks are decompressed and re-cut
        # Usage: bgzf_extract.py IN.vcf.bgz OUT1 chrom:start-end [OUT2 chrom:start-end ...]
        import struct
        import sys
        import zlib

        NL = bytes([10])
        TAB = bytes([9])
        MAGIC = bytes.fromhex("1f8b08040000000000ff060042430200")
        EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
        HEAD = 64            # bytes of each line needed to read CHROM and POS
        WINDOW = 256 * 1024  # stop bisecting when the search window is this small
        COPY = 16 * 1024 * 1024


        def read_block(f, off):
            # Return (data, next_off) for the block at off, or None if there is none.
            f.seek(off)
            hdr = f.read(18)
            if len(hdr) < 18 or hdr[:16] != MAGIC:
                return None
            size = struct.unpack("<H", hdr[16:18])[0] + 1
            raw = hdr + f.read(size - 18)
            if len(raw) < size:
                return None
            try:
                return zlib.decompress(raw, 31), off + size
            except zlib.error:
                return None


        def find_block(f, off, file_size):
            # Offset of the first real block starting at or after off (file_size if none).
            while off < file_size:
                f.seek(off)
                buf = f.read(WINDOW + 16)
                i = buf.find(MAGIC)
                while i != -1:
                    if read_block(f, off + i) is not None:
                        return off + i
                    i = buf.find(MAGIC, i + 1)
                if len(buf) < WINDOW + 16:
                    break
                off += WINDOW
            return file_size


        def line_starts(f, off, file_size):
            # Yield (block_off, intra, head) for every line that starts at or after the
            # first newline found from block offset off. head holds the line's first bytes.
            pending = None
            off = find_block(f, off, file_size)
            while off < file_size:
                blk = read_block(f, off)
                if blk is None:
                    raise SystemExit("corrupt BGZF block at offset %d" % off)
                data, next_off = blk
                if pending is not None:
                    pending[2] += data[:HEAD - len(pending[2])]
                    if len(pending[2]) >= HEAD or NL in pending[2]:
                        yield pending[0], pending[1], bytes(pending[2])
                        pending = None
                i = 0
                while True:
                    j = data.find(NL, i)
                    if j == -1:
                        break
                    s = j + 1
                    if s == len(data):
                        pending = [next_off, 0, bytearray()]
                    else:
                        head = data[s:s + HEAD]
                        if len(head) >= HEAD or NL in head:
                            yield off, s, head
                        else:
                            pending = [off, s, bytearray(head)]
                    i = s
                off = next_off


        def line_pos(head, chrom):
            # -1 for header lines, else POS. The file must hold a single chromosome.
            if head[:1] == b"#":
                return -1
            fields = head.split(TAB)
            if len(fields) < 3:
                raise SystemExit("cannot read POS from line starting %r" % head[:40])
            if fields[0].decode() != chrom:
                raise SystemExit("found contig %s, expected only %s" % (fields[0].decode(), chrom))
            return int(fields[1])


        def split_point(f, file_size, chrom, boundary):
            # (block_off, intra, pos) of the first record with POS >= boundary,
            # or (file_size, 0, None) if there is none.
            lo, hi = 0, file_size
            while hi - lo > WINDOW:
                mid = (lo + hi) // 2
                first = next(line_starts(f, mid, file_size), None)
                if first is None or line_pos(first[2], chrom) >= boundary:
                    hi = mid
                else:
                    lo = mid
            for block_off, intra, head in line_starts(f, lo, file_size):
                pos = line_pos(head, chrom)
                if pos >= boundary:
                    return block_off, intra, pos
            return file_size, 0, None


        def write_blocks(out, data):
            for i in range(0, len(data), 60000):
                chunk = data[i:i + 60000]
                comp = zlib.compressobj(6, zlib.DEFLATED, -15)
                body = comp.compress(chunk) + comp.flush()
                out.write(MAGIC + struct.pack("<H", len(body) + 25) + body
                          + struct.pack("<II", zlib.crc32(chunk), len(chunk)))


        def copy_raw(f, out, start, end):
            f.seek(start)
            left = end - start
            while left > 0:
                buf = f.read(min(COPY, left))
                if not buf:
                    raise SystemExit("unexpected end of file while copying")
                out.write(buf)
                left -= len(buf)


        def main():
            path = sys.argv[1]
            jobs = sys.argv[2:]
            if not jobs or len(jobs) % 2:
                raise SystemExit(__doc__ or "usage: IN OUT interval [OUT interval ...]")
            with open(path, "rb") as f:
                file_size = f.seek(0, 2)
                # A trailing empty EOF block is not data: never copy it
                data_end = file_size
                if file_size >= 28:
                    f.seek(file_size - 28)
                    if f.read(28) == EOF_BLOCK:
                        data_end = file_size - 28

                # Header = everything before the first record
                chrom0 = jobs[1].split(":")[0]
                h_block, h_intra, _ = split_point(f, data_end, chrom0, 0)
                header = bytearray()
                off = 0
                while off < h_block:
                    data, off = read_block(f, off)
                    header += data
                if h_intra:
                    header += read_block(f, h_block)[0][:h_intra]

                failed = False
                for k in range(0, len(jobs), 2):
                    out_path, interval = jobs[k], jobs[k + 1]
                    chrom, rng = interval.split(":")
                    start, end = (int(x) for x in rng.split("-"))
                    a_block, a_intra, a_pos = split_point(f, data_end, chrom, start)
                    b_block, b_intra, _ = split_point(f, data_end, chrom, end + 1)
                    if (a_block, a_intra) == (b_block, b_intra):
                        print("%s: no records in %s" % (out_path, interval), file=sys.stderr)
                        failed = True
                        continue
                    with open(out_path, "wb") as out:
                        write_blocks(out, bytes(header))
                        if a_block == b_block:
                            write_blocks(out, read_block(f, a_block)[0][a_intra:b_intra])
                        else:
                            raw_start = a_block
                            if a_intra:
                                data, raw_start = read_block(f, a_block)
                                write_blocks(out, data[a_intra:])
                            copy_raw(f, out, raw_start, b_block)
                            if b_intra:
                                write_blocks(out, read_block(f, b_block)[0][:b_intra])
                        out.write(EOF_BLOCK)
                    print("%s: %s, first record at %d, %d compressed bytes copied"
                          % (out_path, interval, a_pos, max(0, b_block - a_block)), file=sys.stderr)
                if failed:
                    raise SystemExit("a selected region or shard has no records; for a region, set its run flag to false")


        if __name__ == "__main__":
            main()
        PYEOF

        args=()
        for i in "${!NAMES[@]}"; do
            # Zero-padded index keeps the outputs in region order
            out=$(printf 'region_%03d.%s.%s.vcf.gz' "$i" "~{prefix}" "${NAMES[$i]}")
            args+=("$out" "${INTERVALS[$i]}")
        done

        # Fails if a selected region has no records
        python3 bgzf_extract.py ~{input_vcf} "${args[@]}"
        ls -l region_*.vcf.gz
    >>>

    output {
        # glob returns files in name order, which the zero-padded index makes region order
        Array[File] region_vcfs = glob("region_*.vcf.gz")
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task RunBeagle {
    input {
        File input_vcf
        File beagle_jar
        File plink_map
        String prefix
        Int window_markers

        String machine_type = "c2d-highmem-112"
        Int memory_gb = 896
        Int cpu = 112
        Int disk_size_gb = ceil(size(input_vcf, "GB") * 3) + 50
        String disk_type = "SSD"
        # Heap as a percentage of the VM's actual RAM. The remainder covers JVM
        # off-heap memory (GC structures, thread stacks, buffers) and the OS.
        Int java_heap_percent = 85
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        echo "Running Beagle on ~{prefix}..."
        free -g || true
        # The GC log records heap use after each collection, which shows how
        # much memory this region really needs (for right-sizing the machine).
        java -ea -XX:MaxRAMPercentage=~{java_heap_percent} \
            -Xlog:gc:file=~{prefix}.gc.log \
            -jar ~{beagle_jar} \
            gt=~{input_vcf} \
            map=~{plink_map} \
            out=~{prefix} \
            nthreads=~{cpu} \
            window-markers=~{window_markers}
    >>>

    output {
        File phased_vcf = "~{prefix}.vcf.gz"
        File phased_log = "~{prefix}.log"
        File gc_log = "~{prefix}.gc.log"
    }

    runtime {
        # jre:17-debian as pushed on 14 Dec 2026, pinned by digest: the tag is rebuilt on a
        # schedule, and a new digest makes every call with this image miss the call cache
        docker: "us.gcr.io/broad-dsp-gcr-public/base/jre@sha256:cb2424e740ce2ee3c52950386d28cad3218f5d4fedf78bfeecf064d8cde96585"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task ConcatVcfs {
    input {
        Array[File] phased_vcfs
        String out_prefix
        Boolean naive = true

        String machine_type = "c3d-standard-4"
        Int memory_gb = 16
        Int cpu = 4
        Int disk_size_gb = ceil(size(phased_vcfs, "GB") * 2) + 50
        # Persistent SSD: the local SSD of the -lssd machine types was not
        # usable as the Cromwell work disk (tasks ran out of disk)
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        if [ "~{naive}" = "true" ]; then
            echo "Concatenating phased regions (naive block copy)..."
            bcftools concat --naive -o ~{out_prefix}.vcf.gz ~{sep=" " phased_vcfs}
        else
            echo "Concatenating phased regions (full parse)..."
            bcftools concat --threads ~{cpu} -O z -o ~{out_prefix}.vcf.gz ~{sep=" " phased_vcfs}
        fi
    >>>

    output {
        File merged_vcf = "~{out_prefix}.vcf.gz"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task RunBref3 {
    input {
        File phased_vcf
        File bref3_jar
        String chrom
        String prefix

        String machine_type = "c3d-highmem-8"
        Int memory_gb = 64
        Int cpu = 8
        Int disk_size_gb = ceil(size(phased_vcf, "GB") * 2) + 20
        String disk_type = "SSD"
        Int java_heap_percent = 85
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        echo "Generating bref3 for ~{chrom}..."
        java -ea -XX:MaxRAMPercentage=~{java_heap_percent} -jar ~{bref3_jar} ~{phased_vcf} > ~{chrom}.~{prefix}.bref3
    >>>

    output {
        File bref3_file = "~{chrom}.~{prefix}.bref3"
    }

    runtime {
        # jre:17-debian as pushed on 14 Dec 2026, pinned by digest: the tag is rebuilt on a
        # schedule, and a new digest makes every call with this image miss the call cache
        docker: "us.gcr.io/broad-dsp-gcr-public/base/jre@sha256:cb2424e740ce2ee3c52950386d28cad3218f5d4fedf78bfeecf064d8cde96585"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task ExtractMarkers {
    input {
        File phased_vcf
        String chrom
        String prefix

        String machine_type = "c3d-standard-16"
        Int memory_gb = 64
        Int cpu = 16
        # Persistent SSD read speed grows with disk size, and this task is
        # limited by how fast it can read, so the disk is deliberately large
        Int disk_size_gb = ceil(size(phased_vcf, "GB") * 1.2) + 500
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        cat > extract_markers.py << 'PYEOF'
        #!/usr/bin/env python3
        # Write the first 9 columns of every line of a BGZF VCF (minus ##contig lines),
        # i.e. the output of: bgzip -dc IN | cut -f1-9 | grep -v '^##contig' | bgzip
        # The compressed file is cut into byte ranges that are scanned in parallel.
        # BGZF blocks are independent, so each worker can start mid-file; it reads only
        # the first 9 fields of each line and never splits the genotype columns.
        # Usage: extract_markers.py IN.vcf.gz OUT.gz NPROC [PIECE_BYTES]
        import multiprocessing
        import struct
        import sys
        import zlib

        NL = bytes([10])
        TAB = bytes([9])
        MAGIC = bytes.fromhex("1f8b08040000000000ff060042430200")
        EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
        SCAN = 256 * 1024
        NFIELDS = 9


        def read_block(f, off):
            f.seek(off)
            hdr = f.read(18)
            if len(hdr) < 18 or hdr[:16] != MAGIC:
                return None
            size = struct.unpack("<H", hdr[16:18])[0] + 1
            raw = hdr + f.read(size - 18)
            if len(raw) < size:
                return None
            try:
                return zlib.decompress(raw, 31), off + size
            except zlib.error:
                return None


        def find_block(f, off, end):
            # Offset of the first real block starting at or after off (end if none).
            while off < end:
                f.seek(off)
                buf = f.read(SCAN + 16)
                i = buf.find(MAGIC)
                while i != -1:
                    if off + i >= end:
                        return end
                    if read_block(f, off + i) is not None:
                        return off + i
                    i = buf.find(MAGIC, i + 1)
                if len(buf) < SCAN + 16:
                    break
                off += SCAN
            return end


        def feed(buf, ntabs, data, i):
            # Append to buf the part of data (from i) that belongs to the line's first
            # NFIELDS fields. Returns (done, next_index, ntabs). When the line ends
            # first, next_index points AT its newline.
            start = i
            while True:
                n = data.find(NL, i)
                t = data.find(TAB, i, n if n != -1 else len(data))
                if t == -1:
                    if n == -1:
                        buf += data[start:]
                        return False, len(data), ntabs
                    buf += data[start:n]
                    return True, n, ntabs
                ntabs += 1
                if ntabs == NFIELDS:
                    buf += data[start:t]
                    return True, t + 1, ntabs
                i = t + 1


        def scan_piece(args):
            # A line belongs to the piece whose blocks contain the newline before it
            # (the first line of the file belongs to the first piece).
            path, start, end, data_end = args
            out = bytearray()

            def emit(buf):
                if buf[:8] != b"##contig":
                    out.extend(buf)
                    out.extend(NL)

            with open(path, "rb") as f:
                off = find_block(f, start, data_end)
                buf, ntabs = (bytearray(), 0) if start == 0 else (None, 0)
                while off < data_end:
                    in_range = off < end
                    if not in_range and buf is None:
                        break
                    blk = read_block(f, off)
                    if blk is None:
                        raise RuntimeError("corrupt BGZF block at offset %d" % off)
                    data, off = blk
                    i = 0
                    if buf is not None:
                        done, i, ntabs = feed(buf, ntabs, data, 0)
                        if not done:
                            continue
                        emit(buf)
                        buf = None
                    while in_range:
                        j = data.find(NL, i)
                        if j == -1:
                            break
                        buf, ntabs = bytearray(), 0
                        done, i, ntabs = feed(buf, ntabs, data, j + 1)
                        if not done:
                            break
                        emit(buf)
                        buf = None
                if buf:
                    emit(buf)      # last line of the file had no trailing newline
            return bytes(out)


        class BgzfWriter:
            def __init__(self, path):
                self.out = open(path, "wb")
                self.buf = bytearray()

            def _block(self, chunk):
                comp = zlib.compressobj(6, zlib.DEFLATED, -15)
                body = comp.compress(chunk) + comp.flush()
                self.out.write(MAGIC + struct.pack("<H", len(body) + 25) + body
                               + struct.pack("<II", zlib.crc32(chunk), len(chunk)))

            def write(self, data):
                self.buf += data
                while len(self.buf) >= 60000:
                    self._block(bytes(self.buf[:60000]))
                    del self.buf[:60000]

            def close(self):
                if self.buf:
                    self._block(bytes(self.buf))
                self.out.write(EOF_BLOCK)
                self.out.close()


        def main():
            path, out_path, nproc = sys.argv[1], sys.argv[2], int(sys.argv[3])
            piece = int(sys.argv[4]) if len(sys.argv) > 4 else 32 * 1024 * 1024
            with open(path, "rb") as f:
                data_end = f.seek(0, 2)
                if data_end >= 28:
                    f.seek(data_end - 28)
                    if f.read(28) == EOF_BLOCK:
                        data_end -= 28
            pieces = [(path, s, min(s + piece, data_end), data_end) for s in range(0, data_end, piece)]
            writer = BgzfWriter(out_path)
            n_lines = 0
            with multiprocessing.Pool(nproc) as pool:
                for k, text in enumerate(pool.imap(scan_piece, pieces)):
                    writer.write(text)
                    n_lines += text.count(NL)
                    if k % 50 == 0:
                        print("piece %d of %d done" % (k + 1, len(pieces)), file=sys.stderr, flush=True)
            writer.close()
            print("%d lines written to %s" % (n_lines, out_path), file=sys.stderr)


        if __name__ == "__main__":
            main()
        PYEOF

        echo "Extracting markers for ~{chrom} with ~{cpu} processes..."
        # Same output as: bgzip -dc | cut -f1-9 | grep -v '^##contig' | bgzip
        python3 extract_markers.py ~{phased_vcf} ~{chrom}.~{prefix}.markers.gz ~{cpu}
    >>>

    output {
        File markers_file = "~{chrom}.~{prefix}.markers.gz"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task IndexVcf {
    input {
        File vcf

        String machine_type = "c3d-standard-8"
        Int memory_gb = 32
        Int cpu = 8
        Int disk_size_gb = ceil(size(vcf, "GB") * 2) + 20
        # Persistent SSD: the local SSD of the -lssd machine types was not
        # usable as the Cromwell work disk (tasks ran out of disk)
        String disk_type = "SSD"
        Int preemptibles
    }

    # The index is named after the VCF, so it can sit next to it later
    String vcf_name = basename(vcf)

    command <<<
        set -euo pipefail

        ln -s ~{vcf} ~{vcf_name}

        echo "Indexing ~{vcf_name} using ~{cpu} threads..."
        bcftools index --tbi --threads ~{cpu - 1} ~{vcf_name}
    >>>

    output {
        File vcf_tbi = "~{vcf_name}.tbi"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task CutChunks {
    input {
        File input_vcf
        File ref_fasta_index
        Int num_chunks
        Int pad_bp

        String machine_type = "c3d-standard-4"
        Int memory_gb = 16
        Int cpu = 4
        # Input plus the chunks (about the input size again). The extra space
        # also raises the disk's read and write speed, which is the limit here.
        Int disk_size_gb = ceil(size(input_vcf, "GB") * 2.5) + 200
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        cat > bgzf_chunk.py << 'PYEOF'
        #!/usr/bin/env python3
        # Cut a position-sorted, single-chromosome BGZF VCF into chunks of roughly equal
        # compressed size by copying compressed blocks. Nothing is parsed or recompressed
        # except the header and the two blocks at each chunk's edges.
        #
        # Each chunk has a CORE position range; the cores tile the chromosome with no
        # gaps or overlaps. The chunk file also carries PAD extra bases of records on
        # each side, so that records which move during normalisation can be assigned
        # afterwards to the core their final position falls in.
        #
        # Usage: bgzf_chunk.py IN.vcf.gz REF.fa.fai N_CHUNKS PAD
        # Writes chunk_0000.vcf.gz ... and core_intervals.txt (one chrom:start-end per chunk).
        import struct
        import sys
        import zlib

        NL = bytes([10])
        TAB = bytes([9])
        MAGIC = bytes.fromhex("1f8b08040000000000ff060042430200")
        EOF_BLOCK = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
        HEAD = 64            # bytes of each line needed to read CHROM and POS
        WINDOW = 256 * 1024  # stop bisecting when the search window is this small
        COPY = 16 * 1024 * 1024


        def read_block(f, off):
            # Return (data, next_off) for the block at off, or None if there is none.
            f.seek(off)
            hdr = f.read(18)
            if len(hdr) < 18 or hdr[:16] != MAGIC:
                return None
            size = struct.unpack("<H", hdr[16:18])[0] + 1
            raw = hdr + f.read(size - 18)
            if len(raw) < size:
                return None
            try:
                return zlib.decompress(raw, 31), off + size
            except zlib.error:
                return None


        def find_block(f, off, file_size):
            # Offset of the first real block starting at or after off (file_size if none).
            while off < file_size:
                f.seek(off)
                buf = f.read(WINDOW + 16)
                i = buf.find(MAGIC)
                while i != -1:
                    if read_block(f, off + i) is not None:
                        return off + i
                    i = buf.find(MAGIC, i + 1)
                if len(buf) < WINDOW + 16:
                    break
                off += WINDOW
            return file_size


        def line_starts(f, off, file_size):
            # Yield (block_off, intra, head) for every line that starts at or after the
            # first newline found from block offset off. head holds the line's first bytes.
            pending = None
            off = find_block(f, off, file_size)
            while off < file_size:
                blk = read_block(f, off)
                if blk is None:
                    raise SystemExit("corrupt BGZF block at offset %d" % off)
                data, next_off = blk
                if pending is not None:
                    pending[2] += data[:HEAD - len(pending[2])]
                    if len(pending[2]) >= HEAD or NL in pending[2]:
                        yield pending[0], pending[1], bytes(pending[2])
                        pending = None
                i = 0
                while True:
                    j = data.find(NL, i)
                    if j == -1:
                        break
                    s = j + 1
                    if s == len(data):
                        pending = [next_off, 0, bytearray()]
                    else:
                        head = data[s:s + HEAD]
                        if len(head) >= HEAD or NL in head:
                            yield off, s, head
                        else:
                            pending = [off, s, bytearray(head)]
                    i = s
                off = next_off


        def line_pos(head, chrom):
            # -1 for header lines, else POS. The file must hold a single chromosome.
            if head[:1] == b"#":
                return -1
            fields = head.split(TAB)
            if len(fields) < 3:
                raise SystemExit("cannot read POS from line starting %r" % head[:40])
            if fields[0].decode() != chrom:
                raise SystemExit("found contig %s, expected only %s" % (fields[0].decode(), chrom))
            return int(fields[1])


        def split_point(f, file_size, chrom, boundary):
            # (block_off, intra, pos) of the first record with POS >= boundary,
            # or (file_size, 0, None) if there is none.
            lo, hi = 0, file_size
            while hi - lo > WINDOW:
                mid = (lo + hi) // 2
                first = next(line_starts(f, mid, file_size), None)
                if first is None or line_pos(first[2], chrom) >= boundary:
                    hi = mid
                else:
                    lo = mid
            for block_off, intra, head in line_starts(f, lo, file_size):
                pos = line_pos(head, chrom)
                if pos >= boundary:
                    return block_off, intra, pos
            return file_size, 0, None


        def write_blocks(out, data):
            for i in range(0, len(data), 60000):
                chunk = data[i:i + 60000]
                comp = zlib.compressobj(6, zlib.DEFLATED, -15)
                body = comp.compress(chunk) + comp.flush()
                out.write(MAGIC + struct.pack("<H", len(body) + 25) + body
                          + struct.pack("<II", zlib.crc32(chunk), len(chunk)))


        def copy_raw(f, out, start, end):
            f.seek(start)
            left = end - start
            while left > 0:
                buf = f.read(min(COPY, left))
                if not buf:
                    raise SystemExit("unexpected end of file while copying")
                out.write(buf)
                left -= len(buf)


        MAX_POS = 536870911   # largest coordinate a tabix index can hold


        def main():
            path, fai, n_chunks, pad = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
            with open(path, "rb") as f:
                file_size = f.seek(0, 2)
                data_end = file_size
                if file_size >= 28:
                    f.seek(file_size - 28)
                    if f.read(28) == EOF_BLOCK:
                        data_end = file_size - 28

                # First record, and the header that precedes it
                first = None
                for block_off, intra, head_bytes in line_starts(f, 0, data_end):
                    if head_bytes[:1] != b"#":
                        first = (block_off, intra, head_bytes)
                        break
                if first is None:
                    raise SystemExit("no records in " + path)
                chrom = first[2].split(TAB)[0].decode()
                first_pos = line_pos(first[2], chrom)
                header = bytearray()
                off = 0
                while off < first[0]:
                    data, off = read_block(f, off)
                    header += data
                if first[1]:
                    header += read_block(f, first[0])[0][:first[1]]

                # bcftools needs the contig declared before it can write BCF
                if ("##contig=<ID=" + chrom + ",").encode() not in header and ("##contig=<ID=" + chrom + ">").encode() not in header:
                    length = None
                    with open(fai) as fh:
                        for line in fh:
                            fields = line.split(TAB.decode())
                            if fields[0] == chrom:
                                length = int(fields[1])
                    if length is None:
                        raise SystemExit("contig %s not found in %s" % (chrom, fai))
                    contig = ("##contig=<ID=%s,length=%d>" % (chrom, length)).encode() + NL
                    cut = header.rfind(b"#CHROM")
                    header[cut:cut] = contig
                    print("added header line: " + contig.decode().strip(), file=sys.stderr)

                # Core boundaries: the position of the first record found after each
                # evenly spaced byte offset. Boundaries are positions, so records that
                # share a position always stay in the same core.
                bounds = [1]
                span = data_end - first[0]
                for k in range(1, n_chunks):
                    probe = next(line_starts(f, first[0] + span * k // n_chunks, data_end), None)
                    if probe is None:
                        break
                    pos = line_pos(probe[2], chrom)
                    if pos > bounds[-1] and pos > first_pos:
                        bounds.append(pos)
                bounds.append(MAX_POS + 1)

                with open("core_intervals.txt", "w") as listing:
                    for k in range(len(bounds) - 1):
                        core_start, core_end = bounds[k], bounds[k + 1] - 1
                        a_block, a_intra, a_pos = split_point(f, data_end, chrom, max(1, core_start - pad))
                        b_block, b_intra, _ = split_point(f, data_end, chrom, core_end + pad + 1)
                        out_path = "chunk_%04d.vcf.gz" % k
                        with open(out_path, "wb") as out:
                            write_blocks(out, bytes(header))
                            if a_block == b_block:
                                if b_intra > a_intra:
                                    write_blocks(out, read_block(f, a_block)[0][a_intra:b_intra])
                            else:
                                raw_start = a_block
                                if a_intra:
                                    data, raw_start = read_block(f, a_block)
                                    write_blocks(out, data[a_intra:])
                                copy_raw(f, out, raw_start, b_block)
                                if b_intra:
                                    write_blocks(out, read_block(f, b_block)[0][:b_intra])
                            out.write(EOF_BLOCK)
                        listing.write("%s:%d-%d%s" % (chrom, core_start, core_end, NL.decode()))
                        print("%s: core %s:%d-%d, %d compressed bytes copied"
                              % (out_path, chrom, core_start, core_end, max(0, b_block - a_block)), file=sys.stderr)
                print("%d chunks written" % (len(bounds) - 1), file=sys.stderr)


        if __name__ == "__main__":
            main()
        PYEOF

        python3 bgzf_chunk.py ~{input_vcf} ~{ref_fasta_index} ~{num_chunks} ~{pad_bp}
        ls -l chunk_*.vcf.gz
        cat core_intervals.txt
    >>>

    output {
        # glob returns files in name order, which matches the order of core_intervals.txt
        Array[File] chunk_vcfs = glob("chunk_*.vcf.gz")
        Array[String] core_intervals = read_lines("core_intervals.txt")
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task NormalizeChunk {
    input {
        File chunk_vcf
        String core_interval
        File ref_fasta
        File ref_fasta_index
        String output_basename

        String machine_type = "c3d-standard-8"
        Int memory_gb = 32
        Int cpu = 8
        Int disk_size_gb = ceil(size(chunk_vcf, "GB") * 3 + size(ref_fasta, "GB")) + 30
        String disk_type = "SSD"
        Int preemptibles
    }

    String out_name = output_basename + "." + basename(chunk_vcf, ".vcf.gz") + ".norm.vcf.gz"

    command <<<
        set -euo pipefail

        # bcftools needs the .fai next to the FASTA
        ln -s ~{ref_fasta} ref.fa
        ln -s ~{ref_fasta_index} ref.fa.fai

        # One pass. Uncompressed BCF (-Ou) between the steps means the genotypes
        # are parsed from text once and written as text once.
        #   1. split multiallelic sites
        #   2. left-align against the reference, then drop exact duplicates
        #   3. keep PASS records whose final POS is inside this chunk's core,
        #      compressing with threads and writing the index at the same time
        bcftools norm -m - -Ou --threads 2 ~{chunk_vcf} \
            | bcftools norm -f ref.fa --rm-dup exact -Ou \
            | bcftools view -t ~{core_interval} --targets-overlap 0 -f PASS,. \
                -Oz --threads ~{cpu - 4} --write-index=tbi -o ~{out_name}
    >>>

    output {
        File output_vcf = "~{out_name}"
        File output_vcf_tbi = "~{out_name}.tbi"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

task ConcatChunks {
    input {
        Array[File] vcfs
        String output_vcf_name

        String machine_type = "c3d-standard-4"
        Int memory_gb = 16
        Int cpu = 4
        Int disk_size_gb = ceil(size(vcfs, "GB") * 2.2) + 200
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        # Block copy: the chunks are already trimmed, ordered and non-overlapping
        bcftools concat --naive --file-list ~{write_lines(vcfs)} -o ~{output_vcf_name}
    >>>

    output {
        File output_vcf = "~{output_vcf_name}"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

# Check phased shards handed in for a resumed run: one per planned shard, each
# named for its shard. Only the paths are looked at; nothing is copied.
task CheckResumeShards {
    input {
        Array[String] shard_vcfs
        Array[String] shard_names
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        VCFS=(~{sep=" " shard_vcfs})
        NAMES=(~{sep=" " shard_names})
        if [ "${#VCFS[@]}" -ne "${#NAMES[@]}" ]; then
            echo "resume_phased_shard_vcfs has ${#VCFS[@]} files but the plan has ${#NAMES[@]} shards: ${NAMES[*]}" >&2
            exit 1
        fi
        for i in "${!NAMES[@]}"; do
            base=$(basename "${VCFS[$i]}")
            case "$base" in
                *".${NAMES[$i]}.vcf.gz") ;;
                *) echo "resume_phased_shard_vcfs[$i] is $base, expected a file ending in .${NAMES[$i]}.vcf.gz" >&2
                   exit 1 ;;
            esac
        done
        echo "${#NAMES[@]} phased shards match the plan" >&2
        echo true > ok.txt
    >>>

    output {
        Boolean ok = read_boolean("ok.txt")
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        memory: "2 GB"
        cpu: 1
        disks: "local-disk 10 SSD"
        preemptible: preemptibles
    }
}

# ---------------------------------------------------------------------------
# Ligation
# ---------------------------------------------------------------------------

# Compare the two phasings of the stretch that two adjacent shards share and
# decide, per sample, whether the later shard has the two haplotypes swapped.
task LigateVote {
    input {
        File prev_vcf
        File next_vcf
        File ligate_jar
        String prefix

        String machine_type = "c3d-standard-16"
        Int memory_gb = 64
        Int cpu = 16
        Int java_heap_percent = 80
        Int disk_size_gb = ceil(size(prev_vcf, "GB") + size(next_vcf, "GB")) + 50
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        java -XX:MaxRAMPercentage=~{java_heap_percent} -jar ~{ligate_jar} vote \
            prev=~{prev_vcf} next=~{next_vcf} out=~{prefix}.votes.tsv
    >>>

    output {
        File flips = "~{prefix}.votes.tsv"
    }

    runtime {
        # jre:17-debian as pushed on 14 Dec 2026, pinned by digest: the tag is rebuilt on a
        # schedule, and a new digest makes every call with this image miss the call cache
        docker: "us.gcr.io/broad-dsp-gcr-public/base/jre@sha256:cb2424e740ce2ee3c52950386d28cad3218f5d4fedf78bfeecf064d8cde96585"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

# Turn the per-join votes into the flips to apply to each shard: within a region,
# the flips of every join up to a shard are combined (a sample flipped twice is
# back in its original order). The first shard of a region gets an empty file.
task ChainFlips {
    input {
        Array[File] votes
        Array[String] shard_names
        Array[String] shard_overlaps
        String prefix

        Int memory_gb = 8
        Int cpu = 2
        Int disk_size_gb = ceil(size(votes, "GB") * 3) + 20
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        cat > chain_flips.py << 'PYEOF'
        import sys

        names = open(sys.argv[1]).read().split()
        overlaps = open(sys.argv[2]).read().split()
        votes = sys.argv[4:]
        if len(names) != len(overlaps):
            raise SystemExit("shard names and overlaps differ in length")
        n_joins = sum(o != "none" for o in overlaps)
        if n_joins != len(votes):
            raise SystemExit("%d joins but %d vote files" % (n_joins, len(votes)))

        summary = ["shard\toverlap\tsamples\tvoting\tflipped\tfraction_flipped\ttied\tambiguous\tflipped_after_this_join"]
        ids = cum = None
        v = 0
        for k, name in enumerate(names):
            out = "cum_%03d.tsv" % k
            if overlaps[k] == "none":          # first shard of a region
                cum = None
                open(out, "w").close()
                continue
            rows = [l.rstrip("\n").split("\t") for l in open(votes[v]) if l.strip() and not l.startswith("#")]
            v += 1
            these = [r[0] for r in rows]
            if ids is None:
                ids = these
            elif these != ids:
                raise SystemExit("%s: samples differ from the earlier vote files" % name)
            flip = [r[3] == "1" for r in rows]
            same = [int(r[1]) for r in rows]
            swapped = [int(r[2]) for r in rows]
            voting = sum(1 for a, b in zip(same, swapped) if a + b)
            tied = sum(1 for a, b in zip(same, swapped) if a + b and a == b)
            # a clear call has nearly all votes on one side
            ambiguous = sum(1 for a, b in zip(same, swapped) if a + b and min(a, b) > 0.2 * (a + b))
            if cum is None:
                cum = [False] * len(rows)
            cum = [a != b for a, b in zip(cum, flip)]
            with open(out, "w") as f:
                f.write("#sample\tsame\tswapped\tflip\n")
                for s, c in zip(ids, cum):
                    f.write("%s\t0\t0\t%d\n" % (s, c))
            summary.append("%s\t%s\t%d\t%d\t%d\t%.4f\t%d\t%d\t%d" % (
                name, overlaps[k], len(rows), voting, sum(flip), sum(flip) / voting if voting else 0.0,
                tied, ambiguous, sum(cum)))
        with open(sys.argv[3], "w") as f:
            f.write("\n".join(summary) + "\n")
        sys.stderr.write("\n".join(summary) + "\n")
        PYEOF

        VOTES=(~{sep=" " votes})
        python3 chain_flips.py ~{write_lines(shard_names)} ~{write_lines(shard_overlaps)} \
            ~{prefix}.ligation_summary.tsv ${VOTES[@]+"${VOTES[@]}"}
    >>>

    output {
        # One file per shard, in shard order; empty for the first shard of a region
        Array[File] cumulative_flips = glob("cum_*.tsv")
        File summary = "~{prefix}.ligation_summary.tsv"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " SSD"
        preemptible: preemptibles
    }
}

# Write a phased shard's core range, with the two haplotypes of the flagged
# samples exchanged. Every shard goes through this, flagged samples or not, so
# that all cores share one header and can be block-concatenated.
task LigateApply {
    input {
        File phased_vcf
        File flips
        String core            # chrom:start-end
        File ligate_jar
        File ref_fasta_index
        String chrom
        String prefix

        String machine_type = "c3d-standard-30"
        Int memory_gb = 120
        Int cpu = 30
        Int java_heap_percent = 80
        Int disk_size_gb = ceil(size(phased_vcf, "GB") * 2.5) + 50
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        CORE="~{core}"
        RANGE="${CORE##*:}"
        START="${RANGE%-*}"
        END="${RANGE#*-}"

        # bcftools needs the contig declared before it can write BCF downstream
        LENGTH=""
        while IFS=$'\t' read -r name len rest; do
            if [ "$name" = "~{chrom}" ]; then LENGTH="$len"; fi
        done < ~{ref_fasta_index}
        if [ -z "$LENGTH" ]; then
            echo "contig ~{chrom} not found in ~{ref_fasta_index}" >&2
            exit 1
        fi

        FLIPS=()
        if [ -s ~{flips} ]; then
            FLIPS=("flips=~{flips}")
        fi

        java -XX:MaxRAMPercentage=~{java_heap_percent} -jar ~{ligate_jar} apply \
            in=~{phased_vcf} out=~{prefix}.vcf.gz start="$START" end="$END" \
            meta="##contig=<ID=~{chrom},length=$LENGTH>" count=n_records.txt \
            ${FLIPS[@]+"${FLIPS[@]}"}

        if [ "$(cat n_records.txt)" -eq 0 ]; then
            echo "no records in core ~{core}" >&2
            exit 1
        fi
    >>>

    output {
        File core_vcf = "~{prefix}.vcf.gz"
        Int n_records = read_int("n_records.txt")
    }

    runtime {
        # jre:17-debian as pushed on 14 Dec 2026, pinned by digest: the tag is rebuilt on a
        # schedule, and a new digest makes every call with this image miss the call cache
        docker: "us.gcr.io/broad-dsp-gcr-public/base/jre@sha256:cb2424e740ce2ee3c52950386d28cad3218f5d4fedf78bfeecf064d8cde96585"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

# ---------------------------------------------------------------------------
# Reshape
# ---------------------------------------------------------------------------

# Cut each shard core into pieces of at most piece_markers sites (plan_pieces.py).
task PlanPieces {
    input {
        File sites
        Int piece_markers
        Array[String] shard_names
        Array[String] shard_cores
        Array[String] shard_regions
        String prefix

        Int memory_gb = 16
        Int cpu = 2
        Int disk_size_gb = ceil(size(sites, "GB") * 2) + 20
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        cat > plan_pieces.py << 'PYEOF'
        #!/usr/bin/env python3
        # Cut each shard core into pieces of at most PIECE_MARKERS sites, for the Reshape
        # cut-and-paste steps. Pieces tile their core exactly: the first starts at the core's
        # start, the last ends at its end, and each ends at a site position with the next one
        # starting one base later. Sites at the same position always stay together.
        #
        # Usage: plan_pieces.py SITES PIECE_MARKERS NAMES CORES REGIONS OUT_PREFIX
        #   SITES    the site list the shards were planned from (see plan_shards.py)
        #   NAMES, CORES, REGIONS   one line per shard: its name, core (chrom:start-end), region
        # Writes OUT_PREFIX.names.txt, .intervals.txt, .regions.txt (one line per piece, in
        # genomic order), OUT_PREFIX.names_by_core.tsv and .intervals_by_core.tsv (one row per
        # shard) and OUT_PREFIX.plan.tsv.
        import bisect
        import gzip
        import sys
        from array import array

        MAX_PIECES = 999      # ExtractRegions numbers its outputs with three digits


        def read_sites(path):
            pos = array("q")
            with open(path, "rb") as probe:
                gz = probe.read(2) == b"\x1f\x8b"
            opener = gzip.open if gz else open
            with opener(path, "rb") as f:
                for line in f:
                    if not line.strip() or line[:1] == b"#":
                        continue
                    fields = line.split(None, 2)
                    pos.append(int(fields[1] if len(fields) > 1 and not fields[0].isdigit() else fields[0]))
            for i in range(1, len(pos)):
                if pos[i] < pos[i - 1]:
                    raise SystemExit("%s is not sorted by position (line %d)" % (path, i + 1))
            return pos


        def cut_core(pos, start, end, piece_markers):
            """Return [(piece_start, piece_end, n_sites)] tiling [start, end]."""
            lo, hi = bisect.bisect_left(pos, start), bisect.bisect_right(pos, end)
            n = hi - lo
            m = max(1, -(-n // piece_markers))
            cuts = []
            for t in range(1, m):
                c = lo + (t * n) // m
                while c < hi and pos[c] == pos[c - 1]:      # keep equal positions together
                    c += 1
                if c < hi and (not cuts or c > cuts[-1]):
                    cuts.append(c)
            out, first, begin = [], lo, start
            for c in cuts + [hi]:
                stop = end if c == hi else pos[c - 1]
                out.append((begin, stop, c - first))
                first, begin = c, stop + 1
            return out


        def main():
            sites, piece_markers, names_f, cores_f, regions_f, out = sys.argv[1:7]
            piece_markers = int(piece_markers)
            if piece_markers < 1:
                raise SystemExit("PIECE_MARKERS must be positive")
            names = open(names_f).read().split()
            cores = open(cores_f).read().split()
            regions = open(regions_f).read().split()
            if not (len(names) == len(cores) == len(regions)):
                raise SystemExit("shard names, cores and regions differ in length")
            pos = read_sites(sites)
            flat, by_core = [], []
            for name, core, region in zip(names, cores, regions):
                chrom, span = core.rsplit(":", 1)
                start, end = (int(x) for x in span.split("-"))
                row = []
                for t, (a, b, n) in enumerate(cut_core(pos, start, end, piece_markers)):
                    piece = ("%s_p%03d" % (name, t), "%s:%d-%d" % (chrom, a, b), region, name, n)
                    flat.append(piece)
                    row.append(piece)
                by_core.append(row)
            if len(flat) > MAX_PIECES:
                raise SystemExit("%d pieces; at most %d are supported: raise the piece size" % (len(flat), MAX_PIECES))
            for key, col in (("names", 0), ("intervals", 1), ("regions", 2)):
                with open("%s.%s.txt" % (out, key), "w") as f:
                    f.write("".join(p[col] + "\n" for p in flat))
            for key, col in (("names_by_core", 0), ("intervals_by_core", 1)):
                with open("%s.%s.tsv" % (out, key), "w") as f:
                    f.write("".join("\t".join(p[col] for p in row) + "\n" for row in by_core))
            with open(out + ".plan.tsv", "w") as f:
                f.write("piece\tinterval\tregion\tshard\tsites\n")
                f.write("".join("%s\t%s\t%s\t%s\t%d\n" % p for p in flat))
            sys.stderr.write("%d pieces in %d cores; largest %d sites\n" % (len(flat), len(names), max(p[4] for p in flat)))


        if __name__ == "__main__":
            main()
        PYEOF

        python3 plan_pieces.py ~{sites} ~{piece_markers} ~{write_lines(shard_names)} \
            ~{write_lines(shard_cores)} ~{write_lines(shard_regions)} pieces
        mv pieces.plan.tsv ~{prefix}.piece_plan.tsv
    >>>

    output {
        Array[String] piece_names = read_lines("pieces.names.txt")
        Array[String] piece_intervals = read_lines("pieces.intervals.txt")
        Array[String] piece_regions = read_lines("pieces.regions.txt")
        # One row per shard
        Array[Array[String]] names_by_core = read_tsv("pieces.names_by_core.tsv")
        Array[Array[String]] intervals_by_core = read_tsv("pieces.intervals_by_core.tsv")
        File plan = "~{prefix}.piece_plan.tsv"
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " SSD"
        preemptible: preemptibles
    }
}

# Fail unless two lists of record counts have the same total.
task CheckRecordCounts {
    input {
        Array[Int] expected
        Array[Int] found
        String what
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        A=0
        for n in ~{sep=" " expected}; do A=$((A + n)); done
        B=0
        for n in ~{sep=" " found}; do B=$((B + n)); done
        if [ "$A" -ne "$B" ]; then
            echo "record counts differ between ~{what}: $A and $B" >&2
            exit 1
        fi
        echo "~{what}: $A records in both" >&2
        echo "$A" > total.txt
    >>>

    output {
        Int total = read_int("total.txt")
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        memory: "2 GB"
        cpu: 1
        disks: "local-disk 10 SSD"
        preemptible: preemptibles
    }
}

# Cut one VCF into sample chunks: columns 1-9 plus sample_chunk_size sample
# columns each. The file is decompressed once and fed to one cut per chunk.
task CutSampleColumns {
    input {
        File vcf
        Int sample_chunk_size
        String docker

        String machine_type = "c3d-standard-30"
        Int memory_gb = 120
        Int cpu = 30
        Int disk_size_gb = ceil(size(vcf, "GB") * 3) + 50
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        # Sample count from the #CHROM line (the reader is closed early on purpose)
        set +o pipefail
        N=$(bgzip -dc ~{vcf} | awk -F'\t' '/^#CHROM/ {print NF - 9; exit}')
        set -o pipefail
        if [ -z "$N" ] || [ "$N" -lt 1 ]; then
            echo "could not read the sample count from ~{vcf}" >&2
            exit 1
        fi
        SIZE=~{sample_chunk_size}
        CHUNKS=$(( (N + SIZE - 1) / SIZE ))
        echo "$N samples, $CHUNKS chunk(s) of up to $SIZE" >&2
        echo "$N" > n_samples.txt

        FIFOS=()
        PIDS=()
        for ((j = 0; j < CHUNKS; j++)); do
            FIRST=$(( 10 + j * SIZE ))
            LAST=$(( 9 + (j + 1) * SIZE ))
            if [ "$LAST" -gt $(( 9 + N )) ]; then LAST=$(( 9 + N )); fi
            mkfifo "fifo_$j"
            FIFOS+=("fifo_$j")
            # '##' header lines have no tab, so cut passes them through unchanged
            ( cut -f "1-9,${FIRST}-${LAST}" < "fifo_$j" | bgzip -@ 2 > "$(printf 'columns_%03d.vcf.gz' "$j")" ) &
            PIDS+=($!)
        done

        # one more reader counts the records
        mkfifo fifo_count
        FIFOS+=("fifo_count")
        ( LC_ALL=C grep -vc '^#' < fifo_count > n_records.txt || true ) &
        PIDS+=($!)

        bgzip -dc -@ 4 ~{vcf} | tee "${FIFOS[@]}" > /dev/null

        for pid in "${PIDS[@]}"; do
            wait "$pid"
        done
        rm -f "${FIFOS[@]}"
        ls -l columns_*.vcf.gz >&2
        echo "$(cat n_records.txt) records" >&2
    >>>

    output {
        # In sample order; the zero-padded index keeps glob in that order
        Array[File] column_vcfs = glob("columns_*.vcf.gz")
        Int n_samples = read_int("n_samples.txt")
        Int n_records = read_int("n_records.txt")
    }

    runtime {
        docker: docker
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

# Join one sample chunk's pieces (one per shard, in shard order) into one VCF per
# region, by block copy.
task ConcatByRegion {
    input {
        Array[File] vcfs
        Array[String] shard_regions

        String machine_type = "c3d-standard-4"
        Int memory_gb = 16
        Int cpu = 4
        Int disk_size_gb = ceil(size(vcfs, "GB") * 2) + 50
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        VCFS=(~{sep=" " vcfs})
        REGIONS=(~{sep=" " shard_regions})
        if [ "${#VCFS[@]}" -ne "${#REGIONS[@]}" ]; then
            echo "${#VCFS[@]} files but ${#REGIONS[@]} shards" >&2
            exit 1
        fi

        : > regions.txt
        k=0
        for name in par1 nonpar par2; do
            PIECES=()
            for i in "${!VCFS[@]}"; do
                if [ "${REGIONS[$i]}" = "$name" ]; then PIECES+=("${VCFS[$i]}"); fi
            done
            if [ "${#PIECES[@]}" -gt 0 ]; then
                # The index keeps the outputs in genomic order
                bcftools concat --naive -o "region_${k}_${name}.vcf.gz" "${PIECES[@]}"
                echo "$name" >> regions.txt
                k=$((k + 1))
            fi
        done
        ls -l region_*.vcf.gz >&2
    >>>

    output {
        Array[File] region_vcfs = glob("region_*.vcf.gz")
        Array[String] region_names = read_lines("regions.txt")
    }

    runtime {
        docker: "us.gcr.io/broad-gotc-prod/bcftools-vcftools:2.0.0-1.24-0.1.17-1784569943"
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}

# Shuffle one sample chunk along each region with that region's genetic map.
# The command is the one in ReshapeReferencePanel.wdl.
task ReshapeSampleChunk {
    input {
        Array[File] region_vcfs
        Array[String] region_names
        # Zero or one file each; a map is required for every region present
        Array[File] map_par1
        Array[File] map_nonpar
        Array[File] map_par2
        String chrom
        Int seed
        Int generations
        Int num_threads
        String docker

        Int memory_mb = 6000
        Int disk_size_gb = ceil(size(region_vcfs, "GiB") * 3) + 20
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        VCFS=(~{sep=" " region_vcfs})
        NAMES=(~{sep=" " region_names})
        MAP_par1="~{sep=" " map_par1}"
        MAP_nonpar="~{sep=" " map_nonpar}"
        MAP_par2="~{sep=" " map_par2}"

        for i in "${!VCFS[@]}"; do
            name="${NAMES[$i]}"
            case "$name" in
                par1) MAP="$MAP_par1" ;;
                nonpar) MAP="$MAP_nonpar" ;;
                par2) MAP="$MAP_par2" ;;
                *) echo "unknown region $name" >&2; exit 1 ;;
            esac
            if [ -z "$MAP" ]; then
                echo "run_reshape needs a Reshape genetic map for region $name (reshape_map_$name)" >&2
                exit 1
            fi
            echo "$(date) reshaping $name: ${VCFS[$i]}" >&2
            haploshuffling_static --vcf "${VCFS[$i]}" \
                --region ~{chrom} \
                --output "reshaped_${i}_${name}.vcf.gz" \
                --map "$MAP" \
                --seed ~{seed} \
                --gen ~{generations} \
                --threads ~{num_threads}
        done
        echo "$(date) done" >&2
        ls -l reshaped_*.vcf.gz >&2
    >>>

    output {
        # In genomic order (the index in the name)
        Array[File] reshaped_vcfs = glob("reshaped_*.vcf.gz")
    }

    runtime {
        docker: docker
        disks: "local-disk " + disk_size_gb + " SSD"
        memory: memory_mb + " MiB"
        cpu: num_threads
        preemptible: preemptibles
    }
}

# Paste sample chunks of the same records back side by side. Fails unless every
# chunk has exactly the expected number of records.
task PasteSampleColumns {
    input {
        Array[File] vcfs          # one per sample chunk, in sample order
        Int expected_records
        String output_vcf_name
        String docker

        String machine_type = "c3d-standard-30"
        Int memory_gb = 120
        Int cpu = 30
        Int disk_size_gb = ceil(size(vcfs, "GB") * 3) + 50
        String disk_type = "SSD"
        Int preemptibles
    }

    command <<<
        set -euo pipefail

        VCFS=(~{sep=" " vcfs})

        # '##' lines of the first chunk (the reader is closed early on purpose)
        set +o pipefail
        bgzip -dc "${VCFS[0]}" | awk '/^##/ {print; next} {exit}' > header.txt
        set -o pipefail

        PIDS=()
        BODIES=()
        for j in "${!VCFS[@]}"; do
            mkfifo "body_$j" "count_$j"
            BODIES+=("body_$j")
            ( wc -l < "count_$j" > "lines_$j.txt" ) &
            PIDS+=($!)
            if [ "$j" -eq 0 ]; then
                ( bgzip -dc -@ 2 "${VCFS[$j]}" | grep -v '^##' | tee "count_$j" > "body_$j" ) &
            else
                ( bgzip -dc -@ 2 "${VCFS[$j]}" | grep -v '^##' | tee "count_$j" | cut -f 10- > "body_$j" ) &
            fi
            PIDS+=($!)
        done

        ( cat header.txt; paste "${BODIES[@]}" ) | bgzip -@ 8 > ~{output_vcf_name}

        for pid in "${PIDS[@]}"; do
            wait "$pid"
        done

        # every chunk: the #CHROM line plus the expected records
        WANT=$(( ~{expected_records} + 1 ))
        for j in "${!VCFS[@]}"; do
            GOT=$(cat "lines_$j.txt")
            if [ "$GOT" -ne "$WANT" ]; then
                echo "sample chunk $j has $((GOT - 1)) records, expected ~{expected_records}" >&2
                exit 1
            fi
        done
        echo "${#VCFS[@]} chunks pasted, ~{expected_records} records each" >&2
        rm -f body_* count_*
    >>>

    output {
        File output_vcf = "~{output_vcf_name}"
    }

    runtime {
        docker: docker
        # Overrides cpu and memory below; keep those inputs in sync with the machine type
        predefinedMachineType: machine_type
        memory: memory_gb + " GB"
        cpu: cpu
        disks: "local-disk " + disk_size_gb + " " + disk_type
        preemptible: preemptibles
    }
}
