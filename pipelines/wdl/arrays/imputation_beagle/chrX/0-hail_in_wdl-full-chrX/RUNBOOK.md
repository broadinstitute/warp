# AoU + AnVIL chrX panel: running everything end to end

Status (13 December 2026): the full-chrX AoU+AnVIL VCF has been built with the final filters
(section 9); it is not yet phased. The sharded `BeaglePhasing.wdl`, with ligation and optional
Reshape, is ready to run and has its own runbook, `beagle/RUNBOOK_PHASING.md` (section 6). The rest of this block describes the 5 Mb test (30 November 2026): the 5 Mb region (chrX:1-5,000,000) has been run end to end with the
final filters, for an AoU+AnVIL panel and an AoU-only panel, and both have been phased and evaluated.

| Piece | Status |
|---|---|
| Steps 1 and 2 (`Step1_2_Site_Stats.py`) | run on 200 kb and 5 Mb; output checked |
| `Eval_Callset.py` and normalisation | run on 5 Mb; scored with vcfdist |
| Step 3 (`Step3_Filter_Rename_Combine.py`) | run on 200 kb and 5 Mb |
| Step 4 (`Step4_Densify_Export.py`), masking, AoU-only arm | run on 200 kb and 5 Mb; Beagle accepts the masked genotypes |
| `filter_sweep.py`, including `--earlier-runs` | run on 5 Mb; predictions matched the phased panels |
| `check_multiallelic_excess_het.py` | run on 5 Mb |
| `check_nonpar_representation.py`, `infer_sex_from_vds.py` | run on both cohorts (representation check: AoU only) |
| WDL | runs in Terra, including autoscaling (full chrX, 12-13 Dec); passes `womtool validate` (womtool 84) |

Final filter spec: `both.excess_het_f=-0.3,anvil.nonpar.min_avsad=6` (tag `ehf03-anvildp6`).

Timings on 2 + 8 `n2d-highmem-8` workers, 5 Mb: Step 1 45 min, Step 2 20 min, evaluation callset
20 min (these three in parallel); Step 3 42 min; Step 4 1 h 54 min (AoU-only export 1 h 26 min, in
parallel). About 3 h 20 min for a first build, 2 h 35 min to rebuild with another filter set.

Results on 50 samples (vcfdist on split, left-aligned panels):

| | Original filters | Final, AoU+AnVIL | Final, AoU-only |
|---|---|---|---|
| nonPAR SNP recall / precision | 53.3% / 97.7% | 94.5% / 97.8% | 94.6% / 97.8% |
| nonPAR indel recall / precision | 32.2% / 88.8% | 69.0% / 89.4% | 74.4% / 87.2% |
| PAR1 SNP recall / precision | 79.5% / 85.2% | 80.2% / 84.7% | 80.4% / 84.6% |
| PAR1 indel recall / precision | 58.8% / 72.3% | 59.5% / 72.2% | 62.8% / 70.5% |
| nonPAR XX switch rate | 0.108% | 0.070% | 0.086% |
| PAR1 XX / XY switch rate | 0.421% / 0.359% | 0.399% / 0.325% | 0.438% / 0.350% |

The combined panel's lower indel recall against AoU-only comes from 273 highly multiallelic sites
that Step 4's allele cap removes from the combined panel only. See follow-up 1 at the end.

## 0. What is in the bundle

| File | Runs where | Purpose |
|---|---|---|
| `pipeline/hail_in_wdl_optimized.wdl` | Terra | Hail workflow (replaces `hail_in_wdl_first_try.21.wdl`) |
| `pipeline/Step1_2_Site_Stats.py` | Dataproc, via WDL | Steps 1 and 2: per-site statistics for one cohort, no filtering |
| `pipeline/Step3_Filter_Rename_Combine.py` | Dataproc, via WDL | Step 3: apply filters, cut both VDSs to kept sites, rename, combine |
| `pipeline/Step4_Densify_Export.py` | Dataproc, via WDL | Step 4: densify and export the VCF (old Step 5b) |
| `pipeline/Eval_Callset.py` | Dataproc, via WDL | unfiltered genotypes of the truth samples |
| `filter_sweep.py` | laptop / Terra terminal | score filter sets offline |
| `check_multiallelic_excess_het.py` | laptop / Terra terminal | sites removed by the excess-het test alone, and bystander alleles (needs `filter_sweep.py` beside it) |
| `check_nonpar_representation.py` | Hail cluster terminal | how each VDS encodes chrX non-PAR |
| `infer_sex_from_vds.py` | Hail cluster terminal | make a sex table for a cohort that has none (AnVIL) |
| `vcfdist_report_sex.py` | laptop / Terra terminal | summarise a VcfdistEvaluation run (patched copy) |
| `export_run_site_lists.py` | Hail cluster terminal | optional: site lists for the report's missed-variant section |

| `inputs_phaseC_5Mb.json` | Terra | the inputs used for the 5 Mb panel build with the final filters |
| `report/chromosome_x_qc_report_update_draft.html` | browser | the report draft (figure embedded); `report/fig.py` redraws the figure from a sweep TSV |
| `summarise_per_sample.py` | laptop | prints the pooled accuracy and phasing table from a `per_sample.tsv` written by `vcfdist_report_sex.py` (the per-sample tables themselves are participant-level and are not in the bundle) |

`BeaglePhasing.wdl` is used unchanged. In `VcfdistEvaluation.wdl`, `SubsetSampleFromVcf` must not use
`disk_type: "LOCAL"`: its 100 simultaneous tasks take 375 GB of local SSD each and exhaust the
project quota, which then fails any Hail cluster starting at the same time. Use `"SSD"` with
`disk_gb = 3 * ceil(size(...)) + 50`.

## 1. One-time preparation

1. Upload the four `pipeline/*.py` scripts to the workspace bucket, e.g. `gs://<bucket>/scripts/v2/`.
2. Import `hail_in_wdl_optimized.wdl` into Terra as a new method (or a new snapshot).
3. Sex tables, one per cohort, in the bucket: two columns, sample then sex, tab-, comma- or
   space-separated. `XX`/`F`/`FEMALE` and `XY`/`M`/`MALE` are recognised; every other label
   (`X0`, `XXY`, `NA`, `ambiguous`, ...) is ignored, and a header line is harmless.
   The AnVIL table must use the sample IDs as they are in the AnVIL VDS (no `_C` suffix).

   AnVIL has no sex table yet, so make one from the data, on a Hail cluster terminal:
   ```
   # 3a. check the method on AoU, where the answer is known (prints given label x inferred class)
   python3 infer_sex_from_vds.py \
     --vds gs://prod-drc-broad/v8/wgs/vds/aou_srwgs_short_variants_v8r1.vds/merged \
     --compare-sex-tsv gs://<bucket>/.../aou.foxtrot.sample_sex.tsv \
     --out gs://<bucket>/tmp/aou.inferred_sex.tsv --temp-dir gs://<bucket>/tmp/infer_sex_aou
   # 3b. make the AnVIL table
   python3 infer_sex_from_vds.py \
     --vds gs://fc-secure-759ddb91-68ac-4234-8fab-9c9325c3484f/CCDG_consent.vds --xy-max-het 0.3 \
     --out gs://<bucket>/resources/anvil.inferred_sex.tsv --temp-dir gs://<bucket>/tmp/infer_sex_anvil
   ```
   It reads only variant data, from 100 short windows spread along chrX non-PAR and 20 on chr20,
   and combines two signals per sample: the chrX / autosome depth ratio at non-reference calls
   (about 1 with two X copies, about 0.5 with one) and the share of chrX non-reference calls that
   are heterozygous. A sample is `XX` or `XY` only when the two agree; otherwise `ambiguous`.
   Check the three printed histograms: the depth ratio should have two separate peaks, the
   two-copy group one high het peak, and the one-copy group a peak at 0. In 3a, the cross-table
   should put `XX` in `XX` and `XY`, `X0`, `XYY` in `XY`, with few `ambiguous`. AoU males are
   recognised by depth and by their haploid calls; the low-het rule that AnVIL males depend on is
   exercised in AoU by the diploid-encoded `X0` and `XYY` samples. Use the output of 3b as
   `anvil_sex_tsv_url`. (`--xy-max-het 0.3` for AnVIL: its diploid-encoded males have a het
   fraction of up to about 0.25, against 0 for AoU's haploid-encoded males.)
4. Region BED files (UCSC, 0-based start):
   - test region `chrX_5Mb.bed`: `chrX<tab>0<tab>5000000`
   - smoke test `chrX_200kb.bed`: `chrX<tab>2680000<tab>2880000` (spans the PAR1 boundary)
5. Recommended once: on a Hail cluster terminal, run `check_nonpar_representation.py` for the
   AnVIL VDS with its new sex table (usage in the file header; AoU non-PAR is already done). It
   confirms the sex table matches the sample IDs and shows how often AnVIL males are called het.
   Also run it on AoU for a PAR window (`--interval chrX:1000000-1020000`) to confirm that XY calls
   are diploid there: the pipeline tests all samples in PAR on that assumption.

## 2. Smoke test (about 200 kb; do this first)

Run `hail_in_wdl_optimized.wdl` once with everything switched on, into its own folder:

| Input | Value |
|---|---|
| `aou_vds_url` | `gs://prod-drc-broad/v8/wgs/vds/aou_srwgs_short_variants_v8r1.vds/merged` |
| `anvil_vds_url` | `gs://fc-secure-759ddb91-68ac-4234-8fab-9c9325c3484f/CCDG_consent.vds` |
| `bed_url` | `gs://<bucket>/beds/chrX_200kb.bed` |
| `aou_sex_tsv_url`, `anvil_sex_tsv_url` | the two sex tables |
| `contigs` | `["chrX"]` |
| `prefix` | short lowercase label, e.g. `smoke` |
| `gcs_project` | the workspace's Google project |
| `submission_script_site_stats` | `.../Step1_2_Site_Stats.py` |
| `submission_script_step3` | `.../Step3_Filter_Rename_Combine.py` |
| `submission_script_step4` | `.../Step4_Densify_Export.py` |
| `submission_script_eval_callset` | `.../Eval_Callset.py` |
| `output_bucket_path` | `gs://<bucket>/chrX_smoke_<date>` (a folder not used before) |
| `run_site_stats` | `true` |
| `run_panel` | `true` |
| `export_aou_only` | `true` |
| `eval_sample_names` | the truth sample IDs (the 10 used for vcfdist) |
| `ref_fasta`, `ref_fasta_index` | GRCh38 FASTA and `.fai` (the ones `BeaglePhasing.wdl` uses) |

What to check in the Dataproc job logs (each step prints these):
- Steps 1 and 2: `N samples, N XX, N XY, N without a usable label`. A large unlabelled count means
  the sex table IDs do not match. `variant partitions / reference partitions after interval filter`:
  note these numbers; if they are far below the cluster's core count, the region is being read in
  too few tasks and will not parallelise.
- Step 3: `AoU sites / pass / AnVIL excluded loci / kept` and the resolved thresholds.
- Step 4: the combined VDS partition counts, and `XY labels: N AoU, N AnVIL ...; N of N samples in
  this VDS matched`. The matched count should be close to the two label counts added together; if
  the AnVIL part is missing, the `_C` suffix or the AnVIL sex table is wrong.

Then confirm the outputs exist: the two `site_stats.tsv.bgz`, the two final VCFs with `.tbi`, and
`eval_callset_vcf`. If a step fails, fix it here; the 5 Mb run uses exactly the same code.

### Rerunning only Steps 3 and 4 (after a failed or aborted Step 3 or 4)

1. If the workflow is still running, abort it in Terra. Aborting kills the small VM that would have
   deleted the Dataproc cluster, so delete the cluster yourself (Step 3's lifetime is seven days):
   ```
   gcloud dataproc clusters list   --project <gcs_project> --region us-central1
   gcloud dataproc clusters delete <prefix>-chrx-hail-step3-... --project <gcs_project> --region us-central1
   ```
2. Upload the corrected script(s) over the old ones in the scripts folder.
3. Resubmit with the same inputs except:

   | Input | Value |
   |---|---|
   | `run_site_stats` | `false` (reuses the statistics already under `output_bucket_path`) |
   | `run_panel` | `true` |
   | `eval_sample_names` | `[]` |
   | `filter_tag` | a label not used before in this folder, e.g. `t2` |

   The new `filter_tag` is required: the earlier attempt left partial outputs at its paths, and the
   combiner will not write over a VDS it finds there.
4. On 200 kb, Step 3 should take minutes. Its log should show, in order: the resolved thresholds,
   `AoU sites / pass / AnVIL excluded loci / kept`, the two filtered VDS writes, then the combiner.
   If one task of a stage runs far longer than the rest, send the stage's progress line.

## 3. Phase A: statistics and evaluation callset (5 Mb)

Same inputs as the smoke test except:

| Input | Value |
|---|---|
| `bed_url` | `gs://<bucket>/beds/chrX_5Mb.bed` |
| `prefix` | e.g. `chrx5mb` |
| `output_bucket_path` | `gs://<bucket>/chrX_5Mb_<date>` (call this `<OUT>`; all later phases reuse it) |
| `run_panel` | `false` |
| `export_aou_only` | `false` |

This runs Steps 1 and 2 (in parallel) and the evaluation callset. Outputs:
- `<OUT>/chrX.step1.aou.site_stats.ht` and `.tsv.bgz`
- `<OUT>/chrX.step2.anvil.site_stats.ht` and `.tsv.bgz`
- workflow output `eval_callset_vcf` and `eval_callset_vcf_tbi`

These are computed once. Changing filters never needs them again.

## 4. Phase B: choose filters offline

### B1. Score the unfiltered evaluation callset with vcfdist (once)

Run `VcfdistEvaluation.wdl` with the inputs of your earlier evaluations, changing only:

| Input | Value |
|---|---|
| `eval_vcf` | `eval_callset_vcf` from Phase A |
| `eval_vcf_idx` | `eval_callset_vcf_tbi` from Phase A |
| `do_naively_phase` | `true` (the callset is unphased) |

Keep `eval_sample_names`, `truth_sample_names`, `sample_sex_tsv`, `truth_vcfs`,
`confident_regions_bed_files`, `region`, the reference, `vcfdist_bed_files` (PAR1 then non-PAR)
and `labels_per_stratification` as before. Note the submission ID.

### B2. Look at the male het fraction

```
python3 - <<'PY'
import pandas as pd
for name in ("step1.aou", "step2.anvil"):
    d = pd.read_csv("chrX.%s.site_stats.tsv.bgz" % name, sep="\t", compression="gzip", na_values=["NA"])
    d = d[(d.region == "nonPAR") & (d.n_xy_nonref >= 20)]
    print(name, "non-PAR sites with >= 20 male carriers:", len(d))
    print(d.xy_het_frac.describe(percentiles=[.5, .9, .99, .999]))
PY
```
(copy the two TSVs down first with `gcloud storage cp`).

What the 5 Mb tables showed (2.2 Mb of non-PAR):

- **AoU**: almost 0 everywhere (99% of sites below 0.03). Male calls are haploid; the small
  remainder comes from diploid-encoded single-X samples (`X0`, `XYY`) that the inferred sex table
  labels `XY`.
- **AnVIL** (44,670 sites with at least 20 male carriers): two groups. 73% of sites have a
  fraction of 0.2 or less (median about 0.04); 22% have a fraction above 0.7, most of them above
  0.9; only 5% lie between. A threshold anywhere from 0.3 to 0.5 separates them.
- The high group has a median depth at carriers of 12.3 (the depth of an AnVIL male) against
  22.3 for the rest, so its carriers are almost all male and all called het. That is the pattern
  expected from Y-homologous reads mapping to X.
- About half of the high group currently fails the AnVIL depth filter (cut-off 12) by accident.
  **Relaxing AnVIL depth in non-PAR therefore lets these sites back in unless
  `max_xy_het_frac` is set at the same time.** Test the two together (see B3).

`max_xy_het_frac` only looks at sites with at least `xy_het_min_carriers` male carriers (default
20, as in the snippet above): at rarer sites a single stray male het gives a fraction of 1, and
with `mask_xy_nonpar_hets` on, that call is masked anyway. For AnVIL a threshold near the 0.04
baseline would remove most sites; stay in the 0.3 to 0.5 gap.

### B3. Score filter sets

```
python3 filter_sweep.py \
  --aou-stats   <OUT>/chrX.step1.aou.site_stats.tsv.bgz \
  --anvil-stats <OUT>/chrX.step2.anvil.site_stats.tsv.bgz \
  --gcs-prefix  gs://<bucket>/submissions/<B1 submission folder> \
  --vcfdist-dir vcfdist_evalset --labels PAR1,nonPAR \
  --config aou_flag_in_par:aou.excess_het=flag \
  --config par_relaxed:both.par.min_call_rate=0.8,both.par.min_avsad=10,both.par.min_gq=25 \
  --config par_callrate_only:both.par.min_call_rate=0.8 \
  --config anvil_xy_het_30pct:anvil.nonpar.max_xy_het_frac=0.3 \
  --config anvil_xy_het_50pct:anvil.nonpar.max_xy_het_frac=0.5 \
  --config anvil_nonpar_depth6:anvil.nonpar.min_avsad=6 \
  --config anvil_depth6_xyhet50:anvil.nonpar.min_avsad=6,anvil.nonpar.max_xy_het_frac=0.5 \
  --config anvil_depth6_xyhet30:anvil.nonpar.min_avsad=6,anvil.nonpar.max_xy_het_frac=0.3 \
  --config anvil_nodepth_xyhet50:anvil.nonpar.min_avsad=none,anvil.nonpar.max_xy_het_frac=0.5 \
  --config anvil_depth6_gq20_xyhet50:anvil.nonpar.min_avsad=6,anvil.nonpar.min_gq=20,anvil.nonpar.max_xy_het_frac=0.5 \
  --config no_excess_het:both.excess_het_p=none \
  --config excess_het_with_effect:both.excess_het_f=-0.3 \
  --out filter_sweep.tsv
```
The AnVIL non-PAR configurations come in sets so each change can be read alone and combined:
the male-het filter alone, the depth relaxation alone (expected to readmit the all-het sites), and
the two together.

The excess-het test is Hail's one-sided exact test run per alt allele on diploid calls (XX samples
in non-PAR, everyone elsewhere); a site fails on its smallest per-allele p-value. `excess_het_f`
adds an effect-size condition: the site only fails if that allele's inbreeding coefficient is also
below the value given. The statistics tables carry the per-allele counts, p-values and coefficients
(`eh_*` columns) and the site summary (`p_excess_het`, `excess_het_f`).

Add `--earlier-runs` to also score the filters of the two earlier panels, rebuilt from the same
tables: `pre_handoff_run` (original thresholds, AoU's precomputed ExcessHet flag everywhere, the
all-sample test in AnVIL) and `post_report_run_*` (PAR thresholds 10 / 0.8 / 25, AoU flag in PAR and
the all-sample test in AoU non-PAR, the all-sample test in AnVIL). The post-report run has two rows
because the result depends on whether densified XY reference calls in AoU non-PAR counted as
hom-ref; the row whose `sites_kept` is nearer that run's Step 1 site count is the right one.

Each `--config` is `NAME:SPEC`; `SPEC` is exactly what the WDL takes as `filter_spec`. The spec
grammar is at the top of the WDL. `original` (the defaults) is always included.

How to read the output:
- The offset line should show about 1.000 for one of the two offsets. Below 0.9 the script warns:
  the statistics and the callset are not from the same region or run.
- `truth SNP rows ... not in the AoU site table`: truth the AoU VDS does not contain as a matching
  allele. No filter can recover these.
- `(no filters)` is the ceiling: every site in the table kept.
- For each stratum and sex, one row per filter set: mean per-sample TP / FP / FN, precision,
  recall, F1 for SNPs. Compare each row with `original`.

Limits (also in the script header): SNPs only; genotypes are scored before phasing and with naive
phasing, so use this to rank filter sets and confirm the winner with a full run (Phases C to E).
Sites with AoU max alt AC below 2 have no dense statistics, so `aou.min_ac` cannot be swept below 2
without re-running Step 1 with `--dense_min_ac`.

## 5. Phase C: build the panel with the chosen filters

Run `hail_in_wdl_optimized.wdl` again with the Phase A inputs, changing:

| Input | Value |
|---|---|
| `output_bucket_path` | the same `<OUT>` |
| `run_site_stats` | `false` (reuses the Phase A statistics) |
| `run_panel` | `true` |
| `filter_spec` | the winning spec, or `none` for the defaults |
| `filter_tag` | a short label for this filter set, e.g. `f1`. Use a new one for every filter set |
| `export_aou_only` | `true` if you want the AoU-only comparison arm (section 8) |
| `mask_xy_nonpar_hets` | `true` (default): Step 4 writes het calls of XY samples in chrX non-PAR as missing, so Beagle imputes them. `false` keeps the genotypes as called |
| `eval_sample_names` | `[]` |

Outputs (strings holding bucket paths):
- `final_vcf`: `<OUT>/aou-anvil.final.step5b.f1.chrX.vcf.bgz` (+ `.tbi`)
- `aou_only_vcf`: `<OUT>/aou-only.final.step5b.f1.chrX.vcf.bgz` (+ `.tbi`) when requested
- `<OUT>/chrX.step3.f1.aou.pass.ht`, `...anvil.exclusion.ht`, `...keep.ht`

With `filter_tag` left empty and `filter_spec` `none`, the final VCF has the old pipeline's name.

About `mask_xy_nonpar_hets`: a male has one X in non-PAR, so a het call there cannot be right. AoU
males are haploid-encoded and have none. AnVIL males are diploid-encoded, and a typical one has 5
to 10% of his non-PAR non-reference calls heterozygous; left in, Beagle phases them as real and the
male contributes two different X haplotypes. With masking on, those calls are `./.` in the VCF.
AC / AF / AN / HC in INFO are counted after masking; the mean GQ and AVSAD fields are not changed
by it. Samples labelled anything other than `XY` in the sex tables (including `ambiguous`) are
not masked.

## 6. Phase D: phase with Beagle

For the 5 Mb panels `BeaglePhasing.wdl` was run unchanged, as below. For full chrX use the sharded
workflow in `beagle/` and its own runbook, `beagle/RUNBOOK_PHASING.md`: it cuts each region into
shards of at most `shard_markers` markers that overlap by 2 cM, runs Beagle on each shard in its
own VM, ligates the shards (matches each sample's haplotype order across the overlaps), and can run
Reshape and build a second, reshaped panel. Its task commands were tested locally on simulated
data; the workflow has not run in Cromwell. A 5 Mb smoke test comes first.

Inputs for the unsharded run:

| Input | Value |
|---|---|
| `input_vcf` | `final_vcf` from Phase C |
| `ref_fasta`, `ref_fasta_index` | GRCh38 FASTA and `.fai` |
| `run_par1`, `run_nonpar` | `true` |
| `run_par2` | `false` for the 5 Mb region (`true` for all of chrX) |
| `prefix` | include the filter tag, e.g. `aou-anvil.f1` |

Everything else at its defaults. Outputs needed next: `normalized_vcf`, `normalized_vcf_tbi`.
`beagle_gc_logs` shows how much memory Beagle really used, for right-sizing the machine.

## 7. Phase E: evaluate the panel

1. Run `VcfdistEvaluation.wdl` as before with `eval_vcf` = `normalized_vcf`, `eval_vcf_idx` =
   `normalized_vcf_tbi`, and `do_naively_phase` = `false`.
2. Summarise it:
   ```
   python3 vcfdist_report_sex.py \
     --gcs-prefix gs://<bucket>/submissions/<this submission folder> \
     --labels PAR1,nonPAR --out-dir vcfdist_f1
   ```
   `report.txt` section 3 has precision and recall by region and sex; section 6 has switch and flip
   rates. `evaluation_summary.tsv` in the submission is the table you compared before.
3. Optional, for the missed-variant breakdown (section 7 of the report): on a Hail cluster run
   `export_run_site_lists.py --step1-ht <OUT>/chrX.step3.f1.aou.pass.ht --anvil-exclusion-ht
   <OUT>/chrX.step3.f1.anvil.exclusion.ht --interval chrX:1-5000000 --temp-dir ... --out-dir <folder>`
   into a folder that also holds the older `aou.sites.tsv.bgz` and `anvil.sites.tsv.bgz`, then add
   `--site-tables <folder>` to the command above.

To try another filter set, repeat Phases C to E with a new `filter_tag`.

## 8. What does adding AnVIL buy (phasing)?

With `export_aou_only = true` in Phase C you have two VCFs at exactly the same kept sites:
`final_vcf` (AoU + AnVIL) and `aou_only_vcf` (AoU alone).

1. Run Phase D on each (`prefix` `aou-anvil.f1` and `aou-only.f1`). That is two Beagle runs.
   Masking (`mask_xy_nonpar_hets`) applies to both VCFs but in practice only changes AnVIL
   samples, so the AoU-only arm is the same either way.
2. Run Phase E on each (`--out-dir vcfdist_f1_combined`, `vcfdist_f1_aou_only`).
3. Compare, in section 6 of the two `report.txt` files, the table "Pooled over samples": switches,
   flips and opportunities per region and sex.

Result on the 5 Mb region, 50 samples: SNP accuracy is the same in both panels; with AnVIL there
are about 10% fewer switch errors (286 to 258 in PAR1, 26 to 21 in non-PAR XX) and 20% fewer flips.
Sample by sample, the switch difference is not distinguishable from no change (p = 0.27 to 0.48);
the flip difference reaches p = 0.02 to 0.03 in XX samples only. Compare the two runs from their
`per_sample.tsv` files, pairing by sample, not from the pooled tables alone.

This measures the gain for AoU samples that are already in the panel, which is where extra donors
help least (follow-up 6).

## 9. Running all of chrX

**Status, 13 Dec 2026 (evening).** The full-chrX VCF is built:
`.../outputs/full_chrX/aou-anvil.final.step5b.ehf03-anvildp6.chrX.vcf.bgz`, 220,663,381,560 bytes
(205.5 GiB), written 21:45 UTC, ending in the bgzip end-of-file marker. It has no index yet and
no Step 4 report: the Step 4 job was cancelled while Hail was writing the tabix index (see
"The index" below), so Terra shows Step 4 and the workflow as failed. The data is complete.

| Step | Estimate (12 Dec) | Actual | Billed |
|---|---|---|---|
| Step 1 | 7 to 8 h | about 5.5 h; 56,421,723 AoU sites, 7,068 partitions | $69.67 |
| Step 2 | 4 to 5 h | under 5.5 h; 81,967,694 AnVIL sites, 10,030 partitions | $44.48 |
| Step 3, first attempt | 4.5 to 5 h | filtered VDSs in 1 h 16 min (29,571,422 kept sites), combine 6,294 of 6,295 partitions in 1.5 h, then one partition ran 3.5 h without finishing | $71.65 |
| Step 3, restart | | 2.9 h, combine finished normally | not yet itemised |
| Step 4 | 10.5 to 12 h | densify and export 4.6 h (two passes over 6,295 partitions), merge of the parts 1 h 27 min, then cancelled 2.3 h into indexing | not yet itemised |

Billing Reports, project compute by day (as of 13 Dec, 11 pm ET): 12 Dec $189, which covers
Steps 1, 2 and the first Step 3 attempt ($186 by cluster); 13 Dec $169 so far, which covers the
Step 3 restart and Step 4 and may include other compute in the project. Total about $350 to $360,
against an estimate of $500 to $570. About $35 of it was avoidable (the stalled combiner hours and
the cancelled index scan). The billing export lags by several hours; rerun the per-cluster query
with the window extended to 14 Dec 08:00 UTC for the last two rows.

**The index.** With `tabix=True`, Hail writes the index after the merge by scanning the finished
VCF on the driver in one thread: 50 minutes for the 13 GB 5 Mb panel (41% of that Step 4), and
heading for 13 to 22 hours here at about $5.50 an hour. Nothing in the current Beagle workflow
uses it. Step 4 now writes no index unless `write_tabix_index = true`.

Indexing this file separately is not worth doing either. Indexing these very wide VCFs takes about
3.1 ms per record whatever the thread count (`tabix`, 1 thread, chr1: 48 h for 53.7 million
records; `bcftools index --threads 7`, 5 Mb panel: 54 min for 1.03 million), so the 29.6 million
records here would take about 26 hours, and more threads would not help. `BeaglePhasing.wdl` finds
its regions by binary search and needs no index.

**Step 3 stall and restart (first attempt).** The restart used
`full_chrX/inputs_full_chrX.restart_step3.json` (see "Restarting after the first run" below).

What went wrong: the combiner takes its partition boundaries from the larger cohort's reference
rows alone (it checkpointed AoU's 151,045,202 reference rows to compute them). AoU has no
reference data across the centromere, about chrX:58.6 to 62.5 Mb, and AnVIL has about 3.2 million
reference rows there, so one partition received all of them. The job was ended by an unrelated
crash of the `gcloud` client on the launcher VM (a 503 from the VM's metadata server), which made
the task delete its cluster. The same imbalance caused the 200 kb stall; the earlier fix only
covered the padding before a region.

Two notes. The stuck partition would probably have finished: at the rate of the others it needed
roughly 12 hours, and autoscaling had shrunk the cluster to 7 VMs while it ran. And the original
workflow's combiner (`Step4`) took about a day per autosome (reported; logs not kept), which fits
the same long last partition at each centromere, so the autosomes should gain from the same fix.

Fixes (all ran in the restart on 13 Dec, except the wait-for-job change, whose failure path was not triggered):

| File | Change |
|---|---|
| `Step3_Filter_Rename_Combine.py` | Reference rows are dropped from every stretch of at least 100 kb with no kept site (found in 10 kb bins from the keep list), except blocks that reach the next kept stretch. No variant site is there, so the panel is unchanged. Applies to both cohorts |
| `Step3_Filter_Rename_Combine.py` | `--reuse_aou_filtered_vds`: keeps a complete filtered AoU VDS whose site count matches the keep list. An unfinished combined VDS is removed before combining |
| WDL | new input `reuse_aou_filtered_vds` (default `false`) |
| WDL | all five Hail tasks: if the submit command exits while the Dataproc job is still running, the task waits for the job instead of deleting the cluster |
| `Step4_Densify_Export.py`, WDL | tabix index off unless `write_tabix_index = true` (added 13 Dec evening, after the run; not yet run) |

**Restarting after the first run**

1. Upload the new Step 3 script and check it (md5 `d1ef54ad66704170c40c257fd612bc76`):
   ```
   B=gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/slee/hail_in_wdl_full_chrX/scripts
   gsutil cp full_chrX/scripts/Step3_Filter_Rename_Combine.py $B/
   gsutil cat $B/Step3_Filter_Rename_Combine.py | md5sum
   ```
2. Import `full_chrX/hail_in_wdl_optimized.wdl` as a new snapshot (md5 `16b33265b411a91f1b4f16fe3bb61559`).
3. Submit with `full_chrX/inputs_full_chrX.restart_step3.json`. It differs from the first
   submission in two inputs: `run_site_stats = false` and `reuse_aou_filtered_vds = true`.
4. In the Step 3 `stderr`, within about 15 minutes, expect:
   `Stretches of >= 100000 bp with no kept site: N, ... bp in all` with the centromere
   (`chrX:58...-62...`, about 3.9 Mb) listed first, and
   `Filtered AoU VDS already at ...: 29571422 variant rows, 29571422 kept sites -> reusing it`.
   If either is missing or different, abort and look before the cluster scales up.
5. Expected (and observed on 13 Dec): AnVIL filtered VDS about 30 min, combine with no long last
   task, 2.9 h in all; then Step 4, about 6 h to the end of the merge with the index off.

Everything below describes a submission from scratch; the estimates are those made on 12 Dec from
the 5 Mb build. Files are in
`full_chrX/`: `inputs_full_chrX.json`, `autoscaling_policies.sh`, the WDL the config needs, and
`scripts/` with the four Hail scripts.

**Changed since the 5 Mb build** (12 Dec 2026, after an external code review; none of these has run)

| File | Change | Effect on the panel |
|---|---|---|
| WDL | new inputs `autoscaling_policy`, `autoscaling_policy_site_stats` | none |
| WDL | `--quiet` on every cluster delete, so it can never wait for a confirmation | none |
| WDL | `prefix` comment corrected: lowercase letters, digits and hyphens only (it had said underscores were allowed; Dataproc rejects them in cluster names) | none |
| WDL | header note that `aou.min_ac` below 2 needs Step 1 re-run with `--dense_min_ac 0` | none |
| `Step4_Densify_Export.py` | VCF header lines renamed to `HC` and `AVSAD`, the IDs the records use (were `homozygote_count` and `average_variant_sum_AD`, matching no field) | header only; records identical. The 5 Mb panels keep the old header |

Reviewed and left as they are, because they are inherited from the original pipeline and do not
affect this run: the AnVIL high-quality-genotype rule indexes AD by fixed position at multiallelic
hets (negligible effect, and the autosomes use the same rule); Step 3 expects `END`, not `LEN`, in
the reference data; `AVSAD` is NaN at a site where no call carries AD; task `stdout` is discarded
(driver output is in `stderr`); Step 4 runs one 45 GB, 8-core executor per worker.

**Before submitting**

1. Check quotas in `terra-07e91eb0`, `us-central1`: preemptible N2D vCPUs (480 needed while Steps 1
   and 2 run together, 400 for Step 3 or 4) and local SSD per VM family (24,000 GB of the 30,000 GB
   limit while Steps 1 and 2 run together). Nothing else that uses N2D local SSD should be running.
2. Create the two autoscaling policies, once: `bash full_chrX/autoscaling_policies.sh`
   (`hail-autoscale-w2-s30` for Steps 1 and 2, `hail-autoscale-w2-s50` for Steps 3 and 4).
3. Import `full_chrX/hail_in_wdl_optimized.wdl` as a new method snapshot (md5 `16b33265b411a91f1b4f16fe3bb61559`). Against
   the WDL that ran at 5 Mb it adds the autoscaling inputs and `--quiet` on cluster deletion; the
   rest is comments.
4. Create the whole-contig BED and put the scripts where the config expects them. The full run
   reads its scripts from its own folder, `hail_in_wdl_full_chrX/scripts/`, so the 5 Mb scripts in
   `hail_in_wdl/scripts_v2/` stay as they ran.
   ```
   B=gs://fc-secure-6e8dde96-a72b-47ce-af63-92cadc8fb754/slee
   printf 'chrX\t0\t156040895\n' | gsutil cp - $B/hail_in_wdl/resources/chrX.full.bed
   gsutil cp full_chrX/scripts/*.py $B/hail_in_wdl_full_chrX/scripts/
   for f in Step1_2_Site_Stats Step3_Filter_Rename_Combine Step4_Densify_Export Eval_Callset; do
     echo "$f $(gsutil cat $B/hail_in_wdl_full_chrX/scripts/$f.py | md5sum)"
   done
   ```
   Expected checksums:

   | Script | md5 |
   |---|---|
   | `Step1_2_Site_Stats.py` | `3e1cc5c4ece0330c1ab71eb9f4ef8e53` |
   | `Step3_Filter_Rename_Combine.py` | `d1ef54ad66704170c40c257fd612bc76` (was `bafebade...` on the first run) |
   | `Step4_Densify_Export.py` | `3110e35c1d0ba4d5fc682d2b933a820c` (index now optional; the full-chrX run used `6225e238...`) |
   | `Eval_Callset.py` | `037ad1cd607f4c44fd7ce286f2b5817c` (not run unless `eval_sample_names` is set) |
5. Autoscaling has never run in this pipeline. Submit the 200 kb region once with the two policy
   inputs set (section 2, same output folder rule: use a new one). A permission or flag problem
   shows at cluster start, within minutes.

**Submit** with `full_chrX/inputs_full_chrX.json`. Against the 5 Mb panel build it changes:

| Input | Value | Why |
|---|---|---|
| `bed_url` | `.../resources/chrX.full.bed` | whole contig |
| `output_bucket_path` | `.../outputs/full_chrX` | the statistics have fixed names; a shared folder would overwrite the 5 Mb tables |
| `run_site_stats` | `true` | new region |
| `write_tabix_index` | `false` | Hail's index is a single-threaded scan of the merged VCF, about a day at this size; nothing downstream needs it |
| `export_aou_only` | `false` | a second Step 4 (about 75% of Step 4's cost); two 52-worker clusters would also exceed the local SSD limit |
| `master_machine_type`, all steps | unset (WDL defaults: `n1-highmem-32`, `n1-highmem-64` for Step 4) | a 64 GB master is untested as a driver at this size |
| `time_to_live_minutes`, Steps 1 to 4 | `4320` (3 days) | A hard limit on cluster age: Dataproc deletes the cluster then even if the job is running. Estimates are 7 to 12 h per step, so 3 days is ample, and it caps what a hung 52-worker cluster can cost (about $20 an hour) at roughly $1,500. Step 3's WDL default is 7 days |
| `autoscaling_policy` | `hail-autoscale-w2-s50` | Steps 3 and 4 |
| `autoscaling_policy_site_stats` | `hail-autoscale-w2-s30` | Steps 1 and 2 |

`filter_spec`, `filter_tag`, the sex tables and `mask_xy_nonpar_hets` are as in the 5 Mb build.
`eval_sample_names` is empty; set it to the 50 truth samples only if the filters are to be scored
outside the 5 Mb region (follow-up 2), at roughly 10 more cluster-hours.

**Expected**

| Step | Workers | Estimate |
|---|---|---|
| Step 1 | 2 + up to 30 | 7 to 8 h |
| Step 2 | 2 + up to 30 | 4 to 5 h, alongside Step 1 |
| Step 3 | 2 + up to 50 | 4.5 to 5 h |
| Step 4 | 2 + up to 50 | 10.5 to 12 h |

About 1 to 1.3 days in all, and roughly $500 to $590 of compute (the 5 Mb build was billed $17.67
for Steps 1 to 4; site count scales by 27, length by 31). Storage and rework after preemptions are
extra. Assumptions: work scales with site count, speeds up in proportion to workers, and the
combined VDS is partitioned as finely as at 5 Mb (195 partitions there).

**While it runs**

- Each step's Dataproc driver output is in the Terra task's `stderr`. Lines worth checking:
  Step 1 and 2 `... sites; sparse statistics written`; Step 3 `AoU sites: ...; pass: ...; kept: ...`
  (about half the sites failing is expected: most are singletons); Step 4
  `combined VDS: N variant partitions` and `XY labels: ...` with nearly all XY samples matched.
- Clusters are named `aou-anvil-merge-chrx-hail-step<N>-...`. If a task is aborted in Terra its
  cluster is not deleted. Delete it by hand:
  `gcloud dataproc clusters delete <cluster-name> --project terra-07e91eb0 --region us-central1 --quiet`

**If a step fails**

- Steps 1 and 2 done, Step 3 or 4 failed: resubmit with `run_site_stats = false` and the same
  output folder. If Step 3 got as far as writing the combined VDS, use a new `filter_tag` or delete
  that VDS first: the combiner will not overwrite a finished one.
- There are no restart points inside a step. A failed Step 3 or Step 4 starts again from its beginning.

**Known risks at this size** (none seen at 5 Mb)

- Step 4 runs 8 densify tasks per 45 GB executor; this held at 5 Mb with tasks of the same size.
- Preemptible workers lose long tasks; lost tasks rerun, at a cost in time.
- The final VCF is joined from its parts on the driver, one after another: 1 h 27 min for 205 GiB,
  during which the cluster scales down and looks idle. `merge time` in the log marks the end.
- Whether Terra limits how long a single task may run has not been checked.

After this run: phase with the sharded Beagle workflow (`beagle/RUNBOOK_PHASING.md`), with
`run_par2 = true`. Estimate for chrX: Beagle about 13 h across 13 shards in parallel, ligation 2 to
4 h, normalisation 5 to 6 h, bref3 40 to 60 h (one pass, one file; the long pole), so about 3 days
for the non-reshaped panel. The Reshape stage is not estimated.

### Autoscaling (optional)

By default every Hail step starts a fixed cluster (2 workers + 8 preemptible). To let Dataproc
add and remove preemptible workers instead, create a policy once and name it in the inputs.

```bash
cat > hail-autoscale.yaml <<'YAML'
workerConfig:
  minInstances: 2
  maxInstances: 2
secondaryWorkerConfig:
  minInstances: 0
  maxInstances: 50
basicAlgorithm:
  cooldownPeriod: 120s
  yarnConfig:
    scaleUpFactor: 0.2
    scaleDownFactor: 0.5
    gracefulDecommissionTimeout: 1200s
YAML
gcloud dataproc autoscaling-policies import hail-autoscale-w2-s50 \
    --source hail-autoscale.yaml --project terra-07e91eb0 --region us-central1
```

Then set `"RunAoUAnvilMergeFilterAndQc.autoscaling_policy": "hail-autoscale-w2-s50"`. With it set:

- every Hail step (1, 2, 3, 4, AoU-only 4, evaluation callset) uses the policy, and each task's
  `num_preemptible_workers` is ignored. `""` (the default) keeps the fixed counts;
- keep `num_workers` at the policy's primary count (2 above), and create the policy in the same
  project and region as the workflow's `gcs_project` and `region`;
- `maxInstances` is the cost ceiling. Check the project's preemptible CPU quota covers it
  (50 x n2d-highmem-8 = 400 vCPUs);
- Steps 1 and 2 run at the same time and share the project's quotas, so they can take their own
  policy with a lower ceiling: `"RunAoUAnvilMergeFilterAndQc.autoscaling_policy_site_stats"`
  (defaults to `autoscaling_policy`). A policy cannot be set for any other single step: the
  workflow passes it to every call, so the tasks' own `autoscaling_policy` inputs are not settable.

Not yet run: try it on the 200 kb region first. Two things could fail at cluster start, both
immediately and with a clear message: the workflow's service account lacking permission to use
autoscaling policies, or this Hail version's `hailctl` rejecting the flag.

## 10. If something fails

| Symptom | Likely cause |
|---|---|
| Step 1/2 exits with "No VDS sample matched an XX (or an XY) label" | sex table IDs do not match the VDS (AnVIL: no `_C` suffix) |
| Step 3 exits with "unknown filter ..." | typo in `filter_spec`; it is checked before the cluster does any work |
| Step 3 fails in the combiner saying the output exists | this `filter_tag` was already used in `<OUT>`; pick a new one |
| Step 3 exits with "No site passes the filters" | a threshold is too strict, or `aou.min_ac` was switched off (sites below `dense_min_ac` then have no dense statistics) |
| One task of a Step 3 stage runs for hours while the rest finished | one cohort has reference rows where the other has none, and the combiner put them all in one partition. Fixed for padding (200 kb) and for stretches with no kept site (centromere, full chrX); make sure the Step 3 script is the current one. To find a new case, count reference rows per megabase in the two filtered VDSs |
| Cluster creation fails with "Quota 'LOCAL_SSD_TOTAL_GB_PER_VM_FAMILY' exceeded" | something else holds the local SSD quota: usually a `VcfdistEvaluation` run whose subset tasks use `LOCAL` disks, or clusters left behind by an aborted run (`gcloud dataproc clusters list`); each cluster here needs 3,750 GB and three start at once |
| Executors never start, job hangs at 0 tasks | `executor_memory` does not fit `worker_machine_type` |
| A rerun finishes instantly with stale outputs | call caching returned old path strings; turn caching off for that submission |
| `filter_sweep.py` warns that under 90% of matched SNPs were found | statistics and evaluation callset come from different regions or runs |

## Follow-ups after the 5 Mb evaluation (in priority order)

### 1. Why the combined panel has fewer indel calls

Done: the original, final AoU-only and final AoU+AnVIL panels were re-scored on split, left-aligned
VCFs with the same 50 samples. Normalisation changed every measure by 0.1 point or less, so the
lower indel recall of AoU+AnVIL (3.3 points in PAR1, 5.4 in non-PAR, in all 50 samples) is a real
difference between the panels.

Cause, confirmed on the two Step 4 VCFs: Step 4 drops sites with more than 31 alt alleles
(`ALT_MAX`, inherited from the original Step 5b), and in the combined panel that count is taken
after AoU and AnVIL alleles are merged. 273 positions in the AoU-only panel are missing from the
combined one; they have up to 31 alt alleles in AoU alone, and the average benchmark sample carries
a non-reference allele at about 223 of them. Calls there are of low precision, so losing them
lowers indel recall and raises indel precision. The original panel was built with the same rule, so
the original-against-final comparison is not affected.

The check that found it:

```bash
for p in aou-only aou-anvil; do
  gsutil cat <OUT>/$p.final.step5b.ehf03-anvildp6.chrX.vcf.bgz | bcftools query -f '%POS\t%ALT\n' > $p.sites
done
awk 'NR==FNR{seen[$1]; next} !($1 in seen){print $1, gsub(/,/,",",$2)+1}' aou-anvil.sites aou-only.sites > missing.txt
```

Further checks: no position is in the combined panel only, so apart from these 273 the two panels
cover the same positions. 203 of the 273 have 17 to 31 alt alleles in AoU; 70 have 16 or fewer (21
have 10 or fewer, so AnVIL adds 20 or more alleles there; not looked at individually).

Decision (30 November): leave the cap as it is, to keep chrX treated like the autosomes. Consequences
to remember:

- The indel rows of the AoU-only against AoU+AnVIL comparison reflect site content, not AnVIL
  haplotypes. If that comparison is revisited, first remove the positions in `missing.txt` from the
  phased AoU-only VCF (before splitting and left-aligning) and re-run vcfdist on it.
- The cap removes more sites as cohorts are added. If it is revisited, the options are per cohort
  (as Steps 1 and 2 do), the merged site (as now), or no cap.

Still to do for the report: attribute each truth SNP missing from the original panel to the filter
that removed it (needs that run's per-variant vcfdist outputs), and drop the interim (post-report)
filters from the remaining tables.

### 2. Excess-het threshold where it matters

Build the statistics (`run_panel=false`) for a few Mb of non-PAR containing X/Y-homologous sequence
(the X-transposed region, roughly chrX:89-93 Mb; check the coordinates). Look at how many sites
`both.excess_het_f=-0.3` removes there, and at the AnVIL male het fraction.

### 3. Multiallelic sites lost to excess-het

Result on the 5 Mb region: 59 sites are removed by the excess-het test alone, and three of them
carry a well-behaved second allele (chrX:457,623, chrX:499,005, chrX:2,827,053). Per-allele masking
was not built. Repeat the check on the region from item 2:

```bash
python3 check_multiallelic_excess_het.py \
  --aou-stats <OUT>/chrX.step1.aou.site_stats.tsv.bgz \
  --anvil-stats <OUT>/chrX.step2.anvil.site_stats.tsv.bgz \
  --filter-spec both.excess_het_f=-0.3,anvil.nonpar.min_avsad=6
```

The script needs `filter_sweep.py` in the same folder. It lists each site removed by the excess-het
test alone, the cohort whose test fails, and any bystander allele (|F| < 0.1, at least 100 hets, not
failing itself). If bystanders are numerous there, the fix is per-allele masking in Step 4: keep the
site, drop the failing allele, and set calls carrying it to missing.

### 4. PAR2

Representation check in both cohorts and a build of the region.

### 5. Scaling plan for all of chrX

Decided 12 Dec 2026: larger autoscaled clusters, not scattering by interval. See section 9.

### 6. A fairer test of what AnVIL adds

The 50 benchmark samples are AoU participants already in the panel. An imputation test on held-out
samples, or benchmark samples from outside AoU, measures the panel's actual use.

### 7. Lower priority

- The 0.35-point offset between the sweep and vcfdist's summary.
- An independent recount of multiallelic excess-het counts.
- The 439 AnVIL samples without a sex label.
