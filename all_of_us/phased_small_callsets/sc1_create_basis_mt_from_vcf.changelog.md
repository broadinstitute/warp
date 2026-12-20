# aou_beta
2026-12-08 (Date of Last Commit)

* Wired the phased-VCF prototype into a WDL and registered it in .dockstore.yml
* Updated the Hail Dataproc docker image from 0.2.125 to 0.2.134
* Added an optional max_alt_alleles input that drops sites above a total allele count. The comparison is strictly less-than on the total number of alleles including the reference, so a value of 102 retains sites with up to 101 alleles
* Changed the recomputed homozygote count to the field name homozygote_count rather than HC. This matches sc1_create_basis_mt_from_vds.py and avoids overwriting the source phased VCF's own info.HC annotation, whose meaning is still an open question
* Fixed the Dataproc submission so that a failed job fails the task. The previous call discarded the job exit status, which let a failed job report success
* Fixed the basis MatrixTable output path so a non-test run no longer emits a double dot in the name. The path now joins only the non-empty name components, so is_test false yields <version_label>.<task_label>.mt rather than <version_label>.<task_label>..mt. Test-run paths are unchanged
* Validated end to end on phased chr21 test data

# prototype
2026-09-28 (Date of Last Commit)

* Initial prototype of the phased-VCF-input counterpart to sc1_create_basis_mt_from_vds.py
* Imports phased per-chromosome VCF(s) directly via hl.import_vcf instead of reading a VDS -- no LGT/LA densification needed since VCF genotypes are already dense
* Annotates and filters against all 3 UCSC BED files (exome, clinvar, acaf_threshold), recomputes variant_qc/info (AC, AF, AN, homozygote_count)
* Test-only helpers not present in the VDS version: hl.filter_intervals-based --test_intervals, --sample_ids subsetting, enforced gs:// bucket paths, and no-clobber output checks
* Validated interactively against real phased chr21 data -- see sc1_create_basis_mt_from_vcf_validation_notes.md for the test region, methodology, and results
* Not yet wired into a WDL
