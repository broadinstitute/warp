# ReblockGVCF: chrM records in DRAGEN gVCFs (NA12878.bge Scientific test failure)

Date: 2026-12-08

## TL;DR

With the new GATK image (`ah_var_store` build `44df4e2`), ReblockGVCF passes DRAGEN SQ-only chrM
variant records through unchanged (ALT allele, FILTER, AD/AF/SQ, no GQ/PL), because
`regenotypeVC` returns early on `isSomaticStyleGenotype` (added in broadinstitute/gatk#9445).
GATK 4.6.1.0 turned each of them into a GQ0 hom-ref block, which is what our truth data holds and
what the GATK author described as the intended behavior.

So the code and the intent disagree: either GATK should send these records to GQ0 blocks instead
of passing them through, or pass-through is acceptable and we regenerate truth for the one
affected test sample (`NA12878.bge`, our only DRAGEN input).

## Summary

The ReblockGVCF Scientific test fails on one sample of 14, `NA12878.bge`, after the GATK image
moved from `us.gcr.io/broad-gatk/gatk:4.6.1.0` to
`us-central1-docker.pkg.dev/broad-dsde-methods/gvs/gatk:2026-10-09-gatkbase-lite-eb22e934c887`
(built from GATK branch `ah_var_store`, commit `44df4e2`).

The only differences are on chrM. The new GATK build writes the DRAGEN chrM variant records to
the output unchanged. The old GATK turned each of them into a reference block with genotype
quality 0 (GQ0). The truth file was made with the old GATK on 2026-01-30.

The new build does what its code and its tests say. That behavior does not match the intent the
GATK author described to us (GQ0 reference blocks on chrM). Someone has to choose between the
two; see [Decision](#decision).

## Background

### What ReblockGVCF does

A gVCF records, for every position, either "variant here" or "looks like reference", with a
confidence score. ReblockGVCF shrinks the file. It merges reference stretches into blocks, and it
demotes low-confidence variants to "reference, confidence 0" (a GQ0 block). To do that it needs
the germline confidence fields, GQ and PL.

### Why chrM records are "somatic-style"

Nuclear DNA comes in two copies, so a variant is on 0, 1 or 2 copies. GQ and PL score which of
those three states is right.

Mitochondrial DNA is different. Each cell has hundreds to thousands of copies, and a variant can
be in any fraction of them (0.1%, 30%, 100%). That is the same problem as finding a tumor
mutation in a mix of cells. So DRAGEN calls chrM with its somatic-style caller, which reports an
allele fraction (AF) and a somatic quality (SQ) instead of GQ and PL. The sample is not somatic;
only the calling method is.

### GQ and SQ: one or the other?

In the bge input, it is one or the other:

- chrM variant records have FORMAT `GT:SQ:AD:AF:F1R2:F2R1:DP:SB:MB`, with no GQ and no PL.
- Records on the rest of the genome have GQ and PL, and no SQ.

According to the GATK author, older DRAGEN versions wrote GQ on chrM and newer ones switched to
SQ. We did not check whether any DRAGEN version writes both on one record. If one does, the new
GATK code treats that record as germline and reblocks it as usual, because its test for
"somatic-style" is "has SQ, and has neither GQ nor PL".

## What each GATK version does with an SQ-only chrM record

| | Output for a chrM variant record |
| --- | --- |
| Old, 4.6.1.0 | A single-site `<NON_REF>` reference block, `GT:DP:GQ 0/0:<depth>:0`. The ALT allele, FILTER and the AD/AF/SQ fields are gone. |
| New, `44df4e2` | The input record, unchanged: ALT allele, FILTER (`PASS` or `lod_fstar`), and `GT:AD:AF:DP:F1R2:F2R1:MB:SB:SQ`. No GQ or PL is added. |

Example, chrM:16421:

```
new:   chrM  16421  .  A  T,<NON_REF>  .  lod_fstar  DP=3840;...  GT:AD:AF:DP:F1R2:F2R1:MB:SB:SQ  0/1:3660,5,0:0.001,0.000:3665:...:4.50
truth: chrM  16421  .  A  <NON_REF>    .  .          END=16421    GT:DP:GQ                        0/0:3840:0
```

### Why

- **Old GATK.** `shouldBeReblocked` returns true for a record with no PL, so every SQ-only
  variant goes to `lowQualVariantToGQ0HomRef` and becomes a GQ0 reference block.
- **New GATK.** `ReblockGVCF.regenotypeVC` starts with a pass-through:

  ```java
  // Somatic-style records (e.g. DRAGEN mitochondrial output) do not provide diploid GQ/PL data,
  // so pass them through untouched instead of applying reblocking logic.
  if (isSomaticStyleGenotype(inputGenotype)) {
      vcfWriter.add(originalVC);
      return;
  }
  ```

  GATK commit `c5f023e5e` (broadinstitute/gatk#9445) added it. The GATK integration test
  `testDragenMitochondrialSQPassthrough` asserts that SQ records come out unchanged, with no GQ
  or PL added.
- **A possible source of the mismatch with the stated intent.** The branch holds two separate
  DRAGEN fixes that handle records in opposite ways. SQ-only records (our chrM case,
  broadinstitute/gatk#9445) are copied through unchanged. DRAGEN "targeted-caller" records,
  which have no `<NON_REF>` allele (broadinstitute/gatk#9453), are replaced with a GQ0 0/0
  block. So "replace with GQ0 ref calls" is real behavior in this build, but it applies to the
  second kind of record, not to ours. That this explains the GATK author's description is our
  guess, not something we confirmed.

## What we ruled out

- **The image lacks the fix.** The pass-through is present at `44df4e2`. Between `44df4e2` and
  the head of `ah_var_store`, `ReblockGVCF.java` changes only in how it logs negative GQ values.
- **`--add-site-filters-to-genotype` causes it.** A run with `move_filters_to_genotypes: false`
  (Terra submission `90fa2dc5-4b74-4cd6-8ece-639a83bb7e91`) still passes the chrM records
  through. That run's much larger diff is the `FT` field missing genome-wide, as expected with
  the flag off.
- **The truth is wrong or stale.** A run from master, with the old image, passes against it.

## Scope: edge case or general?

It is general for DRAGEN data. Every gVCF from a DRAGEN version that writes SQ on chrM behaves
this way, on every chrM variant record.

It looks rare only because `NA12878.bge` is the one DRAGEN sample among the 14 Scientific tests.
The other 13 have GQ and PL on chrM and their outputs are identical between the two images.

The effect is limited to chrM, a few dozen records per sample.

## Decision

1. **GQ0 reference blocks are the intended output.** GATK needs a change so that somatic-style
   records go to `lowQualVariantToGQ0HomRef` instead of the pass-through, followed by a new image
   and a new pin in `ReblockGVCF.wdl`. The current bge truth stays valid.
2. **Pass-through is acceptable.** Regenerate the bge truth with the new image, and correct the
   ReblockGVCF 2.4.5 changelog entry, which says the image update does not change outputs.
   First check that downstream joint genotyping accepts chrM records with no GQ and no PL.

**Outcome (2026-12-09):** option 2 was chosen. The unreleased ReblockGVCF 2.4.5 entry was
replaced by a single 2.5.0 entry (minor bump) that describes the new chrM behavior. The bge truth still has to be regenerated with the new image.

## Not checked

- Whether downstream joint genotyping (GenomicsDB import, GVS ingest) tolerates SQ-only records.
- Whether any DRAGEN version writes both GQ and SQ on one record.
- GATK was not run locally. The conclusions rest on the GATK source at `44df4e2` and on three
  Terra runs: the failing CI run (`0afe0ae5-6ebc-4efe-b34e-14a2783df628`), the master run, and
  the flag-off run.
