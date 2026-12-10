# Stage 2 preparation

## Frozen outcome

`results/stage2/frozen_dincer_coverage.csv` holds one value for each of the 34 left Desikan–Killiany parcels. The denominator is the count of left `fsaverage` cortical-mask vertices assigned to the parcel by `lh.aparc.annot`. The numerator counts those same vertices present in Dincer’s released label. The script repeats the Stage 1B surface-coordinate check, compares every parcel count to the verified Stage 1B table, and keeps valid zero-coverage parcels. The 17 zeros are observed absence of retained signature vertices at the published threshold. Stage 1 and Stage 1B decisions remain in force. [Dincer et al.](https://doi.org/10.1016/j.nicl.2020.102491)

## GWAS and expression rules

- **Variant-to-gene mapping.** Use Bellenguez et al. (2022) Supplementary Table 5 from the pinned publisher workbook. Retain rows with combined Stage I + II p < 5 × 10⁻⁸ and use the authors’ nearest protein-coding gene assignment (GENCODE 33 on GRCh38, rsIDs from dbSNP 153). Retain the original gene label, rsID, chromosome, position and p value. The two `IGH gene cluster` rows do not name a single protein-coding gene and are kept in the mapping audit without assigning a gene. Deduplicate symbols so each gene has one vote. The `APOE` locus is absent from this source table of clumped hits and was not added manually. The Bellenguez study includes clinical and proxy cases. The labels identify proximity to associated variants and do not establish causal genes. [Bellenguez et al.](https://doi.org/10.1038/s41588-022-01024-z) · [GWAS Catalog accession GCST90027158](https://www.ebi.ac.uk/gwas/studies/GCST90027158)
- **AHBA.** Use all six public adult AHBA donor microarrays with abagen commit `dc4a007e4e902e51f97251390c8d1bbf7e58c6d3` and pinned dependencies. For tissue assignment, retain only left cortex in the pin-verified group DK volume in MNI space. Retain the atlas hemisphere and cortical metadata, use corrected AHBA MNI coordinates and abagen’s 2 mm volumetric matching tolerance. The source surface and volume are linked by matching the named DK labels, IDs and hemisphere. The procedure does not project the surface ROI into MNI space. [AHBA](https://doi.org/10.1038/nature11405) · [abagen](https://doi.org/10.7554/eLife.72129)
- **abagen preprocessing.** Reannotate probes, retain probes above background in at least half of the considered tissue samples, and choose one probe per gene by differential stability across donors. The probe filtering and selection step precedes regional assignment and can use tissue outside the final left-cortical target. Use scaled robust sigmoid normalization across genes within a sample and across samples within donor and cortical class for each gene. Normalize atlas-matched samples, average samples within each donor and parcel, then average equally across available donors per parcel and gene. No mirroring or parcel imputation.
- **Gene matching and score.** Trim and uppercase symbols on both sides, then require an exact match. Do not expand aliases. The expression table contains all matched candidate genes. For the score, exclude genes that are missing in any sampled parcel or constant across sampled parcels. Z-standardize each included gene across expression-covered parcels using the population standard deviation. Within each parcel take the unweighted mean of these standardized genes. Use the same included genes everywhere and leave entirely unsampled parcels missing. The score describes normative expression rather than individual genetic risk or case–control gene expression.

## Reproduce

From this project directory, using Python 3.12:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-stage2.txt
python scripts/freeze_stage2_outcome.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/build_stage2_expression.py --fetch
```

The existing Stage 1 and Stage 1B source caches are required for the outcome and atlas verification. See `README.md` and `STAGE_1B.md` to reproduce those caches. The Stage 2 command downloads missing source archives, verifies their checksums and extracts the required files into a disposable directory. Allow around 1.7 GB for compressed inputs and 4.3 GB of additional scratch space. Pass `--scratch-dir` to use a different writable scratch volume. Omit `--fetch` for an offline run with cached files. Raw input bytes remain in the Git-ignored data directory. Preparation uses no random operations. The pinned abagen commit includes upstream pandas 2 compatibility fixes for axis labels and donor aggregation.

`results/stage2/` contains the frozen coverage, matched expression, one-to-one aligned inputs keyed by atlas ID and hemisphere, variant mapping, gene matching, donor counts and verification summaries. `stage2_config.json` freezes preprocessing settings. `STAGE_2_ANALYSIS_PLAN.md` specifies the proposed association and spatial null. No association or spatial null was run.

## Verification results

The recorded outcome is 14,157 selected vertices over 149,953 eligible vertices, distributed across 34 parcels with 17 valid zeros and no missing outcomes. The planned null’s sphere and white surface match at all face indices. The outcome was independently regenerated and both files matched byte for byte.

The 83 variants yielded 76 unique single-gene assignments. Of 15,633 processed abagen gene columns, 65 matched the candidate set. Eleven missing symbols are listed in `expression_checks.json`; none of the 65 matched genes had missing values after donor averaging or was constant. All 34 parcels joined and their scores were independently reconstructed from the saved expression table. The six donors contributed 1,224 left cortical samples. Thirty-one parcels had six donors, pars orbitalis and temporal pole had four each, and the frontal pole had one donor and four samples. Donor-level gaps are reported separately from group-level expression completeness.
