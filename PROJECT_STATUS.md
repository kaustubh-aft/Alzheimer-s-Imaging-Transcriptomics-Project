# Project status

## Final closeout · 10 December 2026

**Closed with both spatial-null no-go verdicts.** The results establish that the two tested null models failed their locked checks. The biological association remains untested. Neither observed cross-map correlation nor any project p-value was computed.

- Stage 3 reproduced all 34 left Desikan–Killiany coverage fractions and expression scores. Dincer’s signature covered 14,157 of 149,953 eligible vertices. All 17 zero-coverage parcels were valid observations. [Methods review and locked rotation criteria](STAGE_3_METHODS_REVIEW.md)
- Only 6,608 of 9,999 signature rotations passed all three shape checks, below the required 9,000. Every draw preserved signature size and all parcel denominators. The audit associated failures with eligibility-boundary contact and documented patch splits, losses, joins and relative size changes. [Geometry summary](results/stage4/geometry_summary.json) · [Gate verdict](results/stage4/gate.json) · [Patch audit](results/stage4/PATCH_AUDIT.md)
- All four rank semivariogram bins passed under the fixed-signature follow-up. The signed Moran’s I gaps were −0.200204 for 34 parcels and −0.193469 for the 33-parcel frontal-pole sensitivity, exceeding the locked absolute 0.150 tolerance. Rank matching preserved Moran’s I. The alternative covariance missed the one-hop target by +0.310855, exceeding the 0.100 entry tolerance. False-positive rates and Monte Carlo confidence bounds were not estimated. [Locked follow-up protocol](results/stage4/FOLLOWUP_SPATIAL_NULL_PROTOCOL.md) · [Validation report](results/stage4/followup_validation/VALIDATION_REPORT.md) · [Rank-fit results](results/stage4/followup_validation/rank_fit.csv)
- The replay reproduced ten machine-generated files byte for byte. The original Git revision, runner fingerprint and BLAS build were unavailable for independent comparison. The edge diagnostic found smaller neighboring rank differences and greater degree-weighted squared ranks in the surrogates. The five largest negative edges accounted for 29–30% of negative edge mass. The one observed expression map provides insufficient evidence for selecting a replacement covariance. Independent expression maps or donor-level data could inform a separate future protocol. [Replay report](results/stage4/followup_validation_replay/REPLAY_REPORT.md) · [Replay provenance](results/stage4/followup_validation_replay/replay_provenance.json) · [Edge report](results/stage4/followup_null_diagnostic/EDGE_DIAGNOSTIC_REPORT.md)
- All 57 frozen handoff entries verified. The earlier status log is a living record. The handoff README is retained byte for byte for the historical checks. [Reproduction commands](README.md#reproduction) · [Handoff checksums](results/stage4/verified_handoff.sha256) · [Closeout checksums](CLOSEOUT_SHA256SUMS.txt)

## Stage 1 verified on 10 December 2026

- **No-go for a primary left Desikan–Killiany phenotype.** NeuroVault 1818 image 28271 is an unthresholded signed SPM t-map for grey-matter volume in 29 pathologically confirmed late-onset Alzheimer’s cases versus 40 older controls. Negative t indicates loss in cases.
- All 34 left cortical parcels fall inside the image field of view under nominal world-coordinate alignment. Finite, nonzero coverage is 60.1–99.7% per parcel, with a median of 82.1%. The exact DARTEL-to-atlas registration and model mask could not be established.
- **Fallback verified for bilateral regional corroboration.** Wuestefeld et al. (2024), BioFINDER-2 supplementary Table 4, supplies 14 published structural MRI comparisons, including five bilateral DK composite thickness measures. The table cannot supply a left-only 34-parcel phenotype.
- All 10 freshly downloaded inputs matched their SHA-256 hashes. A repeat run from those inputs reproduced all three output files byte for byte.
- Public inputs, source versions and SHA-256 hashes are in `SOURCES.json`. Source bytes are stored under the Git-ignored `data/raw/`. See `results/` for the map audit, 34-parcel overlap and fallback table.

## Historical Stage 1 limitation

The signed NeuroVault phenotype remains blocked pending a confirmed atlas-space transform with a model mask, or a published hemisphere-specific parcel table. The later stages below document the separate thresholded Dincer phenotype and gene processing.

## Stage 1B verified on 10 December 2026

- **Go for thresholded left-cortical localization only. No-go for signed whole-left-DK effect comparison.** Dincer et al. (2020), Fig. 2A, supplies a public left `fsaverage` label from an age- and sex-adjusted cortical-thickness contrast (54 amyloid-positive clinical LOAD cases vs. 381 amyloid-negative cognitively normal controls). The paper does not document individual symptom-onset age ≥65 as an inclusion rule. [Paper](https://doi.org/10.1016/j.nicl.2020.102491) · [Public label release](https://github.com/benzinger-icl/ADcortsig-roi/tree/1d3fb54cfc48d2cd0e9e8e5804173ba22bbe80e7)
- All 14,157 label vertices match left `fsaverage` white-surface indices and coordinates within 0.000841 mm. All 34 left DK labels match. The published vertex-wise p < 0.005 and cluster-wise p < 0.001 mask spans 17 parcels and 9.44% of the labelled DK cortical vertices. The public file stores membership only, with no signed effects anywhere.
- The fallback supports a future localization question about a selected cortical-thinning signature. It cannot answer how signed grey-matter loss magnitudes vary across all 34 parcels. The five bilateral BioFINDER-2 composites remain secondary corroboration.
- Source versions, checksums, checks and reproducibility instructions are in `SOURCES_STAGE_1B.json`, `STAGE_1B.md` and `results/stage1b/`. Stage 1 reproducibility files and the NeuroVault no-go are preserved. Map agreement and gene processing were not run.

## Stage 2 verified on 10 December 2026

- Froze 34 Dincer signature coverage values with 14,157 selected vertices out of 149,953 eligible left DK vertices. Parcel counts and alignment match Stage 1B. There are 17 valid zero-coverage parcels and no missing outcomes. A fresh outcome run reproduced both outcome files byte for byte.
- The pinned Bellenguez GWAS table supplied 83 significant variants and 76 distinct single-gene assignments after deduplication. Abagen matched 65 genes. The six AHBA donors contributed 1,224 assigned left cortical samples. All 34 parcels had expression after donor averaging, with no missing cells among the matched genes and no missing scores. The frontal pole had four samples from one donor. The two other parcels with incomplete donor representation had four donors each. The per-donor log preserves unequal coverage and missing values before averaging.
- Verified a one-to-one join by atlas ID and hemisphere and independently reconstructed the expression score from the saved gene table. Inputs and checks are in `results/stage2/`. Source versions and hashes are in `SOURCES_STAGE_2.json`. The Stage 1 and Stage 1B decisions and artifacts are preserved.
- `STAGE_2_ANALYSIS_PLAN.md` specifies Spearman ranks with tied zeros, a fixed missingness mask, and a seeded left-sphere rotation null with the same parcel denominators. BioFINDER-2 remains secondary context. No correlation, map agreement, surrogate generation, or p value was computed.

## Stage 3 methods review · 10 December 2026

- **Conditional go for Stage 4.** Read-only checks reproduced the 34 left parcel fractions, including 17 valid zeros, and all 34 frozen 65-gene scores. The source label has four connected patches and 3,032 eligible boundary edges.
- `STAGE_3_METHODS_REVIEW.md` specifies the identity, count and shape checks required before inference, the 34-parcel primary Spearman test, and one sensitivity excluding left frontal pole from both observed and null correlations. Stage 4 spatial fidelity remains untested. Stage 3 generated no surrogates, map agreement or p-values.

## Stage 4 spatial-null check · 10 December 2026

- **No-go for correlation testing with the prespecified spatial null.** All 58 handoff files matched their recorded SHA-256 values before this status update. No required input was missing. The uploaded status matched the workspace copy. The Stage 3 replay reproduced all parcel counts and scores and the original four patches.
- Identity preserved every selected vertex and every parcel fraction. All 9,999 rotations preserved 14,157 distinct eligible vertices, the frozen 34 denominators and the boundary-edge tolerance. Exactly 7,044 retained four major patches and 7,769 passed the component-share criterion. Only 6,608 (66.09%) passed jointly, below the required 9,000. Neither correlation nor a p-value was calculated.
- See `results/stage4/geometry_summary.json` for the full diagnostics. The directory also holds rotations, per-draw counts and component sizes, the verification log, checksums and software versions. Reproduce in the pinned Stage 2 Python environment with a C++17 compiler by running `OPENBLAS_NUM_THREADS=1 python -B scripts/run_stage4_geometry.py`, then `python -B scripts/summarize_stage4_geometry.py`. The geometry script uses seed 20261210 and cross-checks its nearest-neighbor implementation against SciPy for identity and the first rotation.
