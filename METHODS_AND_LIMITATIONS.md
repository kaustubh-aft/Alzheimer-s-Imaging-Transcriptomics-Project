# Methods, assumptions, and failed checks

The project asked whether left cortical parcels with higher normative expression of 65 genes mapped from Alzheimer’s disease GWAS loci had more coverage by Dincer’s published cortical thinning signature. The planned statistic was a two-sided Spearman association across 34 left Desikan–Killiany parcels, with a 33-parcel analysis excluding frontal pole. Both spatial nulls failed before inference. The association remains untested.

## From the source data to the maps

| Decision | Assumption and consequence | Record |
| --- | --- | --- |
| Audit the signed NeuroVault contrast first | The original contrast uses a cohort-specific DARTEL template. Nominal overlap with the atlas could be counted, but the exact registration and model mask could not be recovered. The signed left-parcel effect analysis stopped. | [Stage 1 evidence](EVIDENCE.md) |
| Use the Dincer label for localization | The release supplies a thresholded binary label on the left fsaverage white surface. Matching vertex coordinates and atlas labels made coverage measurable. Coverage is the fraction of eligible vertices retained by the published threshold. It carries no signed effect size, and a valid zero only means no retained vertices in that parcel. The study does not document an individual symptom-onset age of at least 65 as an inclusion rule. | [Stage 1B audit](STAGE_1B.md) |
| Build a normative expression score | The GWAS nearest-protein-coding-gene assignment is a mapping rule. It does not establish which gene mediates risk. Of 76 unique named single-gene assignments, 65 matched the AHBA expression table. The final score is an unweighted mean of gene-level z-scores across the parcels. It describes normative regional expression rather than case expression or genetic risk. | [Stage 2 methods](STAGE_2.md) |
| Match region labels across resources | Surface coverage and AHBA data align through the cortical parcel definitions and hemisphere. Coverage counts vertices equally and the planned statistic weights parcels equally. Frontal pole had four assigned samples from one donor, motivating the fixed sensitivity analysis. | [Stage 3 methods](STAGE_3_METHODS_REVIEW.md) |

## Why the spatial tests stopped

| Check | Failure and consequence | Evidence |
| --- | --- | --- |
| Relocate the four-patch signature on the sphere | The hemisphere-wide count was restored after inverse lookup onto eligible targets. This did not ensure that patches retained their shape. Only 6,608 of 9,999 draws passed the three joint criteria, below 9,000. The six replays showed how clipping, eligible-source lookup, and count restoration can change patch connectivity and size. They do not estimate the frequency of each mechanism. | [Rotation gate](results/stage4/gate.json) · [Patch audit](results/stage4/PATCH_AUDIT.md) |
| Hold the signature fixed and simulate expression ranks | Using binary parcel adjacency, a Gaussian graph-diffusion field with one smoothness parameter was mapped to the observed expression values. All four rank-semivariogram bins passed for both masks. The simulated median Moran’s I was still too high, with signed gaps of −0.200204 and −0.193469 against an absolute limit of 0.150. The adjacency abstraction treats any shared eligible mesh edge as a connection and measures distance in parcel hops. | [Locked protocol](results/stage4/FOLLOWUP_SPATIAL_NULL_PROTOCOL.md) · [Validation report](results/stage4/followup_validation/VALIDATION_REPORT.md) |
| Match an alternative covariance for synthetic calibration | The closest one-hop semivariance on the locked alternative grid was 0.811402 versus a target of 0.500547. The +0.310855 gap exceeded 0.100. Calibration stopped before evaluating any false-positive rates. The saved grid does not establish what would happen beyond the searched range. | [Alternative grid](results/stage4/followup_validation/calibration_kernel_grid.csv) |
| Check for a replay, weighting or rank-matching artifact | The replay reproduced all ten generated files byte for byte. Both local metrics used the same edge sets and weights, and rank matching left every rank unchanged. The Moran’s I gap reflects smaller neighboring rank differences and greater degree-weighted squared ranks in the surrogates. The five largest negative contributors accounted for 29–30% of the total negative edge mass, so changing a few edges would lack a strong basis. | [Replay](results/stage4/followup_validation_replay/REPLAY_REPORT.md) · [Edge diagnostic](results/stage4/followup_null_diagnostic/EDGE_DIAGNOSTIC_REPORT.md) |

## Scope and reproducibility

This repository contains analysis code, pinned source manifests, derived parcel tables, methods, diagnostic outputs, and checksum records. The original downloads reside in the Git-ignored `data/raw/` cache. Fetch the pinned files as described in the README or restore verified copies when a source endpoint changes. The historical handoff README is preserved because the validation script checks its original hash.

The results give the reasons for two no-go decisions. They do not estimate the association or its uncertainty. One 34-parcel map provides limited evidence for choosing a spatial covariance family, especially when many edges share parcels. Independent comparable expression maps or donor-level data could help evaluate a future protocol.

[Reproduction commands](README.md#reproduction) · [Final project status](PROJECT_STATUS.md)
