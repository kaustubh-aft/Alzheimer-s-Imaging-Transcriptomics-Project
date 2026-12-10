# Stage 1B evidence

## Decision

**Go for a left-cortical comparison of the location of a published, thresholded cortical-thinning signature. No-go for a signed, whole-left-cortex effect comparison.** The verified fallback is Dincer et al. (2020), Fig. 2A, in the authors’ public FreeSurfer label `lh.LOAD.CortSig.label`. The Stage 1 NeuroVault decision is preserved. This stage did not compare disease maps. [Article](https://doi.org/10.1016/j.nicl.2020.102491) · [Pinned author release](https://github.com/benzinger-icl/ADcortsig-roi/tree/1d3fb54cfc48d2cd0e9e8e5804173ba22bbe80e7)

## Source and checks

| Check | Evidence |
| --- | --- |
| Cohort and controls | The discovery contrast uses the Knight Alzheimer Disease Research Center at Washington University in St. Louis, separate from the Harper cohort. The paper labels 54 amyloid-PET-positive, cognitively impaired participants as LOAD. They had baseline CDR 0.5 that persisted or worsened at follow-up. There were 381 cognitively normal controls with CDR 0 and negative amyloid PET throughout observed visits. Mean ages were 76.5 and 65.5 years, respectively. Methods §2.1 and Table 1 document the group rules. An individual symptom-onset age cutoff is not stated for this contrast. |
| Contrast and measure | Methods §2.5 describes a left-hemisphere vertex-wise FreeSurfer general linear model on structural T1 MRI cortical thickness, comparing LOAD with cognitively normal controls and adjusting for age and sex. The 153 cognitively normal amyloid-positive participants contributed to threshold selection and were outside the case–control GLM. The measure is cortical thickness rather than modulated grey-matter volume. |
| Sign and thresholding | The source describes the ROI as a cortical atrophy signature. The chosen left mask uses vertex-wise p < 0.005 and cluster-wise p < 0.001, with the candidate threshold selected using preclinical-versus-control AUROC. Fig. 2B depicts effect direction with blue for lower thickness in LOAD and red for higher thickness. The public repository distributes ROI labels. The inspected left file has five fields per vertex and its statistic column contains only zero. Neither signed effects nor per-vertex p-values are recoverable from this file. |
| Alignment and hemisphere | The author repository documents the label for left `fsaverage`. The file header specifies TkReg RAS. All 14,157 listed IDs are unique, in range and in the left template cortical mask. Their XYZ coordinates at their listed indices match the pinned FreeSurfer left white surface with a maximum Euclidean deviation of 0.000841 mm, within the label’s three-decimal coordinate rounding. The label and DK annotation therefore share the same vertex indices. The voxel-space atlas is not used for geometric registration. |
| Labels and coverage | The 34 names from the public left `aparc` annotation exactly match the project’s left DK label list. Each has a nonempty cortical denominator. Of 149,955 eligible left-cortex vertices, 149,953 have a DK cortical label and two are labelled unknown. All 14,157 signature vertices fall in DK cortex (9.44% of labelled cortical vertices). There are 17 parcels with at least one retained vertex and 17 without. No atlas label is missing. Zero signature membership means no retained vertex at the published threshold. Effect estimates outside the signature are unavailable. |
| Other sources screened | The signed Fig. 2B effects are published as a figure, and no numeric release was identified in the linked author repository. Crane et al. (2024) reports onset age ≥65 and DK volumetry in ADNI, but the public article presents subgroup-specific maps as figures and the DK table reports selected asymmetry measures. Seiger et al. (2018) averages the two hemispheres for its 34 DK thickness estimates. Neither furnished the requested signed left parcel vector. |

[Source paper, Methods §§2.1, 2.3 and 2.5, Tables 1–2 and Fig. 2](https://doi.org/10.1016/j.nicl.2020.102491) · [Template release](https://github.com/mne-tools/mne-data/releases/tag/fsaverage-1.1) · [ADNI subgroup study](https://doi.org/10.1002/alz.13567) · [DK thickness study](https://doi.org/10.1111/jon.12521)

## Research question supported by the fallback

A future analysis could ask where a comparison map localizes relative to the threshold-selected left cortical signature from mild, amyloid-positive clinical LOAD. It could use the released vertex membership or the fraction of cortical vertices retained in each DK parcel. This changes the outcome from signed regional grey-matter loss magnitude to the spatial extent of a selected cortical-thinning signature. It also changes the case definition from pathology-confirmed LOAD with documented onset at or after 65 to the paper’s clinical and biomarker-defined group. The bilateral BioFINDER-2 composites remain secondary corroboration.

## Reproduce Stage 1B

With the project’s pinned Python dependencies installed, run from the project directory:

```bash
python scripts/audit_stage_1b.py --fetch
```

The flag downloads any missing pinned sources. Omitting it verifies the cached inputs and runs the same audit offline. The `fsaverage` reference archive is approximately 196 MB and its three used members are separately pinned. All raw inputs are Git-ignored. The stage uses no random operations and its manifest records a null seed. The old atlas CSV is reused only as a label vocabulary. The script writes `results/stage1b/signature_audit.json` and `results/stage1b/left_dk_signature_coverage.csv`. The fractions are counts of vertices divided by the in-cortex vertex count of each parcel. They are neither surface-area fractions nor effect estimates.
