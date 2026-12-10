# Frozen inputs for the parcel analysis

The planned analysis paired two quantities for each of 34 left Desikan–Killiany parcels. The shared parcel key identifies the anatomical region across datasets. The score and coverage keep their original measurement units.

| Quantity | Definition | Table |
| --- | --- | --- |
| Dincer signature coverage | Selected vertices divided by eligible vertices within each parcel. The 17 zeros indicate that no vertices in those parcels passed the published threshold. | [Frozen coverage](frozen_dincer_coverage.csv) |
| Normative expression score | Mean of across-parcel standardized expression values for 65 matched genes. Nearest-gene annotations came from the Bellenguez GWAS source table. | [Expression by gene](left_dk_expression.csv) |
| Complete parcel pairs | Coverage joined to the expression score on atlas ID and hemisphere. All 34 were available for the planned primary analysis. | [Aligned inputs](aligned_inputs.csv) |

Frontal pole had four assigned expression samples from a single donor. The planned sensitivity analysis excluded that parcel from both maps and reranked the remaining 33. [Donor coverage](sample_counts_by_parcel_donor.csv) · [Stage 2 methods](../../STAGE_2.md) · [Stage 3 review](../../STAGE_3_METHODS_REVIEW.md)
