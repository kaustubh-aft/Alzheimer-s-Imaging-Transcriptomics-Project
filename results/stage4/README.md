# Spatial-null validation

Both protocols stopped at their prespecified validation gates. Each randomized a different map and therefore depended on a different assumption about spatial structure.

| Protocol | Observable check | Result |
| --- | --- | --- |
| Relocate the Dincer signature | At least 9,000 of 9,999 rotations must pass all three shape checks. | 6,608 passed. [Geometry summary](geometry_summary.json) |
| Hold the signature fixed and simulate expression | Preserve rank-based dependence across cortical distances and keep the absolute Moran’s I gap within 0.150. | All semivariogram bins passed. The Moran’s I gaps were −0.200204 and −0.193469 for the 34- and 33-parcel masks. [Rank-fit table](followup_validation/rank_fit.csv) |
| Check the alternative covariance for calibration | Match the one-hop semivariance within 0.100 before running calibration. | Missed by +0.310855. [Validation verdict](followup_validation/validation.json) |

The rotation audit traces how patches split, disappear, or join near the eligibility boundary. The expression replay then shows why two statistics computed on the same edges can disagree. Moran’s I reflects both neighboring rank differences and the distribution of rank magnitudes across parcels with different numbers of neighbors.

[Patch audit](PATCH_AUDIT.md) · [Locked follow-up protocol](FOLLOWUP_SPATIAL_NULL_PROTOCOL.md) · [Replay](followup_validation_replay/REPLAY_REPORT.md) · [Edge decomposition](followup_null_diagnostic/EDGE_DIAGNOSTIC_REPORT.md)
