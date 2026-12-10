# Locked follow-up validation replay

The replay reproduced all ten machine-generated original artifacts byte for byte. This includes the 9,999 surrogate rank orders, all per-draw statistics, the spatial-fit intervals, the alternative covariance grid and the pass/fail verdicts. All 57 frozen file checksums matched. The original Stage 4 and the follow-up validation both retain their no-go verdicts.

## Reproduction and provenance

The project has no Git commit or original-run script fingerprint. The replay used the existing runner, SHA-256 `15a061e401ac9f0baf5591e4ab5fc037ab9a0b05c1ee4cf51107dc59378ad03e`. The wrapper changed only its output directory before calling the existing entry point. The protocol hash, seed 20261211, stream keys, grid, selected scale 3.4375, draw count, and parcel order all reproduced. Parcel keys were IDs 1–34 in hemisphere L, with ID 31 removed and ranks recalculated for the sensitivity. The binary symmetric graph and shortest-path matrices matched byte for byte, including the non-row-standardized weights. The weight sums were 178 for the primary graph and 170 for its induced subgraph.

Python 3.12.14, NumPy 1.26.4, SciPy 1.13.1 and pandas 2.2.3 matched the recorded runtime. Nibabel 5.3.2 matched the Stage 2 requirements. The replay used the recorded `OPENBLAS_NUM_THREADS=1` invocation. The original validation metadata does not include a system or BLAS build fingerprint. The replay records these details in `replay_provenance.json`. The wrapper can be rerun using `OPENBLAS_NUM_THREADS=1 python -B scripts/replay_followup_validation.py` in the pinned Stage 2 environment.

## Signed Moran’s I comparison

The gap is the observed expression Moran’s I **minus** the surrogate median. Latent fields and rank-matched surrogates were ranked separately, using the same parcel keys and weights within each analysis. The sensitivity subset the same draws before ranking.

| Analysis | Observed expression I | Ranked latent median I | Rank-matched median I | Signed gap |
| --- | ---: | ---: | ---: | ---: |
| Primary, 34 parcels | 0.284518 | 0.484722 | 0.484722 | **−0.200204** |
| Sensitivity, 33 parcels | 0.287933 | 0.481401 | 0.481401 | **−0.193469** |

All frozen expression scores were distinct. Neither latent fields nor rank-matched maps had ties in either mask. Every draw kept identical ranks after matching, with maximum paired Moran’s I difference exactly zero. Both observed values fell inside the central 95% surrogate intervals but below the medians by more than the locked 0.150 tolerance. All rank semivariogram checks passed.

The alternative covariance’s closest one-hop **mean rank semivariance** was 0.811402 at scale 8 versus a target of 0.500547. The signed achieved-minus-target difference was **+0.310855**. The higher value indicates larger neighboring rank differences than targeted and exceeds the permitted absolute miss of 0.100.

Calibration was not run. Neither observed cross-map correlation nor any project p-value was computed.
