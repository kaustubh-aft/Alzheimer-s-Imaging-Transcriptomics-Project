# Follow-up spatial-null validation · 10 December 2026

**No-go under the locked protocol.** Both rank-fit gates failed on Moran’s I. The alternative covariance also missed the required one-hop match, triggering the protocol’s explicit stop before false-positive calibration. These results neither assess alignment with the Dincer signature nor establish whether the fitted test would inflate false positives.

## Integrity and fit

All 57 frozen files matched the recorded handoff hashes. The mutable status log was outside the frozen set. Rebuilding left DK adjacency from the pinned white mesh, cortex label and annotation reproduced all 34 keys and denominators, 89 undirected edges, diameter five and the four recorded hop-bin pair counts (89, 175, 182 and 115). The source signature reproduced all frozen parcel numerators, including 17 zeros. Both graph matrices and their hashes are saved. The normalized covariance matrices had unit diagonals and positive eigenvalues. Each of the 9,999 diagnostic draws retained the exact expression multiset. The 33-parcel diagnostics subset those same maps, then reranked with the frontal pole removed. Direct rank calculations cross-checked the observed diagnostics and three simulated rows.

The fit used 4,096 common template fields per grid value. The best diffusion scale was 3.4375 on the locked 0–8 grid, so the upper-endpoint criterion passed.

| Analysis | Expression rank Moran’s I | Surrogate median | Central 95% simulation interval | Absolute gap | Locked tolerance | Verdict |
| --- | ---: | ---: | --- | ---: | ---: | --- |
| Primary, 34 parcels | 0.285 | 0.485 | [0.227, 0.730] | 0.200 | 0.150 | Fail |
| Frontal-pole sensitivity, 33 parcels | 0.288 | 0.481 | [0.220, 0.717] | 0.193 | 0.150 | Fail |

All four rank semivariogram bins passed the interval and 0.20 median-gap requirements in both masks. Both Moran’s I observations were within their simulation intervals but failed the additional 0.15 gap criterion. The intervals describe variability under the fitted surrogate model. They are not confidence intervals for false-positive rates.

## Calibration entry and verdict

The alternative covariance’s closest one-hop mean on the locked grid was 0.8114 at scale 8, versus the fitted diffusion target of 0.5005. The absolute gap was **0.3109** against the permitted **0.10**. The best alternative was above the independent endpoint, but the gap independently triggered the stop rule.

| Locked criterion | Primary | Sensitivity |
| --- | --- | --- |
| Frozen inputs, anatomy, covariance and marginal integrity | Pass | Pass |
| Diffusion scale below grid maximum | Pass | Pass |
| Four rank semivariogram bins | Pass | Pass |
| Moran’s I interval / absolute gap | Pass / Fail | Pass / Fail |
| Alternative-kernel one-hop match | Fail | Fail |
| At least 2,000 gate passes per calibration scenario | Not evaluated | Not evaluated |
| Simultaneous exact-binomial upper bound ≤0.065 | Not evaluated | Not evaluated |
| Known-parameter control | Not run | Not run |

Calibration stopped at entry. Zero pseudo-observed replications were run, so neither conditional nor unconditional false-positive rates or their Monte Carlo confidence bounds are available for either analysis. The original Stage 4 no-go remains in force. No observed cross-map correlation or project p-value was calculated.

## Reproduction

From the project root in the pinned Stage 2 Python environment, run `OPENBLAS_NUM_THREADS=1 python -B scripts/validate_followup_spatial_null.py`. The runner validates through calibration entry. It writes the input checksums, graph matrices, objective profile, simulated rank orders and diagnostic statistics, rank-fit results, both one-hop model curves, and the machine-readable verdict with seed and package versions. The frozen eligibility criteria and the locked protocol were used as written.
