# Stage 4 patch diagnostics

Failures were concentrated among rotations whose **final** signature touched the target eligibility boundary more extensively. In the six reconstructed examples, masking could erase or split patches, restricting the source lookup could reconnect patches by filling from across the source eligibility boundary, and restoring the vertex count could either undo those connections or leave substantial changes in relative patch size.

## All 9,999 saved rotations

| Final selected-to-ineligible mesh edges | Failed / total | Failure rate |
| --- | ---: | ---: |
| 0 | 123 / 2,804 | 4.4% |
| 1–65 | 594 / 2,207 | 26.9% |
| 66–177 | 942 / 2,489 | 37.8% |
| 178–741 | 1,732 / 2,499 | 69.3% |

The median final boundary contact was 183 edges in failures and 31 in passes. These edges count adjacencies to any ineligible vertex, including the medial wall and unassigned vertices. Every rotation met the separate eligible-to-eligible boundary-edge criterion. Of the 3,391 joint failures, 1,161 failed only the major patch count, 436 failed only the relative-size criterion, and 1,794 failed both.

The total number of inverse queries over the source wall did not show the same pattern. Failure rates across its four roughly equal groups were 36.1%, 36.8%, 32.6%, and 30.1%. This count includes all eligible targets, even those far outside the signature. Repeated nearest-source assignments were also common in both groups, with medians of 24,059 in failures and 24,211 in passes. The size of the top-count adjustment was likewise nonmonotonic. The lowest quartile of absolute adjustments failed 77.1% of the time, compared with 5.4% in the third quartile. These aggregate measures cannot locate a split or identify which step produced it.

## Where the patches changed

The replay used the stored rotation matrices, the original mesh, and an independent SciPy nearest-neighbor lookup. It compared four masks in order: full-sphere remapping with ineligible source vertices treated as unselected, clipping that mask to eligible targets, applying the actual eligible-source positive distance rule, and restoring the actual top 14,157 vertices. The first two masks are diagnostic comparisons. Patch counts at each step use the same absolute cutoff of 142 vertices as the final mask. The examples are the median final boundary-contact draw within each result category, plus the first zero-contact pass and failure. All six final masks reproduced the saved 34 parcel counts, sorted patch sizes, relative-size distances, and boundary-contact counts.

| Draw and result | Major patches, full → clipped → positive → final | Evidence |
| --- | --- | --- |
| 4496, pass | 4 → 4 → 3 → 4 | Eligible-source lookup added 2,059 targets over ineligible source locations and joined two patches. Restoring size removed 1,602 vertices and split that component again. The final relative-size distance was 0.037. |
| 5931, too few | 4 → 4 → 3 → 3 | Clipping shrank one patch from 1,523 to 441 vertices. Eligible-source lookup joined its remainder to the largest patch. Removing 899 vertices to restore size left three major patches. |
| 6695, too many | 4 → 5 → 5 → 5 | Target clipping split the original 9,143-vertex patch. Two surviving fragments contained 7,369 and 717 vertices. The final mask still had five major patches and passed the relative-size check. |
| 872, relative sizes only | 4 → 6 → 5 → 4 | Clipping removed 5,549 vertices and fragmented the largest patch. The final size-restoration step added 3,808 vertices. It restored four major patches with sizes 5,609, 3,878, 2,384, and 2,286, compared with the original 9,100, 1,760, 1,726, and 1,571. Relative-size distance was 0.247. Only 33 of those additions were within two mesh edges of the target wall, while 1,613 queried over the source wall. |
| 4, pass with zero final wall edges | 4 → 4 → 3 → 4 | Clipping removed nothing. The eligible-source rule temporarily joined two patches, and restoring size separated them. |
| 191, failure with zero final wall edges | 4 → 3 → 2 → 2 | Target clipping erased the entire 1,941-vertex patch. Eligible-source lookup then merged two surviving patches. Restoring size left two major patches. |

The full-sphere remaps already showed modest changes in vertex counts and patch sizes from resampling, while all six retained four major patches before clipping. This supports masking and the subsequent lookup and size-restoration steps as the immediate sources of the major-count changes in these examples. The saved ensemble CSV stores sorted sizes and aggregate counts without vertex IDs, patch ancestry, or intermediate masks. It cannot establish how often each mechanism occurred, whether failures localize to particular portions of the wall, or how much resampling contributed across all rotations. Final wall contact is an association and can itself change as patches shrink or disappear.

See `patch_audit_examples.csv` for step-level counts and overlaps. Run `python -B scripts/audit_stage4_patches.py` in the pinned Stage 2 Python environment to reproduce the audit.
