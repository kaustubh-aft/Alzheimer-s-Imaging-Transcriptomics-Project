# Alzheimer’s imaging-transcriptomics

**Analysis closed. Both spatial-null protocols failed their prespecified checks. The biological association between Dincer signature coverage and the frozen gene-expression score remains untested.** Neither observed cross-map correlation nor any project p-value was computed. [Project status](PROJECT_STATUS.md)

Stage 3 reproduced the coverage fractions and expression scores for all 34 left Desikan–Killiany parcels. The Dincer signature contained 14,157 of 149,953 eligible vertices, and all 17 zero-coverage parcels were valid observations. [Stage 3 methods and locked rotation criteria](STAGE_3_METHODS_REVIEW.md)

- **Signature rotations.** All 9,999 rotations preserved signature size and parcel denominators. Only 6,608 passed all three shape checks, below the required 9,000. Failures were associated with eligibility-boundary contact. The patch audit documents splits, losses, joins and relative size changes. [Gate verdict](results/stage4/gate.json) · [Geometry summary](results/stage4/geometry_summary.json) · [Patch audit](results/stage4/PATCH_AUDIT.md)
- **Fixed-signature expression surrogates.** All four rank semivariogram bins passed for both masks. Observed-minus-surrogate-median Moran’s I was −0.200204 for 34 parcels and −0.193469 for the 33-parcel frontal-pole sensitivity, exceeding the absolute 0.150 tolerance in both. Rank matching left Moran’s I unchanged. The alternative covariance missed the one-hop target by +0.310855 against a 0.100 tolerance, stopping calibration before false-positive rates or Monte Carlo confidence bounds. [Locked follow-up protocol](results/stage4/FOLLOWUP_SPATIAL_NULL_PROTOCOL.md) · [Validation report](results/stage4/followup_validation/VALIDATION_REPORT.md) · [Per-check output](results/stage4/followup_validation/rank_fit.csv) · [Validation verdict](results/stage4/followup_validation/validation.json)
- **Replay and edge diagnostic.** The replay reproduced all ten machine-generated validation files byte for byte. Surrogates had smaller neighboring rank differences and greater degree-weighted squared ranks. The top five negative edge contributions accounted for only 29–30% of negative edge mass. The observed map alone does not justify a replacement covariance. Independent expression maps or donor-level data could inform a separate future protocol. [Replay report](results/stage4/followup_validation_replay/REPLAY_REPORT.md) · [Byte comparison](results/stage4/followup_validation_replay/file_comparison.json) · [Replay provenance](results/stage4/followup_validation_replay/replay_provenance.json) · [Edge report](results/stage4/followup_null_diagnostic/EDGE_DIAGNOSTIC_REPORT.md) · [Edge table](results/stage4/followup_null_diagnostic/edge_contributions.csv) · [Edge provenance](results/stage4/followup_null_diagnostic/provenance.json)

See [Methods, assumptions, and failed checks](METHODS_AND_LIMITATIONS.md) for the full decision trail, including the initial NeuroVault alignment problem and the separate failure at calibration entry.

## What the two nulls ask

The unit of analysis is a cortical parcel. The planned comparison asks whether parcels with higher normative expression of genes mapped from Alzheimer’s GWAS loci tend to contain more of the published thinning signature. Spatial dependence matters because neighboring parcels can resemble one another in both maps. A null must preserve the relevant structure of whichever map is randomized.

The first null held expression fixed and moved a thresholded anatomical pattern. Its central assumption was that rotation and remapping would preserve patch geometry on the eligible cortex. The second held the anatomical pattern fixed and simulated the spatial arrangement of expression ranks. Its central assumption was that a fitted graph covariance could reproduce the relevant rank dependence. Those tests condition on different observations and address different counterfactuals. The [methods and limitations](METHODS_AND_LIMITATIONS.md) explain why neither cleared its prespecified checks.

## Reproduction

Use a disposable copy of the project with the original Git-ignored `data/raw/` cache. Some commands write to the standard results paths. The repository checkpoint identifies the inputs by checksum and requires those exact raw bytes for complete reproduction. [Closeout checksum manifest](CLOSEOUT_SHA256SUMS.txt) · [Historical handoff manifest](results/stage4/verified_handoff.sha256)

### Verify the checkpoint

Run from the project root with GNU `sha256sum`. The closeout manifest checks the repository files before downloading the raw data. Run the handoff check after restoring the raw cache. The handoff manifest lists the previous README and status log. The closeout retains a byte-identical copy of the handoff README. The status log is a living record, excluded from the 57-entry frozen check.

```sh
sha256sum -c CLOSEOUT_SHA256SUMS.txt
# With the raw cache restored:
awk '$2 == "PROJECT_STATUS.md" {next}
     $2 == "README.md" {$2="results/stage4/handoff_README.txt"; print $1 "  " $2; next}
     {print}' results/stage4/verified_handoff.sha256 | sha256sum -c -
```

### Prepare the historical inputs

Stage 1 uses Python 3.12 and its own environment with [requirements.txt](requirements.txt). Source URLs, versions and hashes are in [SOURCES.json](SOURCES.json). The original image alignment findings and bilateral corroboration are recorded in [EVIDENCE.md](EVIDENCE.md).

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/fetch_sources.py
python scripts/audit_map.py
python scripts/extract_fallback.py
deactivate
```

Use `python scripts/fetch_sources.py --verify-only` in the Stage 1 environment to verify its cached input files offline. See [Stage 1B](STAGE_1B.md) and [Stage 2](STAGE_2.md) for source and output details. Stage 1 through Stage 3 use no stochastic preparation. The fetch commands verify exact hashes and can fail if the source bytes change.

In a fresh copy with no `.venv`, create the Stage 2 through Stage 4 environment. The recorded run used Python 3.12.14, NumPy 1.26.4, SciPy 1.13.1, pandas 2.2.3, nibabel 5.3.2 and the pinned abagen commit. If continuing in the same disposable copy after running Stage 1, archive the Stage 1 environment first with `mv .venv .venv-stage1`. [Pinned Stage 2 requirements](requirements-stage2.txt) · [Stage 4 environment](results/stage4/environment.json)

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-stage2.txt
```

With the pinned raw files, the following commands reproduce the Stage 1B audit, Stage 2 preparation and Stage 3 checks. Omit `--fetch` for cached inputs. For a byte-for-byte validation replay, retain the saved frozen tables and verify the handoff hashes before proceeding.

```sh
python scripts/audit_stage_1b.py --fetch
python scripts/freeze_stage2_outcome.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/build_stage2_expression.py --fetch
python -B scripts/review_stage3.py
```

### Reproduce the Stage 4 diagnostics

The geometry runner builds a shared library using a C++17 compiler. The recorded compiler was GCC 14.2.0. It uses NumPy PCG64 seed `20261210` and 9,999 rotations. The expression-surrogate diagnostics use PCG64 root seed `20261211`. The diagnostic stream spawn key is `(1,)`, with 9,999 draws. The edge diagnostic uses the saved draws. [Geometry runner](scripts/run_stage4_geometry.py) · [Validation configuration](results/stage4/followup_validation/validation.json)

The historical follow-up scripts verify `README.md` at its original path before running. Restore the handoff copy **in the disposable checkout only**. Run the replay against the saved original outputs before running the original validator, which writes to the original validation paths in that copy.

```sh
cp results/stage4/handoff_README.txt README.md
awk '$2 != "PROJECT_STATUS.md"' results/stage4/verified_handoff.sha256 | sha256sum -c -
OPENBLAS_NUM_THREADS=1 python -B scripts/run_stage4_geometry.py
python -B scripts/summarize_stage4_geometry.py
OPENBLAS_NUM_THREADS=1 python -B scripts/audit_stage4_patches.py
OPENBLAS_NUM_THREADS=1 python -B scripts/replay_followup_validation.py
OPENBLAS_NUM_THREADS=1 python -B scripts/diagnose_followup_edges.py
```

To regenerate the original follow-up validation output directly in the disposable checkout, use `OPENBLAS_NUM_THREADS=1 python -B scripts/validate_followup_spatial_null.py`. It implements validation through calibration entry. Both calibration and observed association were blocked. Historical reports record no original Git revision, original-run script fingerprint or original BLAS build. The replay records the runner fingerprint and its own runtime. Command paths and flags were checked against the saved scripts and run records at closeout. The closeout did not rerun the full pipeline. [Validation report](results/stage4/followup_validation/VALIDATION_REPORT.md) · [Replay provenance](results/stage4/followup_validation_replay/replay_provenance.json)
