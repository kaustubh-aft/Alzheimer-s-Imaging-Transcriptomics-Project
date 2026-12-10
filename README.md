# Alzheimer’s imaging-transcriptomics

*A reproducible study of what spatial null models must preserve before a cortical association can be tested.*

> [!IMPORTANT]
> **Analysis closed at validation.** Both spatial-null protocols failed their prespecified checks. The biological association between cortical signature coverage and normative gene expression remains untested. [Project status](PROJECT_STATUS.md)

[Methods and assumptions](METHODS_AND_LIMITATIONS.md) · [Frozen inputs](results/stage2/README.md) · [Validation results](results/stage4/README.md) · [Reproduce](#reproduction)

## From two cortical maps to a decision

```mermaid
flowchart LR
    A["Dincer thinning signature"] --> C["34 left cortical parcels"]
    B["AHBA expression score<br/>65 GWAS-mapped genes"] --> C
    C --> D["Rotate the signature<br/>Check patch geometry"]
    C --> E["Simulate expression ranks<br/>Check spatial dependence"]
    D --> F["No-go<br/>Shape gate failed"]
    E --> G["No-go<br/>Moran’s I and calibration entry failed"]
    classDef input fill:#e6f5f4,stroke:#38857d,color:#153d39
    classDef gate fill:#e9effa,stroke:#5a73a4,color:#1b2d50
    classDef stop fill:#fff0e1,stroke:#bd7944,color:#522d14
    class A,B input
    class C,D,E gate
    class F,G stop
```

| Evidence | Finding |
| --- | --- |
| **Frozen inputs** | The verified Dincer label contains 14,157 of 149,953 eligible vertices. All 34 expression scores reproduced. The 17 parcels with zero coverage are valid observations. [Stage 3 review](STAGE_3_METHODS_REVIEW.md) |
| **Signature rotations** | All draws preserved signature size and parcel denominators. Only 6,608 of 9,999 passed all three shape checks, short of 9,000. The patch audit linked failures to eligibility-boundary contact. [Patch audit](results/stage4/PATCH_AUDIT.md) |
| **Expression surrogates** | All four rank semivariogram bins passed. The signed Moran’s I gaps of −0.200204 and −0.193469 exceeded the absolute 0.150 tolerance. The alternative covariance missed the one-hop target by +0.310855 and calibration stopped at entry. [Validation report](results/stage4/followup_validation/VALIDATION_REPORT.md) |
| **Replay and edge diagnostic** | Ten machine-generated artifacts reproduced byte for byte. The five largest negative contributions made up 29–30% of negative edge mass. The single expression map gives insufficient evidence to choose a replacement covariance. [Replay report](results/stage4/followup_validation_replay/REPLAY_REPORT.md) · [Edge diagnostic](results/stage4/followup_null_diagnostic/EDGE_DIAGNOSTIC_REPORT.md) |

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
