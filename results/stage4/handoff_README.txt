# Alzheimer’s imaging-transcriptomics

This project currently covers stage 1, verification of an independently published late-onset Alzheimer's disease (LOAD) grey-matter loss phenotype. See [PROJECT_STATUS.md](PROJECT_STATUS.md) for the decision, [EVIDENCE.md](EVIDENCE.md) for its basis, and [SOURCES.json](SOURCES.json) for public source URLs, versions and checksums.

## Reproduce stage 1

From this directory with Python 3.12:

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/fetch_sources.py
python scripts/audit_map.py
python scripts/extract_fallback.py
```

`fetch_sources.py --verify-only` verifies the frozen inputs offline. Downloads go to `data/raw/`, which Git ignores. If a mutable public endpoint changes, the script reports a checksum mismatch. Use the saved original files to reproduce this run. The method uses no randomness, recorded as `random_seed: null` in [config.json](config.json).

`results/map_audit.json` contains the image and template headers, voxel statistics, and overlap summary. `results/left_dk_overlap.csv` has 34 left cortical parcel rows. Its two coverage columns use different denominators, the full 1 mm atlas grid and the atlas sampled on the 1.5 mm map grid. The QA means summarize the signed t-statistic within the finite, nonzero footprint under assumed shared world coordinates. They are diagnostic values and should not be used as the disease phenotype.

`results/biofinder2_stable4.csv` reproduces the published older-control minus amnestic-LOAD column of Wuestefeld et al. supplementary Table 4. It can be used for bilateral regional corroboration.
