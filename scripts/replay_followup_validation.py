"""Replay the archived validation configuration with a separate output path."""
import csv
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

import nibabel
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_info

import validate_followup_spatial_null as locked


def artifacts(folder):
    return {path.name: locked.sha(path) for path in folder.iterdir() if path.is_file()}


def moran(ranks, adjacency):
    centered = ranks - ranks.mean(axis=1, keepdims=True)
    return ((centered @ adjacency) * centered).sum(axis=1) / (
        adjacency.sum() * np.mean(centered**2, axis=1)
    )


def main():
    original = locked.OUT
    replay = original.with_name("followup_validation_replay")
    source = Path(locked.__file__)
    original_hashes = artifacts(original)
    with (original / "validation.json").open() as stream:
        config = json.load(stream)
    locked.OUT = replay
    locked.main()
    replay_hashes = artifacts(replay)
    names = sorted(original_hashes.keys() & replay_hashes.keys())
    comparison = {name: original_hashes[name] == replay_hashes[name] for name in names}
    (replay / "file_comparison.json").write_text(json.dumps(comparison, indent=2) + "\n")

    with (replay / "validation.json").open() as stream:
        repeated_config = json.load(stream)
    section = ["alternative_matching", "spatial_fit_pass", "below_upper_endpoint", "verdict", "blockers"]
    with (replay / "rank_fit.csv").open() as stream:
        replayed_fit = list(csv.DictReader(stream))
    with (original / "rank_fit.csv").open() as stream:
        original_fit = list(csv.DictReader(stream))
    assert [(r["test"], r["statistic"]) for r in original_fit] == [
        (r["test"], r["statistic"]) for r in replayed_fit
    ]
    indicators = ["interval_pass", "tolerance_pass", "pass"]
    summaries = ["observed", "median", "lower", "upper", "absolute_median_gap"]
    differences = {key: max(abs(float(a[key])-float(b[key])) for a,b in zip(original_fit, replayed_fit))
                   for key in summaries}
    verdict_agreement = {key: all(a[key]==b[key] for a,b in zip(original_fit, replayed_fit)) for key in indicators}
    (replay / "summary_comparison.json").write_text(json.dumps(dict(
        max_absolute_summary_differences=differences, criterion_agreement=verdict_agreement,
        decision_agreement={key: config[key]==repeated_config[key] for key in section},
    ), indent=2) + "\n")

    aligned = pd.read_csv(locked.ROOT / "results/stage2/aligned_inputs.csv", float_precision="round_trip")
    keys = aligned.set_index(["atlas_id", "hemisphere"]).index.tolist()
    assert keys == [(i, "L") for i in range(1,35)]
    adjacency = pd.read_csv(replay / "adjacency.csv", index_col=0)
    assert adjacency.index.tolist() == list(range(1,35))
    assert list(map(int, adjacency.columns)) == adjacency.index.tolist()
    weights = adjacency.to_numpy()
    diffusion, _ = locked.factors(weights)
    fit_index = np.where(locked.GRID == repeated_config["fit"])[0].item()
    diagnostic_seed = np.random.SeedSequence(locked.SEED).spawn(4)[1]
    latent = np.random.default_rng(diagnostic_seed).standard_normal((locked.B, 34)) @ diffusion[fit_index].T
    order = np.load(replay / "observed_fit_diagnostic_orders.npy")
    np.testing.assert_array_equal(rankdata(latent, axis=1)-1, order)
    expression = aligned.expression_score.to_numpy()
    matched = np.sort(expression)[order]
    original_stats = np.load(original / "rank_fit_diagnostic_statistics.npy")
    replay_stats = np.load(replay / "rank_fit_diagnostic_statistics.npy")
    comparison_details = []
    for label, keep, column in (("primary", np.ones(34,bool), 4), ("sensitivity", locked.KEEP, 9)):
        graph = weights[np.ix_(keep,keep)]
        latent_ranks = rankdata(latent[:, keep], axis=1)
        matched_ranks = rankdata(matched[:, keep], axis=1)
        observed_ranks = rankdata(expression[keep])[None, :]
        latent_i = moran(latent_ranks, graph)
        matched_i = moran(matched_ranks, graph)
        np.testing.assert_allclose(matched_i, replay_stats[:, column], atol=1e-14, rtol=0)
        obs = moran(observed_ranks, graph).item()
        lower, median, upper = np.quantile(matched_i, [.025, .5, .975])
        comparison_details.append(dict(
            analysis=label, parcels=int(keep.sum()), weights_sum=int(graph.sum()), observed=obs,
            latent_moran_median=float(np.median(latent_i)), matched_moran_median=median,
            matched_lower=lower, matched_upper=upper, signed_observed_minus_median=obs-median,
            max_paired_moran_difference=float(np.max(np.abs(latent_i-matched_i))),
            draws_with_rank_changes=int(np.count_nonzero(np.any(latent_ranks != matched_ranks,axis=1))),
            latent_draws_with_ties=int(np.count_nonzero(np.any(np.diff(np.sort(latent[:,keep],axis=1),axis=1)==0,axis=1))),
            matched_draws_with_ties=int(np.count_nonzero(np.any(np.diff(np.sort(matched[:,keep],axis=1),axis=1)==0,axis=1))),
            observed_tied_entries=int(keep.sum()-len(np.unique(expression[keep]))),
        ))
    pd.DataFrame(comparison_details).to_csv(replay / "moran_rank_comparison.csv", index=False)
    revision = subprocess.run(["git", "rev-parse", "--verify", "HEAD"], cwd=locked.ROOT,
                              capture_output=True, text=True, check=False)
    provenance = dict(
        runner_sha256=locked.sha(source), original_runner_revision="unrecorded", git_head=revision.stdout.strip() or None,
        invocation="import project runner, redirect OUT, call unmodified main",
        dependencies_original={k:config[k] for k in ("python","numpy","pandas","scipy")},
        dependencies_replay=({k:repeated_config[k] for k in ("python","numpy","pandas","scipy")}
                             | {"nibabel":nibabel.__version__}),
        runtime=dict(executable=sys.executable, platform=platform.platform(), blas=threadpool_info(),
                     openblas_num_threads=os.environ.get("OPENBLAS_NUM_THREADS")),
        diagnostics_seed_key=diagnostic_seed.spawn_key, ordered_parcel_keys=keys,
        max_absolute_per_draw_statistic_difference=float(np.max(np.abs(original_stats-replay_stats))),
        original_artifact_sha256=original_hashes, replay_generated_artifact_sha256=replay_hashes,
    )
    (replay / "replay_provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    assert artifacts(original) == original_hashes
    print(json.dumps(dict(comparison=comparison, moran=comparison_details,
                          alternative=repeated_config["alternative_matching"]), indent=2))


if __name__ == "__main__":
    main()
