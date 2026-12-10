"""Validate the rank-remapped diffusion model. Observed association is never computed."""
import hashlib
import json
import platform
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
import scipy
from nibabel.freesurfer import read_annot, read_geometry
from scipy.sparse.csgraph import shortest_path
from scipy.stats import rankdata

from audit_stage_1b import read_label
from run_stage4_geometry import ROOT, neighbors

OUT = ROOT / "results/stage4/followup_validation"
GRID = np.arange(129) / 16
B = 9999
REPS = 4000
SEED = 20261211
KEEP = np.arange(34) != 30
NAMES = ["one_hop", "two_hops", "three_hops", "four_five_hops", "morans_i"]
TOL = np.tile([.20, .20, .20, .20, .15], 2)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inputs():
    manifest = ROOT / "results/stage4/verified_handoff.sha256"
    verified = {}
    for line in manifest.read_text().splitlines():
        expected, path = line.split("  ", 1)
        if path != "PROJECT_STATUS.md":
            assert sha(ROOT / path) == expected, path
            verified[path] = expected
    assert len(verified) == 57
    (OUT / "verified_inputs.json").write_text(json.dumps(verified, indent=2) + "\n")
    aligned = pd.read_csv(ROOT / "results/stage2/aligned_inputs.csv", float_precision="round_trip")
    frozen = pd.read_csv(ROOT / "results/stage2/frozen_dincer_coverage.csv", float_precision="round_trip")
    pd.testing.assert_frame_equal(aligned[frozen.columns], frozen)
    assert list(zip(frozen.atlas_id, frozen.hemisphere)) == [(i, "L") for i in range(1, 35)]
    assert (frozen.eligible_denominator > 0).all()
    assert (frozen.signature_numerator == 0).sum() == 17
    assert frozen.eligible_denominator.sum() == 149953 and frozen.signature_numerator.sum() == 14157
    assert np.isfinite(aligned.expression_score).all() and aligned.expression_score.nunique() > 1
    assert (aligned.loc[30, ["contributing_donors", "matched_samples"]] == [1, 4]).all()
    return frozen, aligned.expression_score.to_numpy()


def anatomy(frozen):
    with ZipFile(ROOT / "data/raw/stage1b/fsaverage-root.zip") as archive, TemporaryDirectory() as temp:
        def member(name):
            return Path(archive.extract("fsaverage/" + name, temp))
        coords, faces = read_geometry(member("surf/lh.white"))
        ann, _, names = read_annot(member("label/lh.aparc.annot"))
        _, cortex, _, _ = read_label(member("label/lh.cortex.label"), len(coords))
    parcel = np.zeros(len(coords), dtype=int)
    for row in frozen.itertuples():
        parcel[cortex[ann[cortex] == names.index(row.parcel.encode())]] = row.atlas_id
    np.testing.assert_array_equal(np.bincount(parcel)[1:], frozen.eligible_denominator)
    _, sig, _, _ = read_label(ROOT / "data/raw/stage1b/lh.LOAD.CortSig.label", len(coords))
    np.testing.assert_array_equal(np.bincount(parcel[sig], minlength=35), [0, *frozen.signature_numerator])
    u, v = neighbors(faces, len(coords)).nonzero()
    use = (parcel[u] > 0) & (parcel[v] > 0) & (parcel[u] != parcel[v])
    adj = np.zeros((34, 34), dtype=int)
    adj[parcel[u[use]]-1, parcel[v[use]]-1] = 1
    assert np.array_equal(adj, adj.T) and adj.trace() == 0 and adj.sum() == 178
    hops = shortest_path(adj, directed=False, unweighted=True)
    assert np.isfinite(hops).all() and hops.max() == 5
    d = hops[np.triu_indices(34, 1)]
    assert [sum(d == n) for n in (1, 2, 3)] + [sum(d >= 4)] == [89, 175, 182, 115]
    hashes = {}
    for name, data in (("adjacency", adj), ("hops", hops)):
        path = OUT / (name + ".csv")
        pd.DataFrame(data.astype(int), index=frozen.atlas_id, columns=frozen.atlas_id).to_csv(path)
        hashes[name] = sha(path)
    (OUT / "graph_hashes.json").write_text(json.dumps(hashes, indent=2) + "\n")
    return adj, hops


def factors(adj):
    degree = adj.sum(axis=0)
    eig, basis = np.linalg.eigh(np.eye(34) - adj / np.sqrt(np.outer(degree, degree)))
    result = []
    for spectral in (np.exp(-GRID[:, None]*eig), 1/(1+GRID[:, None]*eig)):
        group = []
        for spectrum in spectral:
            root = basis * np.sqrt(spectrum)
            root /= np.linalg.norm(root, axis=1)[:, None]
            corr = root @ root.T
            np.testing.assert_allclose(corr.diagonal(), 1, atol=1e-14, rtol=0)
            assert np.linalg.eigvalsh(corr).min() > 0
            group.append(root)
        result.append(np.array(group))
    return result


def orders(innovations, factor):
    latent = innovations @ factor.T
    order = np.argsort(latent, axis=1, kind="stable")
    assert np.all(np.diff(np.take_along_axis(latent, order, axis=1), axis=1) > 0)
    ranks = np.empty(order.shape, dtype=np.int8)
    np.put_along_axis(ranks, order, np.arange(34, dtype=np.int8)[None, :], axis=1)
    return ranks


def operators(adj, hops):
    result = []
    for keep in (np.ones(34, dtype=bool), KEEP):
        h = hops[np.ix_(keep, keep)]
        a = adj[np.ix_(keep, keep)]
        forms = []
        for m in (h == 1, h == 2, h == 3, h >= 4):
            forms.append((np.diag(m.sum(axis=1)) - m) / m.sum())
        forms.append(a/a.sum())
        result.append(np.array(forms))
    return result


def normalized_lookup(values):
    """Precompute standardized midranks, including each possible deletion."""
    full = rankdata(values)
    subsets = np.empty((34, 34))
    for drop in range(34):
        keep = np.arange(34) != drop
        ranks = rankdata(values[keep])
        subsets[drop, keep] = (ranks - ranks.mean()) / ranks.std()
        subsets[drop, drop] = 0
    return (full - full.mean()) / full.std(), subsets


def metrics(ordinal, lookup, forms, both=True):
    full, subsets = lookup
    ranked = [full[ordinal]]
    if both:
        ranked.append(subsets[ordinal[:, 30, None], ordinal[:, KEEP]])
    return np.column_stack([
        np.einsum("bi,kij,bj->bk", z, f, z, optimize=True)
        for z, f in zip(ranked, forms)
    ])


def fit_templates(factors, innovations, lookup, forms):
    return np.array([metrics(orders(innovations, f), lookup, forms, both=False).mean(axis=0)
                     for f in factors])


def fit(v, templates):
    return ((templates[:, :4] - v[:4])**2).sum(axis=1)


def spatial_checks(v, ensemble):
    lo, median, hi = np.quantile(ensemble, [.025, .50, .975], axis=0)
    return lo, median, hi, (v >= lo) & (v <= hi), np.abs(v-median) <= TOL


def main():
    OUT.mkdir(exist_ok=True)
    frozen, observed = inputs()
    adj, hops = anatomy(frozen)
    diffusion, alternative = factors(adj)
    forms = operators(adj, hops)
    marginal = np.unique(observed)
    sorted_values = np.sort(observed)
    lookup = normalized_lookup(sorted_values)
    streams = np.random.SeedSequence(SEED).spawn(4)
    innovations = np.random.default_rng(streams[0]).standard_normal((4096, 34))
    templates = fit_templates(diffusion, innovations, lookup, forms)
    # With tied values, any ordering within the tie is interchangeable.
    observed_order = np.argsort(np.argsort(observed, kind="stable"), kind="stable")[None, :]
    np.testing.assert_array_equal(sorted_values[observed_order[0]], observed)
    observed_stats = metrics(observed_order, lookup, forms)[0]
    # Independently check the quadratic forms and the subset reranking.
    def direct_stats(values, keep):
        ranks = rankdata(values[keep])
        z = (ranks - ranks.mean()) / ranks.std()
        h = hops[np.ix_(keep, keep)]
        a = adj[np.ix_(keep, keep)]
        sq = (z[:, None] - z[None, :])**2 / 2
        return [sq[mask].mean() for mask in (h == 1, h == 2, h == 3, h >= 4)] + [
            (z @ a @ z) / a.sum()
        ]

    keeps = (np.ones(34, dtype=bool), KEEP)
    np.testing.assert_allclose(observed_stats,
                               np.concatenate([direct_stats(observed, k) for k in keeps]),
                               atol=1e-13, rtol=0)
    objective = fit(observed_stats, templates)
    selected = int(objective.argmin())
    diagnostic_ranks = orders(np.random.default_rng(streams[1]).standard_normal((B, 34)), diffusion[selected])
    np.testing.assert_array_equal(np.sort(sorted_values[diagnostic_ranks], axis=1),
                                  np.broadcast_to(sorted_values, diagnostic_ranks.shape))
    simulated_stats = metrics(diagnostic_ranks, lookup, forms)
    for i in (0, B//2, B-1):
        values = sorted_values[diagnostic_ranks[i]]
        np.testing.assert_allclose(simulated_stats[i], np.concatenate([direct_stats(values,k) for k in keeps]),
                                   atol=1e-13, rtol=0)
    checks = spatial_checks(observed_stats, simulated_stats)
    np.save(OUT / "rank_fit_diagnostic_statistics.npy", simulated_stats)
    np.save(OUT / "observed_fit_diagnostic_orders.npy", diagnostic_ranks)
    pd.DataFrame(dict(grid=GRID, objective=objective)).to_csv(OUT / "fit_profile.csv", index=False)
    table = pd.DataFrame(dict(test=np.repeat(["primary", "sensitivity"], 5), statistic=NAMES*2,
                              observed=observed_stats, lower=checks[0], median=checks[1],
                              upper=checks[2], interval_pass=checks[3], tolerance_pass=checks[4]))
    table["absolute_median_gap"] = np.abs(table.observed-table["median"])
    table["locked_tolerance"] = TOL
    table["pass"] = table.interval_pass & table.tolerance_pass
    table.to_csv(OUT / "rank_fit.csv", index=False)
    print("Fit", GRID[selected], "expression ties", len(observed)-len(marginal), flush=True)
    print(table.to_string(index=False), flush=True)
    metadata = dict(seed=SEED, stream_keys=[s.spawn_key for s in streams], python=platform.python_version(),
                    numpy=np.__version__, scipy=scipy.__version__, pandas=pd.__version__,
                    protocol_sha256=sha(ROOT / "results/stage4/FOLLOWUP_SPATIAL_NULL_PROTOCOL.md"),
                    fit=float(GRID[selected]), below_upper_endpoint=selected<len(GRID)-1,
                    spatial_fit_pass=bool(table["pass"].all()), replicates=REPS, draws=B)
    alt_templates = fit_templates(alternative, innovations, lookup, forms)
    target = templates[selected if selected else 8, 0]
    gaps = np.abs(alt_templates[:, 0] - target)
    scale = int(gaps.argmin())
    pd.DataFrame(dict(grid=GRID, diffusion_one_hop=templates[:, 0],
                      alternative_one_hop=alt_templates[:, 0],
                      alternative_distance=gaps)).to_csv(OUT / "calibration_kernel_grid.csv", index=False)
    metadata["alternative_matching"] = dict(target=float(target), scale=float(GRID[scale]),
                                             achieved=float(alt_templates[scale, 0]),
                                             absolute_gap=float(gaps[scale]),
                                             passes=bool(scale > 0 and gaps[scale] <= .10))
    print(metadata["alternative_matching"], flush=True)
    blockers = []
    if not metadata["below_upper_endpoint"]:
        blockers.append("smoothness_upper_endpoint")
    if not metadata["spatial_fit_pass"]:
        blockers.append("rank_spatial_fit")
    if not metadata["alternative_matching"]["passes"]:
        blockers.append("alternative_kernel_matching")
    metadata.update(integrity="pass", blockers=blockers,
                    verdict="no-go" if blockers else "calibration_required",
                    simulated_false_positive_rates=dict(status="not_run", replicates_completed=0),
                    known_parameter_control="not_run", observed_associations="not_run")
    (OUT / "validation.json").write_text(json.dumps(metadata,indent=2)+"\n")
    if not blockers:
        raise RuntimeError("This runner implements validation through the calibration entry gates")


if __name__ == "__main__":
    main()
