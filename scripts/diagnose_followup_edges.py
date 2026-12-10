"""Reconcile saved rank statistics with edge contributions, without fitting a model."""
import json
import platform
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata
from threadpoolctl import threadpool_info

import validate_followup_spatial_null as locked


def standard_ranks(values):
    ranks = rankdata(values, axis=1)
    return (ranks - ranks.mean(axis=1, keepdims=True)) / ranks.std(axis=1, keepdims=True)


def main():
    root = locked.ROOT
    source = locked.OUT
    replay = source.with_name("followup_validation_replay")
    out = source.with_name("followup_null_diagnostic")
    out.mkdir(exist_ok=True)
    locked.OUT = out
    frozen, expression = locked.inputs()
    adjacency, hops = locked.anatomy(frozen)
    generated = ["adjacency.csv", "hops.csv", "graph_hashes.json", "verified_inputs.json"]
    for name in generated:
        assert locked.sha(out/name) == locked.sha(source/name), name
    for name in json.loads((replay/"file_comparison.json").read_text()):
        assert locked.sha(source/name) == locked.sha(replay/name), name
    order = np.load(source/"observed_fit_diagnostic_orders.npy")
    expected = np.load(source/"rank_fit_diagnostic_statistics.npy")
    fit = pd.read_csv(source/"rank_fit.csv")
    config = json.loads((source/"validation.json").read_text())
    protocol = source.parent/"FOLLOWUP_SPATIAL_NULL_PROTOCOL.md"
    assert locked.sha(protocol) == config["protocol_sha256"]
    np.testing.assert_array_equal(np.sort(order, axis=1), np.broadcast_to(np.arange(34), order.shape))
    assert len(order) == config["draws"] == 9999
    assert len(np.unique(expression)) == 34
    values = np.vstack([expression, np.sort(expression)[order]])
    all_edges, all_parcels, summaries = [], [], []
    masks = (("primary", np.ones(34, dtype=bool)), ("sensitivity", locked.KEEP))
    for k, (analysis, keep) in enumerate(masks):
        z = standard_ranks(values[:, keep])
        weights = adjacency[np.ix_(keep, keep)]
        np.testing.assert_array_equal(weights, hops[np.ix_(keep,keep)] == 1)
        i,j = np.where(np.triu(weights, 1))
        size = len(i)
        ids = frozen.atlas_id.to_numpy()[keep]
        names = frozen.parcel.to_numpy()[keep]
        products = z[:,i]*z[:,j]/size
        squared = .5*(z[:,i]-z[:,j])**2/size
        energy = .5*(z[:,i]**2+z[:,j]**2)/size
        per_draw = np.column_stack([products.sum(axis=1), squared.sum(axis=1), energy.sum(axis=1)])
        np.testing.assert_allclose(per_draw[:,0], per_draw[:,2]-per_draw[:,1], atol=1e-14, rtol=0)
        np.testing.assert_allclose(per_draw[1:,:2], expected[:,[5*k+4,5*k]], atol=1e-14, rtol=0)
        for col, metric in ((0,"morans_i"),(1,"one_hop")):
            row = fit[(fit.test==analysis)&(fit.statistic==metric)].iloc[0]
            np.testing.assert_allclose([per_draw[0,col],*np.quantile(per_draw[1:,col],[.025,.5,.975])],
                                       row[["observed","lower","median","upper"]].to_numpy(float),
                                       atol=1e-14,rtol=0)
        # Use the order of the archived statistic to select its median draw.
        mid = np.argsort(expected[:,5*k+4],kind="stable")[len(order)//2]+1
        assert abs(per_draw[mid,0]-np.median(per_draw[1:,0])) < 1e-14
        median_gap = products[0]-products[mid]
        mean_gap = products[0]-products[1:].mean(axis=0)
        np.testing.assert_allclose(median_gap.sum(), per_draw[0,0]-np.median(per_draw[1:,0]), atol=1e-14)
        np.testing.assert_allclose(mean_gap.sum(), per_draw[0,0]-per_draw[1:,0].mean(), atol=1e-14)
        all_edges.append(pd.DataFrame(dict(
            analysis=analysis, atlas_i=ids[i], atlas_j=ids[j], parcel_i=names[i], parcel_j=names[j],
            degrees_i=weights.sum(axis=1)[i], degrees_j=weights.sum(axis=1)[j],
            observed_moran=products[0], median_draw_moran=products[mid],
            ensemble_mean_moran=products[1:].mean(axis=0), median_gap=median_gap, mean_gap=mean_gap,
            observed_semivariance=squared[0], median_draw_semivariance=squared[mid],
            ensemble_mean_semivariance=squared[1:].mean(axis=0),
            observed_endpoint_energy=energy[0], median_draw_endpoint_energy=energy[mid],
            ensemble_mean_endpoint_energy=energy[1:].mean(axis=0),
            draw_fraction_observed_below=(products[0]<products[1:]-1e-14).mean(axis=0),
        )))
        node_rows = []
        for n, name in enumerate(names):
            incident = (i==n)|(j==n)
            node_rows.append((analysis, ids[n], name, int(incident.sum()), z[0,n],
                              .5*median_gap[incident].sum(), .5*mean_gap[incident].sum(),
                              z[0,n]**2, np.mean(z[1:,n]**2)))
        nodes = pd.DataFrame(node_rows,columns=["analysis","atlas_id","parcel","degree","observed_z",
                                            "median_gap","mean_gap","observed_z2","ensemble_mean_z2"])
        all_parcels.append(nodes)
        for field, gap in (("median_gap", median_gap),("mean_gap",mean_gap)):
            np.testing.assert_allclose(nodes[field].sum(),gap.sum(),atol=1e-14)
        def concentration(gaps):
            ordered = np.sort(-gaps[gaps<0])[::-1]
            return dict(negative_count=len(ordered), positive_count=int(sum(gaps>0)),
                        negative_mass=float(ordered.sum()), positive_mass=float(gaps[gaps>0].sum()),
                        top5_negative_share=float(ordered[:5].sum()/ordered.sum()))
        summaries.append(dict(
            analysis=analysis, edges=size, median_draw_id=int(mid), observed=per_draw[0].tolist(),
            ensemble_medians=np.median(per_draw[1:],axis=0).tolist(),
            ensemble_means=per_draw[1:].mean(axis=0).tolist(), median_moran_draw=per_draw[mid].tolist(),
            median_gap_concentration=concentration(median_gap), mean_gap_concentration=concentration(mean_gap),
            mean_parcel_gap_concentration=concentration(nodes.mean_gap.to_numpy()),
            edge_count_below_majority=int(sum((products[0]<products[1:]-1e-14).mean(axis=0)>.5)),
        ))
    pd.concat(all_edges).to_csv(out/"edge_contributions.csv",index=False)
    pd.concat(all_parcels).to_csv(out/"parcel_contributions.csv",index=False)
    (out/"summary.json").write_text(json.dumps(dict(metric_order=["moran_i","one_hop","endpoint_energy"],
                                                   analyses=summaries),indent=2)+"\n")
    rev = subprocess.run(["git","rev-parse","--verify","HEAD"],cwd=root,capture_output=True,text=True)
    paths = [Path(__file__), root/"scripts/validate_followup_spatial_null.py",
             root/"scripts/replay_followup_validation.py", root/"scripts/run_stage4_geometry.py",
             root/"scripts/audit_stage_1b.py", protocol]
    artifacts = sorted(p for folder in (source,replay) for p in folder.iterdir() if p.is_file())
    (out/"provenance.json").write_text(json.dumps(dict(
        git_head=rev.stdout.strip() or None, source_configuration=config, regenerated_draws=0,
        python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
        blas=threadpool_info(), code_and_protocol_sha256={str(p.relative_to(root)):locked.sha(p) for p in paths},
        validation_artifact_sha256={str(p.relative_to(root)):locked.sha(p) for p in artifacts}), indent=2)+"\n")


if __name__ == "__main__":
    main()
