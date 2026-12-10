"""Audit the completed Stage 4 geometry tables without loading expression."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/stage4"


def main():
    geometry = pd.read_csv(OUT / "geometry.csv")
    counts = pd.read_csv(OUT / "parcel_counts.csv", index_col="draw")
    denominators = pd.read_csv(OUT / "denominators.csv")
    frozen = pd.read_csv(ROOT / "results/stage2/frozen_dincer_coverage.csv")
    np.testing.assert_array_equal(geometry.draw, np.arange(1, 10000))
    np.testing.assert_array_equal(counts.index, geometry.draw)
    np.testing.assert_array_equal(counts.columns.astype(int), denominators.atlas_id)
    pd.testing.assert_frame_equal(denominators, frozen[denominators.columns])
    assert np.issubdtype(counts.to_numpy().dtype, np.integer)
    assert np.all((counts >= 0) & (counts <= denominators.eligible_denominator.to_numpy()))
    assert counts.sum(axis=1).eq(14157).all()
    components = [list(map(int, text.split())) for text in geometry.component_sizes]
    assert all(sum(row) == 14157 and row == sorted(row,reverse=True) for row in components)
    major = np.array([sum(x*100 >= 14157 for x in row) for row in components])
    np.testing.assert_array_equal(major, geometry.major_components)
    # For equal-total distributions, total variation is one minus shared mass.
    original = [9100,1760,1726,1571]
    distance = np.array([1 - sum(min(x,y) for x,y in zip(row,original))/14157 for row in components])
    np.testing.assert_allclose(distance, geometry.component_share_distance, atol=1e-14, rtol=0)
    criteria = pd.DataFrame(dict(four_major=major==4, component_shares=distance<=0.15,
                                 boundary=geometry.eligible_cut_edges.between(2274,3790)))
    np.testing.assert_array_equal(criteria.all(axis=1),geometry.joint_pass)
    gate = json.loads((OUT/"gate.json").read_text())
    assert criteria.all(axis=1).sum() == gate["joint_pass"]
    np.testing.assert_array_equal(geometry.positive_before + geometry.net_added, np.full(len(geometry),14157))
    rotations = np.load(OUT/"rotations.npy")
    assert rotations.shape==(9999,3,3)
    np.testing.assert_allclose(rotations.transpose(0,2,1) @ rotations,
                               np.broadcast_to(np.eye(3),rotations.shape),atol=2e-15)
    np.testing.assert_allclose(np.linalg.det(rotations),1,atol=2e-15)
    diagnostics = geometry[["eligible_cut_edges","wall_edges","queries_over_wall","repeated_sources",
                            "positive_before","net_added","component_share_distance"]].copy()
    diagnostics["total_components"] = [len(row) for row in components]
    diagnostics["largest_component_vertices"] = [row[0] for row in components]
    summary = dict(**gate, joint_fraction=gate["joint_pass"]/9999, individual_passes=criteria.sum().to_dict(),
                   major_component_histogram=geometry.major_components.value_counts().sort_index().to_dict(),
                   quantiles=diagnostics.quantile([0,0.05,0.5,0.95,1]).to_dict())
    (OUT/"geometry_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__ == "__main__":
    main()
