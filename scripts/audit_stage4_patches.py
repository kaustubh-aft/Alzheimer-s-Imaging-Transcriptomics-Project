"""Audit saved Stage 4 rotations using geometry only."""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from nibabel.freesurfer import read_annot, read_geometry
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from run_stage4_geometry import BASE, N, OUT, ROOT, neighbors, read_label


def summarize(frame):
    by_result = frame.groupby("joint_pass")
    for name in ("wall_edges", "queries_over_wall", "repeated_sources", "net_added"):
        print(name, by_result[name].quantile([0, .25, .5, .75, 1]).unstack().to_string())
    for name in ("wall_edges", "queries_over_wall", "abs_adjustment"):
        bands = pd.qcut(frame[name], 4, duplicates="drop")
        print(name, frame.groupby(bands, observed=True).joint_pass.agg(["size", "sum"]).to_string())
    print(frame.groupby(["major_components", "share_pass"]).size().unstack(fill_value=0))


def main():
    frame = pd.read_csv(OUT / "geometry.csv").set_index("draw")
    counts = pd.read_csv(OUT / "parcel_counts.csv").set_index("draw")
    rotations = np.load(OUT / "rotations.npy")
    assert len(frame) == len(counts) == len(rotations) == 9999
    frame["share_pass"] = frame.component_share_distance.le(.15)
    frame["abs_adjustment"] = frame.net_added.abs()
    summarize(frame)
    # Include the median wall-contact draw per category and the first
    # pass and failure with zero final wall edges. Select by saved data alone.
    examples = {}
    groups = {
        "pass": frame.joint_pass.eq(1),
        "too_few": frame.major_components.lt(4),
        "too_many": frame.major_components.gt(4),
        "size_only": frame.major_components.eq(4) & ~frame.share_pass,
    }
    for name, condition in groups.items():
        ordered = frame[condition].sort_values("wall_edges", kind="stable")
        examples[name] = ordered.index[len(ordered)//2]
    for name in ("pass", "too_few", "too_many", "size_only"):
        subset = frame[groups[name] & frame.wall_edges.eq(0)]
        if not subset.empty:
            examples[name + "_zero_wall"] = subset.index[0]

    raw = ROOT / "data/raw/stage1b"
    frozen = pd.read_csv(ROOT / "results/stage2/frozen_dincer_coverage.csv")
    with TemporaryDirectory() as temp, ZipFile(raw / "fsaverage-root.zip") as archive:
        def member(name):
            return Path(archive.extract("fsaverage/" + name, temp))
        xyz, faces = read_geometry(member("surf/lh.sphere"))
        annotation, _, names = read_annot(member("label/lh.aparc.annot"))
        _, cortex, _, _ = read_label(member("label/lh.cortex.label"), len(xyz))
    _, selected, _, _ = read_label(raw / "lh.LOAD.CortSig.label", len(xyz))
    xyz /= np.linalg.norm(xyz, axis=1)[:, None]
    mesh = neighbors(faces, len(xyz))
    parcel = np.zeros(len(xyz), dtype=int)
    for row in frozen.itertuples():
        parcel[cortex[annotation[cortex] == names.index(row.parcel.encode())]] = row.atlas_id
    eligible = parcel > 0
    signature = np.isin(np.arange(len(xyz)), selected)
    inside = cKDTree(xyz[signature])
    eligible_outside = cKDTree(xyz[eligible & ~signature])
    full_outside = cKDTree(xyz[~signature])
    full = cKDTree(xyz)
    near_wall = eligible & (mesh @ ~eligible)
    near_wall |= eligible & (mesh @ near_wall)

    def components(mask):
        vertices = np.flatnonzero(mask)
        _, labels = connected_components(mesh[vertices][:, vertices], directed=False)
        sizes = np.bincount(labels)
        order = np.argsort(-sizes, kind="stable")
        ids = np.zeros(len(mask), int)
        ids[vertices] = np.argsort(order)[labels] + 1
        return sizes[order], ids

    def describe(mask):
        sizes, ids = components(mask)
        shared = np.minimum(sizes[:4], BASE[:len(sizes)]).sum()
        return sizes.tolist(), int(sum(sizes*100 >= N)), 1-shared/N, ids

    rows = []
    for name, draw in examples.items():
        rotated = xyz @ rotations[draw-1]
        dist_in = inside.query(rotated)[0]
        unrestricted = dist_in < full_outside.query(rotated)[0]
        clipped = unrestricted & eligible
        target = np.flatnonzero(eligible)
        score = 2*(np.arcsin(eligible_outside.query(rotated[target])[0]/2)
                   - np.arcsin(dist_in[target]/2))
        positive = np.zeros(len(xyz), bool)
        positive[target] = score > 0
        final = np.zeros(len(xyz), bool)
        final[target[np.lexsort((target, -score))[:N]]] = True
        np.testing.assert_array_equal(np.bincount(parcel[final], minlength=35)[1:], counts.loc[draw])
        wall_queries = ~eligible[full.query(rotated[target])[1]]
        assert wall_queries.sum() == frame.loc[draw, "queries_over_wall"]
        assert positive.sum() == frame.loc[draw, "positive_before"]

        previous = None
        for step, mask in (("full", unrestricted), ("clip", clipped), ("positive", positive), ("final", final)):
            sizes, major, distance, ids = describe(mask)
            added = removed = near = over_source_wall = ""
            overlap = ""
            if previous is not None:
                different = mask ^ previous
                added = int((mask & ~previous).sum())
                removed = int((previous & ~mask).sum())
                near = int((different & near_wall).sum())
                over_source_wall = int((different[target] & wall_queries).sum())
                pairs, pair_counts = np.unique(np.column_stack((prev_ids[mask], ids[mask])),
                                               axis=0, return_counts=True)
                overlap = " ".join(f"{a}>{b}:{n}" for (a,b),n in zip(pairs,pair_counts)
                                   if b <= major)
            rows.append([name,draw,step,int(mask.sum()),major,
                         distance if step=="final" else "", " ".join(map(str,sizes)),
                         added,removed,near,over_source_wall,overlap])
            previous, prev_ids = mask, ids

        assert " ".join(map(str,sizes)) == frame.loc[draw, "component_sizes"]
        assert distance == frame.loc[draw, "component_share_distance"] or np.isclose(
            distance, frame.loc[draw, "component_share_distance"], atol=1e-14, rtol=0)
        assert int(np.count_nonzero(~eligible[mesh[final].indices])) == frame.loc[draw,"wall_edges"]
    result = pd.DataFrame(rows, columns=["example","draw","step","vertices","major","final_share_distance",
                                         "component_sizes","added","removed","changed_within_two_target_edges",
                                         "changed_over_source_wall","previous_to_current_major_overlap"])
    result.to_csv(OUT / "patch_audit_examples.csv", index=False)
    print(result.drop(columns="previous_to_current_major_overlap").to_string(index=False))


if __name__ == "__main__":
    main()
