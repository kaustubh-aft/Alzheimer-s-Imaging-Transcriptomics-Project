"""Read-only checks of the frozen inputs and original signature geometry."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from nibabel.freesurfer import read_annot, read_geometry
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from audit_stage_1b import read_label
from freeze_stage2_outcome import KEY, ROOT, freeze_outcome


def original_geometry():
    raw = ROOT / "data/raw/stage1b"
    with ZipFile(raw / "fsaverage-root.zip") as archive, TemporaryDirectory() as scratch:
        def member(name):
            return Path(archive.extract("fsaverage/" + name, scratch))

        sphere, faces = read_geometry(member("surf/lh.sphere"))
        labels, _, names = read_annot(member("label/lh.aparc.annot"))
        _, cortex, _, _ = read_label(member("label/lh.cortex.label"), len(sphere))
    _, selected, _, _ = read_label(raw / "lh.LOAD.CortSig.label", len(sphere))
    eligible = np.zeros(len(sphere), dtype=bool)
    codes = [i for i, name in enumerate(names) if name not in (b"unknown", b"corpuscallosum")]
    eligible[cortex] = np.isin(labels[cortex], codes)
    assert eligible.sum() == 149953 and eligible[selected].all() and len(selected) == 14157
    mask = np.zeros_like(eligible)
    mask[selected] = True
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    u, v = np.unique(np.sort(edges, axis=1), axis=0).T
    interior = mask[u] & mask[v]
    graph = coo_matrix((np.ones(interior.sum()), (u[interior], v[interior])),
                       shape=(len(mask), len(mask))).tocsr()
    _, membership = connected_components(graph[selected][:, selected], directed=False)
    return {
        "component_sizes_vertices": sorted(np.bincount(membership).tolist(), reverse=True),
        "eligible_cut_edges": int((eligible[u] & eligible[v] & (mask[u] != mask[v])).sum()),
        "selected_to_ineligible_edges": int(((mask[u] & ~eligible[v]) | (mask[v] & ~eligible[u])).sum()),
    }


def main():
    folder = ROOT / "results/stage2"

    def table(name):
        frame = pd.read_csv(folder / name, float_precision="round_trip")
        return frame.set_index(KEY, verify_integrity=True).sort_index()

    rebuilt, _ = freeze_outcome()
    frozen = table("frozen_dincer_coverage.csv")
    joined = table("aligned_inputs.csv")
    expression = table("left_dk_expression.csv")
    counts = table("sample_counts_by_parcel_donor.csv")
    pd.testing.assert_frame_equal(rebuilt.set_index(KEY).sort_index(), frozen, check_exact=True)
    pd.testing.assert_frame_equal(joined[frozen.columns], frozen, check_exact=True)
    for frame in (expression, counts):
        pd.testing.assert_series_equal(frame["parcel"], frozen["parcel"])
    assert frozen.index.tolist() == [(i, "L") for i in range(1, 35)]
    assert frozen["outcome_status"].value_counts().to_dict() == {"valid_zero": 17, "observed_positive": 17}

    counts = counts.drop(columns="parcel")
    donors = pd.read_csv(folder / "donor_coverage.csv", dtype={"donor": str}).set_index("donor")
    np.testing.assert_array_equal(counts.sum(), donors.loc[counts.columns, "matched_left_cortical_samples"])
    np.testing.assert_array_equal(counts.gt(0).sum(), donors.loc[counts.columns, "sampled_left_cortical_parcels"])
    np.testing.assert_array_equal(counts.sum(axis=1), joined.matched_samples)
    np.testing.assert_array_equal(counts.gt(0).sum(axis=1), joined.contributing_donors)
    assert counts.loc[(31, "L"), "10021"] == counts.loc[(31, "L")].sum() == 4

    genes = pd.read_csv(folder / "gene_matching.csv").set_index("gene_symbol", verify_integrity=True)
    variants = pd.read_csv(folder / "variant_to_gene.csv")
    assert len(variants) == variants.rsid.nunique() == 83
    assert len(genes) == 76 and set(variants.gene_symbol.dropna()) == set(genes.index)
    selected = genes.index[genes.included_in_score]
    assert len(selected) == 65 and set(selected) == set(genes.index[genes.ahba_symbol_matched])
    assert set(selected) == set(expression.columns) - {"parcel"}
    values = expression[selected]
    sd = values.std(ddof=0)
    assert np.isfinite(values).all().all() and sd.gt(0).all()
    score = ((values - values.mean()) / sd).mean(axis=1)
    np.testing.assert_allclose(score, joined.expression_score, atol=1e-14, rtol=0)
    print("All frozen parcel counts, fractions, labels, donor counts and 34 scores verified.")
    print(json.dumps(original_geometry(), indent=2))


if __name__ == "__main__":
    main()
