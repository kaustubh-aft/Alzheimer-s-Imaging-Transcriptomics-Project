"""Run the frozen geometry gate. No expression or association statistics are used."""
import csv
import ctypes as ct
import json
import subprocess
from functools import partial
from multiprocessing.pool import ThreadPool
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from nibabel.freesurfer import read_annot, read_geometry
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import ConvexHull, cKDTree
from scipy.spatial.transform import Rotation
from audit_stage_1b import read_label
from freeze_stage2_outcome import ROOT

N = 14157
WIDTH = 128
DRAWS = 9999
SEED = 20261210
OUT = ROOT / "results/stage4"
BASE = np.array([9100, 1760, 1726, 1571])
class Graph(ct.Structure):
    _fields_ = [(k, ct.c_void_p) for k in ("offset", "neighbor", "seed")]


def neighbors(triangles, n):
    u, v = triangles[:, [0, 1, 2]].ravel(), triangles[:, [1, 2, 0]].ravel()
    g = coo_matrix((np.ones(len(u), dtype=bool), (u, v)), shape=(n,n)).tocsr()
    return (g + g.T).tocsr()


def grid():
    u,v = np.meshgrid((np.arange(WIDTH)+.5)*2/WIDTH-1,
                      (np.arange(WIDTH)+.5)*2/WIDTH-1, indexing="ij")
    blocks = []
    for a in range(3):
        for sign in (1,-1):
            p = np.empty((WIDTH,WIDTH,3))
            p[:,:,a] = sign
            p[:,:,(a+1)%3], p[:,:,(a+2)%3] = u,v
            blocks.append(p.reshape(-1,3))
    xyz = np.concatenate(blocks)
    return xyz / np.linalg.norm(xyz,axis=1)[:,None]


def main():
    raw = ROOT / "data/raw/stage1b"
    frozen = pd.read_csv(ROOT / "results/stage2/frozen_dincer_coverage.csv").sort_values("atlas_id")
    assert list(frozen.atlas_id) == list(range(1,35)) and frozen.hemisphere.eq("L").all()
    with TemporaryDirectory() as tmp, ZipFile(raw/"fsaverage-root.zip") as archive:
        def member(name):
            return Path(archive.extract("fsaverage/"+name, tmp))
        xyz, faces = read_geometry(member("surf/lh.sphere"))
        labels, _, names = read_annot(member("label/lh.aparc.annot"))
        _, cortex, _, _ = read_label(member("label/lh.cortex.label"),len(xyz))
        lib = Path(tmp)/"lookup.so"
        subprocess.run(["g++","-std=c++17","-O3","-shared","-fPIC",str(Path(__file__).with_name("stage4_nearest.cpp")),"-o",str(lib)],check=True)
        lookup = ct.CDLL(str(lib)).lookup
    lookup.argtypes = [ct.c_int,ct.c_int]+[ct.c_void_p]*8
    lookup.restype = None
    xyz = np.ascontiguousarray(xyz / np.linalg.norm(xyz,axis=1)[:,None])
    _, sig, _, _ = read_label(raw/"lh.LOAD.CortSig.label",len(xyz))
    mask = np.zeros(len(xyz),bool)
    mask[sig] = True
    parcel = np.zeros(len(xyz),np.int32)
    for row in frozen.itertuples():
        parcel[cortex[labels[cortex] == names.index(row.parcel.encode())]] = row.atlas_id
    eligible = np.flatnonzero(parcel)
    den = np.bincount(parcel[eligible])[1:]
    np.testing.assert_array_equal(den, frozen.eligible_denominator)
    assert len(eligible)==149953 and np.all(parcel[sig]>0)
    # Visit nearby targets together to improve memory locality.
    target = eligible[np.lexsort(np.floor(xyz[eligible].T*50).astype(int))].astype(np.int32)
    mesh = neighbors(faces,len(xyz))
    refs = []
    trees = []
    centers = grid()
    for group in (mask,(parcel>0)&~mask,np.ones(len(mask),bool)):
        ids = np.flatnonzero(group)
        hull = ConvexHull(xyz[ids])
        assert len(hull.vertices)==len(ids)
        graph = neighbors(ids[hull.simplices],len(xyz))
        tree = cKDTree(xyz[ids])
        seed = ids[tree.query(centers)[1]].astype(np.int32)
        refs.append((graph.indptr,graph.indices,seed))
        trees.append((tree,ids))
    graphs = (Graph*3)(*(Graph(*(a.ctypes.data for a in triple)) for triple in refs))
    rotations = Rotation.random(DRAWS,random_state=np.random.Generator(np.random.PCG64(SEED))).as_matrix()
    OUT.mkdir(exist_ok=True)
    np.save(OUT/"rotations.npy",rotations)
    frozen[["atlas_id","hemisphere","eligible_denominator"]].to_csv(OUT/"denominators.csv",index=False)

    def draw(pair):
        idx, rot = pair
        score = np.empty(len(target))
        source = np.empty(len(target),np.int32)
        wall = ct.c_int()
        lookup(len(target),WIDTH,xyz.ctypes.data,target.ctypes.data,parcel.ctypes.data,rot.ctypes.data,
               ct.addressof(graphs),score.ctypes.data,source.ctypes.data,ct.addressof(wall))
        if idx in (0,1):
            q = xyz[target] @ rot
            (di,ii),(do,io),(_,ia) = [t.query(q) for t,_ in trees]
            np.testing.assert_allclose(score,2*(np.arcsin(do/2)-np.arcsin(di/2)),atol=2e-14,rtol=0)
            np.testing.assert_array_equal(source,np.where(di<do,trees[0][1][ii],trees[1][1][io]))
            assert wall.value == np.count_nonzero(parcel[ia]==0)
        cutoff = np.partition(score,-N)[-N]
        high = target[score>cutoff]
        chosen = np.concatenate((high,np.sort(target[score==cutoff])[:N-len(high)]))
        active = np.zeros(len(mask),bool)
        active[chosen] = True
        counts = np.bincount(parcel[chosen],minlength=35)[1:]
        assert active.sum()==N and np.all(parcel[chosen]>0) and np.all(counts<=den) and counts.sum()==N
        sub = mesh[chosen]
        _, groups = connected_components(sub[:,chosen],directed=False)
        sizes = np.sort(np.bincount(groups))[::-1]
        adjacent = sub.indices
        wall_edges = int(np.count_nonzero(parcel[adjacent]==0))
        cut = int(np.count_nonzero(~active[adjacent]))-wall_edges
        if idx==0:
            np.testing.assert_array_equal(active,mask)
            np.testing.assert_array_equal(counts,frozen.signature_numerator)
            np.testing.assert_array_equal(sizes,BASE)
            assert (cut,wall_edges)==(3032,158)
        length = max(len(sizes),len(BASE))
        delta = np.abs(np.pad(sizes,(0,length-len(sizes)))-np.pad(BASE,(0,length-len(BASE)))).sum()
        major = int(np.count_nonzero(100*sizes>=N))
        passed = int(10*delta<=3*N and major==4 and 2274<=cut<=3790)
        positive=int(np.count_nonzero(score>0))
        return [idx,passed,major,delta/(2*N),cut,wall_edges,wall.value,
                len(target)-np.count_nonzero(np.bincount(source)),positive,N-positive,
                " ".join(map(str,sizes))],counts

    draw((0,np.eye(3)))
    successes = 0
    with (OUT/"geometry.csv").open("w") as d,(OUT/"parcel_counts.csv").open("w") as c,ThreadPool(2) as pool:
        diag, counts = csv.writer(d),csv.writer(c)
        diag.writerow(["draw","joint_pass","major_components","component_share_distance","eligible_cut_edges",
                       "wall_edges","queries_over_wall","repeated_sources","positive_before","net_added","component_sizes"])
        counts.writerow(["draw",*frozen.atlas_id])
        for row, values in pool.imap(draw,enumerate(rotations,1)):
            diag.writerow(row)
            counts.writerow([row[0],*values])
            successes += row[1]
            if row[0]%500==0:
                d.flush()
                c.flush()
                print(row[0],successes,flush=True)
    result = dict(seed=SEED,draws=DRAWS,identity_pass=True,size_pass=DRAWS,joint_pass=successes,
                  required=9000,verdict="go" if successes>=9000 else "no-go")
    (OUT/"gate.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result,flush=True)

if __name__=="__main__":
    main()
