"""Freeze Dincer signature membership fractions by eligible left DK parcel."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np
import pandas as pd
from nibabel.freesurfer import read_geometry

from audit_stage_1b import audit, check_source

ROOT = Path(__file__).resolve().parents[1]
KEY = ["atlas_id", "hemisphere"]


def check_null_mesh(raw, reference):
    """Verify fsaverage sphere topology for the proposed rotation procedure."""
    white_member = "fsaverage/surf/lh.white"
    with ZipFile(raw / "stage1b" / reference["archive"]) as archive, TemporaryDirectory() as scratch:
        sphere_data = archive.read(reference["member"])
        if len(sphere_data) != reference["bytes"] or hashlib.sha256(sphere_data).hexdigest() != reference["sha256"]:
            raise ValueError("Left fsaverage sphere does not match the Stage 2 fingerprint")
        sphere, sphere_faces = read_geometry(archive.extract(reference["member"], scratch))
        white, white_faces = read_geometry(archive.extract(white_member, scratch))
    if sphere.shape != white.shape or not np.array_equal(sphere_faces, white_faces):
        raise ValueError("Left sphere and white-surface topology differ")
    radius = np.linalg.norm(sphere, axis=1)
    if not np.isfinite(radius).all() or np.any(radius <= 0):
        raise ValueError("Invalid left fsaverage sphere coordinates")
    return {"same_face_indices": True, "vertices": len(sphere), "faces": len(sphere_faces),
            "minimum_radius": float(radius.min()), "maximum_radius": float(radius.max())}


def freeze_outcome():
    raw = ROOT / "data/raw"
    source = json.loads((ROOT / "SOURCES_STAGE_1B.json").read_text())
    core = json.loads((ROOT / "SOURCES.json").read_text())
    dk = next(item for item in core if item["file"] == "atlas-desikankilliany.csv")
    check_source(raw / dk["file"], dk, False)
    for spec in source["sources"]:
        check_source(raw / "stage1b" / spec["file"], spec, False)
    with (raw / dk["file"]).open(newline="") as stream:
        audit_summary, observed = audit(raw / "stage1b", source["fsaverage_members"],
                                        list(csv.DictReader(stream)))
    verified = pd.read_csv(ROOT / "results/stage1b/left_dk_signature_coverage.csv")
    observed = pd.DataFrame(observed)
    pd.testing.assert_frame_equal(observed, verified, check_exact=False, atol=1e-15, rtol=0)
    outcome = observed.drop(columns="signature_vertex_fraction").rename(columns={
        "signature_vertices": "signature_numerator",
        "fsaverage_cortex_vertices": "eligible_denominator",
    })
    numerator, denominator = outcome["signature_numerator"], outcome["eligible_denominator"]
    if outcome.duplicated(KEY).any() or not ((denominator > 0) & numerator.between(0, denominator)).all():
        raise ValueError("Invalid or duplicate cortical parcel coverage")
    outcome["signature_coverage"] = numerator / denominator
    outcome["outcome_status"] = numerator.eq(0).map({True: "valid_zero", False: "observed_positive"})
    summary = {
        "parcel_count": len(outcome),
        "numerator_total": int(numerator.sum()),
        "denominator_total": int(denominator.sum()),
        "valid_zero_parcels": int(numerator.eq(0).sum()),
        "missing_parcels": 0,
        "alignment": audit_summary["alignment"],
        "matches_stage_1b": True,
    }
    null_mesh = json.loads((ROOT / "SOURCES_STAGE_2.json").read_text())["future_spatial_null_mesh"]
    summary["planned_null_mesh"] = check_null_mesh(raw, null_mesh)
    return outcome, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results/stage2")
    args = parser.parse_args()
    outcome, checks = freeze_outcome()
    args.results_dir.mkdir(parents=True, exist_ok=True)
    outcome.to_csv(args.results_dir / "frozen_dincer_coverage.csv", index=False)
    (args.results_dir / "outcome_checks.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    main()
