"""Inspect a signed 3D NIfTI and report provisional overlap with left DK cortex."""
import argparse
import csv
import json
import platform
from pathlib import Path

import nibabel as nib
import numpy as np
import scipy
from nibabel.processing import resample_from_to

ROOT = Path(__file__).resolve().parents[1]


def spatial_summary(image):
    qform, qcode = image.get_qform(coded=True)
    sform, scode = image.get_sform(coded=True)
    return {
        "shape": list(image.shape),
        "storage_dtype": str(image.get_data_dtype()),
        "voxel_sizes": [float(value) for value in image.header.get_zooms()],
        "units": list(image.header.get_xyzt_units()),
        "axis_codes": nib.aff2axcodes(image.affine),
        "affine": image.affine.tolist(),
        "qform_code": int(qcode),
        "sform_code": int(scode),
        "qform_sform_agree": bool(np.allclose(qform, sform)) if qcode and scode else None,
        "description": image.header["descrip"].tobytes().split(b"\0", 1)[0].decode(),
        "intent": image.header.get_intent(),
    }


def regional_overlap(image, atlas, supported, left_cortex, values):
    # Both resamplings assume shared world coordinates. Neither estimates registration.
    labels_in_map = resample_from_to(atlas, image, order=0).get_fdata()
    support_image = nib.Nifti1Image(supported.astype(np.uint8), image.affine)
    support_in_atlas = resample_from_to(support_image, atlas, order=0).get_fdata() != 0
    field_image = nib.Nifti1Image(np.ones(image.shape, dtype=np.uint8), image.affine)
    field_in_atlas = resample_from_to(field_image, atlas, order=0).get_fdata() != 0
    atlas_labels = atlas.get_fdata()
    rows = []
    for roi in left_cortex:
        label = int(roi["id"])
        in_atlas = atlas_labels == label
        in_map = labels_in_map == label
        atlas_voxels = int(in_atlas.sum())
        map_voxels = int(in_map.sum())
        if not atlas_voxels or not map_voxels:
            raise ValueError(f"Parcel {label} missing from atlas or mapped grid")
        supported_map = values[in_map & supported]
        covered_atlas = int((in_atlas & support_in_atlas).sum())
        rows.append({
            "atlas_id": label,
            "parcel": roi["label"],
            "atlas_grid_voxels": atlas_voxels,
            "atlas_grid_in_map_field_voxels": int((in_atlas & field_in_atlas).sum()),
            "atlas_grid_supported_voxels": covered_atlas,
            "atlas_grid_support_fraction": covered_atlas / atlas_voxels,
            "map_grid_voxels": map_voxels,
            "map_grid_supported_voxels": int(supported_map.size),
            "map_grid_support_fraction": supported_map.size / map_voxels,
            "qa_mean_signed_t": float(supported_map.mean()) if supported_map.size else None,
        })
    return rows, labels_in_map


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "data/raw")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    cfg = json.loads((ROOT / "config.json").read_text())

    image = nib.load(args.raw_dir / "spmT16_LOADvsOC.nii.gz")
    atlas = nib.load(args.raw_dir / "atlas-desikankilliany.nii.gz")
    if image.ndim != 3 or atlas.ndim != 3:
        raise ValueError("Expected a 3D image and 3D atlas")
    metadata = json.loads((args.raw_dir / "image.json").read_text())
    with (args.raw_dir / "atlas-desikankilliany.csv").open(newline="") as stream:
        lookup = list(csv.DictReader(stream))
    left_cortex = [roi for roi in lookup if roi["hemisphere"] == "L" and roi["structure"] == "cortex"]
    if len({roi["id"] for roi in left_cortex}) != cfg["expected_left_cortical_parcels"]:
        raise ValueError("Unexpected number of unique left cortical labels")

    values = image.get_fdata()
    finite = np.isfinite(values)
    supported = finite & (values != 0)
    nonzero = values[supported]
    if not nonzero.size:
        raise ValueError("Image contains no finite nonzero values")
    rows, labels_in_map = regional_overlap(image, atlas, supported, left_cortex, values)
    labels = {int(roi["id"]): f'{roi["hemisphere"]} {roi["label"]}' for roi in lookup}
    extrema = {}
    for name, target in (("minimum", nonzero.min()), ("maximum", nonzero.max())):
        ijk = np.argwhere(supported & (values == target))[0]
        extrema[name] = {
            "t": float(target),
            "voxel_index": ijk.tolist(),
            "world_mm": nib.affines.apply_affine(image.affine, ijk).tolist(),
            "provisional_dk_label": labels.get(int(labels_in_map[tuple(ijk)])),
        }

    coverages = [row["atlas_grid_support_fraction"] for row in rows]
    summary = {
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "scipy": scipy.__version__, "nibabel": nib.__version__},
        "random_seed": cfg["random_seed"],
        "map": spatial_summary(image),
        "atlas": spatial_summary(atlas),
        "neurovault_reported": {key: metadata[key] for key in (
            "id", "name", "map_type", "target_template_image", "is_thresholded", "brain_coverage"
        )},
        "voxel_counts": {
            "total": int(values.size),
            "finite": int(finite.sum()),
            "nonfinite": int((~finite).sum()),
            "exact_zero": int((finite & (values == 0)).sum()),
            "positive": int((finite & (values > 0)).sum()),
            "negative": int((finite & (values < 0)).sum()),
            "finite_nonzero": int(nonzero.size),
            "finite_nonzero_abs_lt_0_1": int((np.abs(nonzero) < 0.1).sum()),
        },
        "smallest_absolute_nonzero_t": float(np.min(np.abs(nonzero))),
        "extrema": extrema,
        "left_dk_overlap": {
            "assumption": "Shared world coordinates for diagnostic resampling; no validated registration.",
            "support_proxy": "Finite and nonzero; no separate model mask supplied with this image.",
            "parcels_with_support": sum(value > 0 for value in coverages),
            "parcels_with_full_field_of_view": sum(
                row["atlas_grid_in_map_field_voxels"] == row["atlas_grid_voxels"] for row in rows
            ),
            "atlas_grid_minimum_fraction": min(coverages),
            "atlas_grid_median_fraction": float(np.median(coverages)),
            "atlas_grid_maximum_fraction": max(coverages),
            "atlas_grid_parcels_below_cutoff": {
                str(cutoff): sum(value < cutoff for value in coverages)
                for cutoff in cfg["diagnostic_coverage_cutoffs"]
            },
        },
    }

    args.results_dir.mkdir(parents=True, exist_ok=True)
    (args.results_dir / "map_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (args.results_dir / "left_dk_overlap.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
