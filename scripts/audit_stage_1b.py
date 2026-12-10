"""Verify the released LOAD label and its alignment to the left fsaverage DK atlas."""
import argparse
import csv
import json
import platform
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import URLError
from urllib.request import Request, urlopen
from zipfile import ZipFile

import nibabel as nib
import numpy as np

from fetch_sources import verified

ROOT = Path(__file__).resolve().parents[1]
# The label stores coordinates to 0.001 mm, giving an error bound of
# sqrt(3) * 0.0005 mm for rounding on all three axes. Allow float precision.
MAX_ROUNDING_ERROR_MM = 0.0009


def read_label(path, mesh_size):
    with path.open() as stream:
        header = stream.readline().strip()
        declared = int(stream.readline())
        data = np.loadtxt(stream, ndmin=2)
    if data.shape != (declared, 5) or not np.isfinite(data).all():
        raise ValueError(f"Invalid label rows or header count in {path.name}")
    indices = data[:, 0].astype(int)
    if (
        not np.array_equal(indices, data[:, 0])
        or np.unique(indices).size != declared
        or np.any(indices < 0)
        or np.any(indices >= mesh_size)
    ):
        raise ValueError(f"Invalid, duplicate or out-of-range vertices in {path.name}")
    return header, indices, data[:, 1:4], data[:, 4]


def check_source(path, spec, fetch):
    if verified(path, spec):
        return
    if not fetch or path.exists():
        raise SystemExit(f"Missing source or checksum mismatch: {path}")
    part = path.with_suffix(path.suffix + ".part")
    request = Request(spec["url"], headers={"User-Agent": "Alzheimer-imaging-verification/1.0"})
    try:
        with urlopen(request, timeout=60) as response, part.open("wb") as output:
            remaining = spec["bytes"] + 1
            while remaining and (chunk := response.read(min(1024 * 1024, remaining))):
                output.write(chunk)
                remaining -= len(chunk)
        if not verified(part, spec):
            raise SystemExit(f"Remote bytes differ from frozen source: {path.name}")
        part.replace(path)
    except (URLError, TimeoutError) as error:
        raise SystemExit(f"Download failed for {path.name}: {error}") from error
    finally:
        part.unlink(missing_ok=True)


def audit(raw, members, dk_lookup):
    with ZipFile(raw / "fsaverage-root.zip") as archive, TemporaryDirectory() as temporary:
        filesystem = Path(temporary)
        for member, spec in members.items():
            path = filesystem / Path(member).name
            path.write_bytes(archive.read(member))
            if not verified(path, spec):
                raise ValueError(f"fsaverage member failed checksum: {member}")

        white, faces = nib.freesurfer.read_geometry(filesystem / "lh.white")
        annotation, _, names = nib.freesurfer.read_annot(filesystem / "lh.aparc.annot")
        _, cortex, _, _ = read_label(filesystem / "lh.cortex.label", len(white))
        header, selected, coordinates, statistics = read_label(
            raw / "lh.LOAD.CortSig.label", len(white)
        )

    if "subject fsaverage vox2ras=TkReg" not in header or len(annotation) != len(white):
        raise ValueError("Label space or annotation vertex count did not match fsaverage")
    errors = np.linalg.norm(white[selected] - coordinates, axis=1)
    if errors.max() > MAX_ROUNDING_ERROR_MM:
        raise ValueError("Label coordinates do not match the fsaverage left white surface")
    if np.setdiff1d(selected, cortex).size:
        raise ValueError("The signature contains vertices outside the cortical mask")

    expected = {
        row["label"]: int(row["id"]) for row in dk_lookup
        if row["hemisphere"] == "L" and row["structure"] == "cortex"
    }
    region_ids = {
        name.decode(): i for i, name in enumerate(names)
        if name not in (b"unknown", b"corpuscallosum")
    }
    if len(expected) != 34 or set(region_ids) != set(expected):
        raise ValueError("fsaverage aparc labels differ from the Stage 1 left DK labels")

    rows = []
    for name, atlas_id in expected.items():
        code = region_ids[name]
        cortical = int(np.count_nonzero(annotation[cortex] == code))
        included = int(np.count_nonzero(annotation[selected] == code))
        if not cortical:
            raise ValueError(f"No cortical denominator for {name}")
        rows.append({
            "atlas_id": atlas_id,
            "hemisphere": "L",
            "parcel": name,
            "fsaverage_cortex_vertices": cortical,
            "signature_vertices": included,
            "signature_vertex_fraction": included / cortical,
        })

    accounted = sum(row["signature_vertices"] for row in rows)
    if accounted != len(selected) or np.any(statistics != 0):
        raise ValueError("Unassigned vertices or unexpected statistic values in signature label")
    summary = {
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "nibabel": nib.__version__},
        "random_seed": None,
        "source_label_header": header,
        "representation": "Thresholded left-hemisphere membership label",
        "alignment": {
            "surface": "FreeSurfer fsaverage lh.white (TkReg RAS)",
            "atlas": "FreeSurfer fsaverage lh.aparc.annot (Desikan-Killiany)",
            "mapping": "Identity by vertex index, verified against label coordinates",
            "surface_vertices": len(white),
            "surface_faces": len(faces),
            "coordinate_tolerance_mm": MAX_ROUNDING_ERROR_MM,
            "maximum_coordinate_error_mm": float(errors.max()),
            "median_coordinate_error_mm": float(np.median(errors)),
        },
        "coverage": {
            "fsaverage_cortex_vertices": len(cortex),
            "left_dk_cortical_vertices": sum(row["fsaverage_cortex_vertices"] for row in rows),
            "eligible_cortex_vertices_outside_dk": len(cortex) - sum(
                row["fsaverage_cortex_vertices"] for row in rows
            ),
            "signature_vertices": len(selected),
            "signature_fraction_of_dk_vertices": accounted / sum(
                row["fsaverage_cortex_vertices"] for row in rows
            ),
            "expected_left_dk_parcels": len(expected),
            "missing_atlas_labels": [],
            "parcels_with_signature_vertices": sum(row["signature_vertices"] > 0 for row in rows),
            "parcels_without_signature_vertices": [
                row["parcel"] for row in rows if row["signature_vertices"] == 0
            ],
            "statistics_field_unique": np.unique(statistics).tolist(),
            "signed_effect_values_available": False,
        },
    }
    return summary, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "data/raw/stage1b")
    parser.add_argument("--dk-lookup", type=Path, default=ROOT / "data/raw/atlas-desikankilliany.csv")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results/stage1b")
    parser.add_argument("--fetch", action="store_true", help="Fetch missing Stage 1B source files.")
    args = parser.parse_args()
    args.raw_dir.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((ROOT / "SOURCES_STAGE_1B.json").read_text())
    for source in manifest["sources"]:
        check_source(args.raw_dir / source["file"], source, args.fetch)
    sources = json.loads((ROOT / "SOURCES.json").read_text())
    dk_spec, = [source for source in sources if source["file"] == "atlas-desikankilliany.csv"]
    args.dk_lookup.parent.mkdir(parents=True, exist_ok=True)
    check_source(args.dk_lookup, dk_spec, args.fetch)
    with args.dk_lookup.open(newline="") as stream:
        summary, rows = audit(args.raw_dir, manifest["fsaverage_members"], list(csv.DictReader(stream)))
    args.results_dir.mkdir(parents=True, exist_ok=True)
    (args.results_dir / "signature_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (args.results_dir / "left_dk_signature_coverage.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
