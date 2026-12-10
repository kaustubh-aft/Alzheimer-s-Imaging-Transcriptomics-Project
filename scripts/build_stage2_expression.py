"""Prepare AHBA expression and its parcel-level join without comparing the maps."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import platform
import re
import shutil
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import abagen
import nibabel as nib
import numpy as np
from openpyxl import load_workbook
import pandas as pd

from audit_stage_1b import check_source
from freeze_stage2_outcome import KEY, ROOT, freeze_outcome

AHBA_FILES = (
    "MicroarrayExpression.csv", "Ontology.csv", "PACall.csv", "Probes.csv", "SampleAnnot.csv",
)


def read_variant_map(workbook, cutoff):
    with workbook.open("rb") as stream:
        book = load_workbook(stream, read_only=True, data_only=True)
        try:
            sheet = book["Supplementary Table 5"]
            if (sheet["A3"].value, sheet["D3"].value, sheet["L3"].value, sheet["M4"].value) != (
                "Varianta", "Gened", "Stage I + II", "Ph"
            ):
                raise ValueError("Unexpected Bellenguez Table 5 header")
            records = []
            for row_number, cells in enumerate(
                sheet.iter_rows(min_row=5, max_row=sheet.max_row, max_col=13, values_only=True), 5
            ):
                rsid, chrom, pos, label = cells[:4]
                if not isinstance(rsid, str) or not re.fullmatch(r"rs\d+", rsid):
                    continue
                pvalue = float(cells[12])
                if pvalue >= cutoff:
                    continue
                symbol = label.strip().upper()
                single_gene = re.fullmatch(r"[A-Z][A-Z0-9-]*", symbol) is not None
                if not single_gene and label != "IGH gene cluster":
                    raise ValueError(f"Unexpected multi-gene label on row {row_number}: {label}")
                records.append({
                    "workbook_row": row_number, "rsid": rsid, "chromosome": chrom,
                    "position_grch38": pos, "stage_i_ii_p": pvalue,
                    "published_nearest_gene": label,
                    "gene_symbol": symbol if single_gene else None,
                    "mapping_status": "nearest_protein_coding" if single_gene else "unresolved_cluster",
                })
        finally:
            book.close()
    variants = pd.DataFrame(records)
    if len(variants) != 83 or variants["rsid"].duplicated().any():
        raise ValueError("Unexpected variant count or duplicate rsIDs")
    return variants


def unpack_donor(raw, cache, donor):
    archive_path = raw / f"donor{donor}.zip"
    destination = cache / "microarray" / f"normalized_microarray_donor{donor}"
    destination.mkdir(parents=True)
    with ZipFile(archive_path) as archive:
        for name in AHBA_FILES:
            with archive.open(name) as source, (destination / name).open("wb") as target:
                shutil.copyfileobj(source, target, length=1024 * 1024)
    samples = pd.read_csv(destination / "SampleAnnot.csv")
    return donor, len(samples)


def get_expression(raw, cache, config, atlas_file, atlas_info, packages):
    data_path = Path(abagen.__file__).resolve().parent / "data"
    for name, spec in packages.items():
        check_source(data_path / name, spec, False)

    atlas = nib.load(atlas_file)
    labels = np.asanyarray(atlas.dataobj)
    allowed = atlas_info["id"].to_numpy()
    left_labels = np.where(np.isin(labels, allowed), labels, 0).astype(np.int16)
    if set(np.unique(left_labels)) != set(allowed) | {0}:
        raise ValueError("The left DK volume is missing an expected label")
    left_atlas = nib.Nifti1Image(left_labels, atlas.affine, atlas.header)
    donor_ids = config["donors"]
    with ThreadPoolExecutor(max_workers=2) as pool:
        total_samples = dict(pool.map(lambda donor: unpack_donor(raw, cache, donor), donor_ids))

    result, counts, report = abagen.get_expression_data(
        left_atlas, atlas_info=atlas_info, data_dir=str(cache),
        return_counts=True, return_donors=True, return_report=True, verbose=2, **config
    )
    if set(result) != set(donor_ids) or set(counts.columns) != set(donor_ids):
        raise ValueError("Unexpected donor IDs in abagen output")
    if any(set(frame.index) != set(allowed) for frame in result.values()):
        raise ValueError("Unexpected parcel IDs in donor-level abagen output")
    counts = counts.reindex(index=allowed, columns=donor_ids)
    if counts.isna().any().any() or (counts.to_numpy() < 0).any():
        raise ValueError("Donor counts are incomplete or invalid")

    reference_columns = result[donor_ids[0]].columns
    if not reference_columns.is_unique:
        raise ValueError("abagen produced duplicate gene symbol columns")
    frames = []
    donor_qa = []
    for donor in donor_ids:
        frame = result[donor].reindex(allowed)
        if not frame.columns.equals(reference_columns):
            raise ValueError("abagen gene columns differed across donors")
        sample_counts = counts[donor]
        if frame.loc[sample_counts.eq(0)].notna().any().any():
            raise ValueError(f"Unexpected expression in unsampled parcels for donor {donor}")
        frames.append(frame.replace([np.inf, -np.inf], np.nan))
        donor_qa.append({
            "donor": donor, "input_samples_all_structures": total_samples[donor],
            "matched_left_cortical_samples": int(sample_counts.sum()),
            "sampled_left_cortical_parcels": int(sample_counts.gt(0).sum()),
            "unsampled_left_cortical_parcels": int(sample_counts.eq(0).sum()),
            "missing_values_in_sampled_parcels": int(frame.loc[sample_counts.gt(0)].isna().sum().sum()),
        })
    # For each parcel and gene, weight each available donor equally.
    combined = pd.concat(frames).groupby(level=0, sort=False).mean().reindex(allowed)
    return combined, counts, donor_qa, report.replace("\\n", "\n")


def build(args):
    raw = args.raw_dir
    raw.mkdir(parents=True, exist_ok=True)
    output = args.results_dir
    output.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((ROOT / "SOURCES_STAGE_2.json").read_text())
    config = json.loads((ROOT / "stage2_config.json").read_text())
    for spec in manifest["sources"]:
        check_source(raw / spec["file"], spec, args.fetch)
    atlas_dir = ROOT / "data/raw"
    stage1 = json.loads((ROOT / "SOURCES.json").read_text())
    for name in ("atlas-desikankilliany.nii.gz", "atlas-desikankilliany.csv"):
        spec = next(row for row in stage1 if row["file"] == name)
        check_source(atlas_dir / name, spec, False)
    lookup = pd.read_csv(atlas_dir / "atlas-desikankilliany.csv", keep_default_na=False)
    atlas_info = lookup.query("hemisphere == 'L' and structure == 'cortex'").reset_index(drop=True)
    variants = read_variant_map(raw / "bellenguez_supp.xlsx", config["gwas_combined_p_threshold"])
    variants.to_csv(output / "variant_to_gene.csv", index=False)

    outcome = pd.read_csv(output / "frozen_dincer_coverage.csv", float_precision="round_trip")
    expected, _ = freeze_outcome()
    pd.testing.assert_frame_equal(outcome, expected, check_exact=True)
    keys = atlas_info[["id", "hemisphere", "label"]].rename(columns={"id": "atlas_id", "label": "parcel"})
    if not keys.equals(outcome[keys.columns]):
        raise ValueError("Outcome parcel keys or label names differ from atlas information")

    with TemporaryDirectory(dir=args.scratch_dir) as temporary:
        expr, counts, donor_qa, report = get_expression(
            raw, Path(temporary), config["abagen"], atlas_dir / "atlas-desikankilliany.nii.gz",
            atlas_info, manifest["abagen_resources"],
        )

    candidate = sorted(variants["gene_symbol"].dropna().unique())
    normalized = pd.Index(str(symbol).strip().upper() for symbol in expr.columns)
    if not normalized.is_unique:
        raise ValueError("Case-normalized AHBA symbols map ambiguously to expression columns")
    expr.columns = normalized
    matched = sorted(set(candidate) & set(normalized))
    sampled = counts.gt(0).any(axis=1)
    if not sampled.any():
        raise ValueError("No left cortical parcel has AHBA expression")
    sampled_expr = expr.loc[sampled, matched]
    audit = pd.DataFrame({"gene_symbol": candidate})
    audit["ahba_symbol_matched"] = audit["gene_symbol"].isin(matched)
    audit["missing_sampled_parcels"] = audit["gene_symbol"].map(sampled_expr.isna().sum()).astype("Int64")
    audit["sd_across_sampled_parcels"] = audit["gene_symbol"].map(sampled_expr.std(ddof=0))
    audit["included_in_score"] = (
        audit["ahba_symbol_matched"] & audit["missing_sampled_parcels"].eq(0).fillna(False)
        & audit["sd_across_sampled_parcels"].gt(0)
    )
    selected = audit.loc[audit["included_in_score"], "gene_symbol"].tolist()
    if not selected:
        raise ValueError("No expressed, nonconstant GWAS-mapped genes pass the frozen rules")

    # Standardize each included gene across expression-covered parcels; use the same genes everywhere.
    score_input = sampled_expr[selected]
    standardized = (score_input - score_input.mean()) / score_input.std(ddof=0)
    score = standardized.mean(axis=1).reindex(expr.index)
    expr_table = keys.join(expr[matched].reset_index(drop=True))
    # For joining, retain key types and the explicit all-missing rows.
    score_table = keys[KEY].assign(
        expression_score=score.to_numpy(),
        contributing_donors=counts.gt(0).sum(axis=1).to_numpy(),
        matched_samples=counts.sum(axis=1).to_numpy(),
        expression_status=np.where(score.notna(), "observed", "missing_expression"),
    )
    aligned = outcome.merge(score_table, on=KEY, how="outer", validate="one_to_one", indicator=True)
    if len(aligned) != len(outcome) or not aligned["_merge"].eq("both").all():
        raise ValueError("Expression and phenotype parcel keys did not match one-to-one")
    aligned.drop(columns="_merge").to_csv(output / "aligned_inputs.csv", index=False)
    expr_table.to_csv(output / "left_dk_expression.csv", index=False)
    audit.to_csv(output / "gene_matching.csv", index=False)
    keys.join(counts.reset_index(drop=True)).to_csv(output / "sample_counts_by_parcel_donor.csv", index=False)
    pd.DataFrame(donor_qa).to_csv(output / "donor_coverage.csv", index=False)
    (output / "abagen_methods.txt").write_text(report + "\n")

    summary = {
        "python": platform.python_version(), "abagen": abagen.__version__,
        "preparation_seed": config["preparation_seed"],
        "variants_passing_threshold": len(variants),
        "variants_without_single_gene": int(variants["gene_symbol"].isna().sum()),
        "unique_candidate_genes": len(candidate),
        "abagen_gene_columns": len(normalized),
        "matched_gene_count": len(matched),
        "unmatched_genes": sorted(set(candidate) - set(matched)),
        "genes_with_missing_sampled_parcels": int(audit["missing_sampled_parcels"].gt(0).sum()),
        "constant_matched_genes": int(audit["sd_across_sampled_parcels"].eq(0).sum()),
        "genes_in_expression_score": len(selected),
        "missing_matched_expression_values": int(expr[matched].isna().sum().sum()),
        "missing_expression_parcels": keys.loc[~sampled.to_numpy(), "parcel"].tolist(),
        "matched_samples_total": int(counts.to_numpy().sum()),
        "score_missing_parcels": int(score.isna().sum()),
        "joined_parcels": len(aligned),
        "frozen_outcome_sha256": hashlib.sha256((output / "frozen_dincer_coverage.csv").read_bytes()).hexdigest(),
    }
    (output / "expression_checks.json").write_text(json.dumps(summary, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "data/raw/stage2")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results/stage2")
    parser.add_argument("--scratch-dir", type=Path, help="Directory with at least 4.3 GB free for temporary AHBA extraction.")
    parser.add_argument("--fetch", action="store_true", help="Download missing pinned Stage 2 sources.")
    build(parser.parse_args())


if __name__ == "__main__":
    main()
