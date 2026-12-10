"""Extract the older-control minus amnestic-LOAD contrast from published sTable 4."""
import argparse
import csv
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
REGIONS = {
    "SUB": ("Subiculum", "ASHS volume"),
    "DG": ("Dentate gyrus", "ASHS volume"),
    "CA1": ("Cornu ammonis 1", "ASHS volume"),
    "ERC": ("Entorhinal cortex", "ASHS cortical thickness"),
    "BA35": ("Brodmann area 35", "ASHS cortical thickness"),
    "BA36": ("Brodmann area 36", "ASHS cortical thickness"),
    "PHC": ("Parahippocampal cortex", "ASHS cortical thickness"),
    "Total HC": ("Total hippocampus", "ASHS volume"),
    "AMY": ("Amygdala", "ASHS volume"),
    "LT": ("Lateral temporal", "DK composite cortical thickness"),
    "LP": ("Lateral parietal", "DK composite cortical thickness"),
    "MP": ("Medial parietal", "DK composite cortical thickness"),
    "FL": ("Frontal", "DK composite cortical thickness"),
    "OL": ("Occipital", "DK composite cortical thickness"),
}


def node_text(element):
    return "".join(part.text or "" for part in element.findall(".//w:t", NS)).strip()


def read_supplement(path):
    with ZipFile(path) as package:
        document = ElementTree.fromstring(package.read("word/document.xml"))
    body = list(document.find("w:body", NS))
    heading_index, = [
        index for index, child in enumerate(body)
        if child.tag.endswith("}p") and node_text(child).startswith("sTable 4.")
    ]
    table = next(child for child in body[heading_index + 1:] if child.tag.endswith("}tbl"))
    rows = [
        [node_text(cell) for cell in row.findall("w:tc", NS)]
        for row in table.findall("w:tr", NS)
    ]
    if rows[0] != ["", "YCU vs. aEOAD", "OCU vs. aLOAD", "aEOAD vs. aLOAD"]:
        raise ValueError("Unexpected contrast headers")
    if rows[1][4:7] != ["mean difference", "pFDR", "pFDR age adjusted"]:
        raise ValueError("Unexpected statistic headers")
    if [row[0] for row in rows[2:]] != list(REGIONS):
        raise ValueError("Unexpected regions in sTable 4")
    for code, _, _, _, difference, p_fdr, p_fdr_age, _, _ in rows[2:]:
        region, measure = REGIONS[code]
        yield {
            "source_row": code,
            "region": region,
            "measure": measure,
            "hemisphere": "bilateral average",
            "ocu_minus_aload_difference_in_z_scores": difference,
            "p_fdr": p_fdr,
            "p_fdr_age_adjusted": p_fdr_age,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, default=ROOT / "data/raw")
    parser.add_argument("--results-dir", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    rows = list(read_supplement(args.raw_dir / "wuestefeld_supp2.docx"))
    args.results_dir.mkdir(parents=True, exist_ok=True)
    path = args.results_dir / "biofinder2_stable4.csv"
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
