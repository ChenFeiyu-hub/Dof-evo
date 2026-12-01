"""Export comparable observations from the manuscript's supplementary Table S4."""
import argparse
import csv
import os
from pathlib import Path
from tempfile import TemporaryDirectory

FIELDS = ("Species", "Protein_ID", "Dof_Name", "Dof_Type", "Dataset", "log2FoldChange", "pvalue", "padj")
DATASET_HEADERS = ("Dataset", "Dataset form PhytoStress", "Dataset from PhytoStress")


def extract(workbook, sheet, out):
    from openpyxl import load_workbook

    book = load_workbook(workbook, read_only=True, data_only=True)
    try:
        rows = book[sheet].values
        for row in rows:
            names = [str(value).strip() if value is not None else "" for value in row]
            names = ["Dataset" if name in DATASET_HEADERS else name for name in names]
            if set(FIELDS).issubset(names):
                break
        else:
            raise ValueError(f"Missing Table S4 headers in worksheet {sheet!r}")
        if any(names.count(field) != 1 for field in FIELDS):
            raise ValueError("Ambiguous Table S4 columns")
        indices = [names.index(field) for field in FIELDS]
        out.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=out.parent) as scratch:
            pending = Path(scratch)/"rows.csv"
            with pending.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, lineterminator="\n")
                writer.writerow(FIELDS)
                count = 0
                for row in rows:
                    values = [row[i] for i in indices]
                    if all(value is None for value in values):
                        continue
                    if any(values[i] is None for i in (0, 1, 4)):
                        raise ValueError("A populated Table S4 row lacks a species, protein ID or dataset")
                    writer.writerow(values)
                    count += 1
            if count==0:
                raise ValueError("No Table S4 observations found")
            # Publish the complete CSV only if the name is still free.
            if os.name == "nt":
                pending.rename(out)
            else:
                os.link(pending, out)
        return count
    finally:
        book.close()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workbook", type=Path, required=True)
    ap.add_argument("--sheet", default="Table S4")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    print(f"Exported {extract(args.workbook, args.sheet, args.out)} observations")
