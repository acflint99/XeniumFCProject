#!/usr/bin/env python3
"""Combine completed per-sample spatial CSVs after the full array finishes."""

import argparse
import csv
from pathlib import Path


def read_rows(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        return reader.fieldnames, list(reader)


def write_rows(path, columns, rows):
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--manifest", default="config/final_review_spatial_inputs.csv")
parser.add_argument("--out", default="outputs/xenium/subcluster_label_troubleshooting/final_label_review_spatial_corrected_20261215")
parser.add_argument("--expression-out", default="outputs/xenium/subcluster_label_troubleshooting/final_label_review_20261215")
args = parser.parse_args()
out = Path(args.out)
result_dir = out / "spatial_results"
_, samples = read_rows(Path(args.manifest))
names = [row["sample"] for row in samples]
if len(names) != 41 or len(set(names)) != 41:
    raise SystemExit("Expected 41 distinct samples in spatial manifest")
expression_out = Path(args.expression_out)
if not (expression_out / "EXPRESSION_COMPLETED.txt").is_file():
    raise SystemExit("Expression stage has not completed")
if not (expression_out / "EXPRESSION_PLOTS_COMPLETED.txt").is_file():
    raise SystemExit("Expression plots have not completed")

statuses = []
neighbors = []
status_columns = neighbor_columns = None
for sample in names:
    finished = result_dir / f"{sample}_finished.txt"
    status_file = result_dir / f"{sample}_status.csv"
    if not finished.is_file() or not status_file.is_file():
        raise SystemExit(f"Missing completed spatial result: {sample}")
    columns, rows = read_rows(status_file)
    if len(rows) != 1 or rows[0]["sample"] != sample or rows[0]["status"] != "complete":
        raise SystemExit(f"Incomplete spatial coverage: {sample}: {rows}")
    if status_columns is None:
        status_columns = columns
    elif columns != status_columns:
        raise SystemExit(f"Status columns differ: {sample}")
    statuses.extend(rows)
    neighbor_file = result_dir / f"{sample}_neighbors.csv"
    if neighbor_file.is_file():
        columns, rows = read_rows(neighbor_file)
        if neighbor_columns is None:
            neighbor_columns = columns
        elif columns != neighbor_columns:
            raise SystemExit(f"Neighbor columns differ: {sample}")
        neighbors.extend(rows)

if not neighbors:
    raise SystemExit("No spatial neighbor results were produced")
for name in ("spatial_status.csv", "spatial_neighbors.csv", "REVIEW_RUN_FINISHED.txt"):
    if (out / name).exists():
        raise SystemExit(f"Refusing to replace existing output: {out / name}")
write_rows(out / "spatial_status.csv", status_columns, statuses)
write_rows(out / "spatial_neighbors.csv", neighbor_columns, neighbors)
(out / "REVIEW_RUN_FINISHED.txt").write_text(
    f"Expression evidence: {expression_out}. All 41 spatial samples completed. No labels changed.\n"
)
print("Final review complete: 41 spatial samples and expression evidence")
