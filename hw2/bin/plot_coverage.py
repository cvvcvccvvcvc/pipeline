#!/usr/bin/env python
import csv
import sys
from collections import OrderedDict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    if len(sys.argv) != 5:
        raise SystemExit("Usage: plot_coverage.py coverage.tsv coverage.png summary.tsv sample")

    coverage_tsv, output_png, summary_tsv, sample = sys.argv[1:]
    contigs = OrderedDict()
    total_rows = 0
    max_depth = 0

    with open(coverage_tsv, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for row in reader:
            if len(row) < 3:
                continue
            contig, pos, depth = row[0], int(row[1]), int(row[2])
            values = contigs.setdefault(contig, [])
            values.append((pos, depth))
            total_rows += 1
            max_depth = max(max_depth, depth)

    if not contigs:
        raise ValueError("Coverage file is empty")

    with open(summary_tsv, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample", "contig", "length", "mean_depth", "covered_bases", "breadth"])
        for contig, values in contigs.items():
            depths = [depth for _, depth in values]
            length = len(depths)
            covered = sum(1 for depth in depths if depth > 0)
            mean_depth = sum(depths) / length if length else 0.0
            breadth = covered / length if length else 0.0
            writer.writerow([sample, contig, length, f"{mean_depth:.3f}", covered, f"{breadth:.5f}"])

    max_points = 100000
    stride = max(1, total_rows // max_points)

    xs = []
    ys = []
    boundaries = []
    offset = 0
    seen = 0

    for contig, values in contigs.items():
        for pos, depth in values:
            if seen % stride == 0:
                xs.append(offset + pos)
                ys.append(depth)
            seen += 1
        offset += len(values)
        boundaries.append(offset)

    fig, ax = plt.subplots(figsize=(14, 5), constrained_layout=True)
    ax.plot(xs, ys, linewidth=0.6, color="#2563eb")

    if len(boundaries) <= 30:
        for boundary in boundaries[:-1]:
            ax.axvline(boundary, color="0.82", linewidth=0.5)

    ax.set_title(f"Coverage depth for {sample}")
    ax.set_xlabel("Reference position (contigs concatenated, bp)")
    ax.set_ylabel("Coverage depth (reads)")
    ax.set_xlim(left=0, right=max(offset, 1))
    ax.set_ylim(bottom=0, top=max_depth * 1.05 if max_depth else 1)
    ax.grid(alpha=0.25, linewidth=0.5)
    fig.savefig(output_png, dpi=180)


if __name__ == "__main__":
    main()
