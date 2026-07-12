#!/usr/bin/env python3
"""Plot completed text-only AlphaGenome benchmark summaries."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results" / "benchmark_text"
PLOTS = RESULTS / "plots"
DELETION_IDS = [str(i) for i in range(1, 9)]
SHORT = {
    "1": "FGF9", "2": "PAX3", "3": "LMNB1", "4": "PAX6",
    "5": "FOXF1", "6": "DLX5/6", "7": "TAL1*", "8": "FOXL2",
}


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def plot_effects(rows: list[dict[str, str]]) -> None:
    selected = [r for r in rows if r["case_id"] in DELETION_IDS and r["output_type"] in {"RNA_SEQ", "CAGE"}]
    fig, ax = plt.subplots(figsize=(12, 6), constrained_layout=True)
    x = np.arange(len(selected))
    colors = ["#2b6cb0" if r["output_type"] == "RNA_SEQ" else "#dd6b20" for r in selected]
    values = [float(r["log2_ratio_mean"]) for r in selected]
    ax.bar(x, values, color=colors, alpha=0.88)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.axhline(0.25, color="#718096", linestyle="--", linewidth=0.8)
    ax.axhline(-0.25, color="#718096", linestyle="--", linewidth=0.8)
    labels = [f"{SHORT[r['case_id']]}\n{r['output_type'].replace('_SEQ','')}" for r in selected]
    ax.set_xticks(x, labels, rotation=55, ha="right", fontsize=8)
    ax.set_ylabel("log2(ALT / REF) target signal")
    ax.set_title("AlphaGenome deletion benchmark: completed RNA/CAGE effects")
    ax.grid(axis="y", alpha=0.2)
    fig.savefig(PLOTS / "deletion_expression_effects.png", dpi=200)
    plt.close(fig)


def plot_coverage(rows: list[dict[str, str]]) -> None:
    modalities = ["RNA_SEQ", "CAGE", "ATAC", "DNASE", "H3K27ac", "CTCF", "CONTACT_MAPS", "SPLICING"]
    matrix = np.zeros((8, len(modalities)), dtype=int)
    present = {(r["case_id"], r["output_type"]) for r in rows}
    for i, case_id in enumerate(DELETION_IDS):
        matrix[i, 0] = (case_id, "RNA_SEQ") in present
        matrix[i, 1] = (case_id, "CAGE") in present
        matrix[i, 2] = (case_id, "ATAC") in present
        matrix[i, 3] = (case_id, "DNASE") in present
        matrix[i, 4] = (case_id, "CHIP_HISTONE") in present
        matrix[i, 5] = (case_id, "CHIP_TF") in present
        matrix[i, 6] = (case_id, "CONTACT_MAPS") in present
        matrix[i, 7] = any((case_id, x) in present for x in ["SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS"])
    fig, ax = plt.subplots(figsize=(10, 5), constrained_layout=True)
    ax.imshow(matrix, cmap=matplotlib.colors.ListedColormap(["#edf2f7", "#38a169"]), vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(modalities)), modalities, rotation=35, ha="right")
    ax.set_yticks(range(8), [SHORT[x] for x in DELETION_IDS])
    for i in range(8):
        for j in range(len(modalities)):
            ax.text(j, i, "done" if matrix[i, j] else "missing", ha="center", va="center", fontsize=7, color="white" if matrix[i, j] else "#4a5568")
    ax.set_title("Current modality coverage (* synthetic STIL–TAL1 allele)")
    fig.savefig(PLOTS / "modality_coverage.png", dpi=200)
    plt.close(fig)


def plot_cases(rows: list[dict[str, str]]) -> None:
    outdir = PLOTS / "by_case"
    outdir.mkdir(parents=True, exist_ok=True)
    for case_id in DELETION_IDS:
        case_rows = [r for r in rows if r["case_id"] == case_id and r["output_type"] in {"RNA_SEQ", "CAGE"}]
        if not case_rows:
            continue
        labels = [f"{r['target']}\n{r['output_type'].replace('_SEQ','')}\n{r['biosample']}" for r in case_rows]
        ref = [float(r["ref_mean"]) for r in case_rows]
        alt = [float(r["alt_mean"]) for r in case_rows]
        x = np.arange(len(case_rows))
        fig, ax = plt.subplots(figsize=(max(7, 1.7 * len(case_rows)), 5), constrained_layout=True)
        ax.bar(x - 0.18, ref, width=0.36, label="REF", color="#4a5568")
        ax.bar(x + 0.18, alt, width=0.36, label="ALT", color="#c53030")
        ax.set_xticks(x, labels, rotation=25, ha="right", fontsize=8)
        ax.set_ylabel("Mean predicted signal")
        ax.set_title(f"Case {case_id}: {SHORT[case_id]} target signal")
        ax.legend(frameon=False)
        ax.grid(axis="y", alpha=0.18)
        fig.savefig(outdir / f"case_{case_id}_{SHORT[case_id].replace('/','_').replace('*','')}.png", dpi=200)
        plt.close(fig)


def main() -> None:
    PLOTS.mkdir(parents=True, exist_ok=True)
    rows = read_rows(RESULTS / "all_cases_ref_alt_comparison.tsv")
    plot_effects(rows)
    plot_coverage(rows)
    plot_cases(rows)
    print(f"Wrote benchmark plots to {PLOTS}")


if __name__ == "__main__":
    main()
