#!/usr/bin/env python3
"""Plot REF-stitched and ALT continuous AlphaGenome contact architecture."""

from __future__ import annotations

import argparse
import csv
import os
import pickle
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Polygon
import matplotlib.patheffects as path_effects
import numpy as np
from scipy.ndimage import rotate

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_new_hijacking_cases_complete as base
import plot_hijacking_selected_tracks as selected
from run_alphagenome_benchmark import API_KEY_ENV, build_input, import_alphagenome, read_fai


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "config/enhancer_hijacking_gt1mb_inputs.tsv"
BIN_SCAN = ROOT / "results/enhancer_hijacking_selected_tracks/donor_bin_contact_scan.tsv"
OUTROOT = ROOT / "results/structural_contact_architecture"
JUNCTION = 524_288


def selected_matrix(data, selection):
    matrix = np.asarray(data.values[..., selection["index"]], dtype=float)
    while matrix.ndim > 2:
        matrix = np.nanmean(matrix, axis=-1)
    return matrix, int(data.resolution)


def triangular_mesh(ax, matrix, resolution, norm):
    """Render a square contact matrix as a 45-degree triangular architecture."""
    width_mb = matrix.shape[0] * resolution / 1e6
    rotated = rotate(matrix, 45, reshape=True, order=1, mode="constant", cval=np.nan)
    return ax.imshow(
        rotated,
        origin="lower",
        extent=(0, width_mb, -width_mb / 2, width_mb / 2),
        cmap="RdYlBu_r",
        norm=norm,
        interpolation="nearest",
        aspect="auto",
        rasterized=True,
    )


def triangular_contact_box(ax, target_interval, donor_interval, resolution):
    """Outline the matrix pixels used for target-to-candidate-bin contact."""
    def snap(interval):
        lo = max(0, interval[0] // resolution) * resolution
        hi = min(1_048_576, int(np.ceil(interval[1] / resolution)) * resolution)
        return lo, hi

    target = snap(target_interval)
    donor = snap(donor_interval)
    pairs = (
        (target[0], donor[0]),
        (target[0], donor[1]),
        (target[1], donor[1]),
        (target[1], donor[0]),
    )
    vertices = [((a + b) / 2e6, abs(b - a) / 2e6) for a, b in pairs]
    patch = Polygon(vertices, closed=True, facecolor="none", edgecolor="#00e5ff", linewidth=3.0, zorder=20)
    patch.set_path_effects([path_effects.Stroke(linewidth=5.0, foreground="#102a43"), path_effects.Normal()])
    ax.add_patch(patch)
    center = np.mean(np.asarray(vertices), axis=0)
    ax.annotate(
        "TSS +/-10 kb x\ncandidate donor bin (50 kb)",
        xy=center, xytext=(8, 10), textcoords="offset points",
        color="#102a43", fontsize=8, fontweight="bold", zorder=21,
        bbox={"boxstyle": "round,pad=0.25", "facecolor": "white", "edgecolor": "#00e5ff", "alpha": 0.9},
        arrowprops={"arrowstyle": "->", "color": "#102a43", "lw": 1.5},
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", default="EH01")
    parser.add_argument("--cached", action="store_true", help="Use existing local EH01 prediction pickles")
    args = parser.parse_args()

    rows = list(csv.DictReader(INPUT.open(), delimiter="\t"))
    row = next(r for r in rows if r["case_id"] == args.case)
    cid = row["case_id"]
    bin_rows = list(csv.DictReader(BIN_SCAN.open(), delimiter="\t"))
    selected_bin = next(
        r for r in bin_rows
        if r["case_id"] == cid and r["selected_max_alt"].lower() == "true"
    )
    specs = {name: base.spec(row, name) for name in ("REF-left", "REF-right", "ALT-junction")}
    _, dc = import_alphagenome()
    matrices = {}
    resolution = None
    selection = None
    if args.cached:
        if cid != "EH01":
            raise SystemExit("Local prediction cache is available only for EH01")
        cache = ROOT / "results/predictions/by_sequence"
        for name in specs:
            print(cid, "cached", name, flush=True)
            with (cache / f"{name}.pkl").open("rb") as handle:
                prediction = pickle.load(handle)
            output = prediction.get(dc.OutputType.CONTACT_MAPS)
            if selection is None:
                selection = selected.choose(output, cid, "CONTACT_MAPS")
            matrices[name], resolution = selected_matrix(output, selection)
            del prediction, output
    else:
        key = os.environ.get(API_KEY_ENV)
        if not key:
            raise SystemExit(f"Missing {API_KEY_ENV}")
        fai = read_fai(Path(str(base.FASTA) + ".fai"))
        sequences = {name: build_input(spec, base.FASTA, fai) for name, spec in specs.items()}
        model = dc.create(key)
        outputs = {}
        for name in specs:
            print(cid, name, flush=True)
            outputs[name] = model.predict_sequence(
                sequences[name], requested_outputs=[dc.OutputType.CONTACT_MAPS], ontology_terms=None
            ).get(dc.OutputType.CONTACT_MAPS)
        selection = selected.choose(outputs["REF-left"], cid, "CONTACT_MAPS")
        for name, output in outputs.items():
            matrices[name], resolution = selected_matrix(output, selection)

    n = matrices["ALT-junction"].shape[0]
    mid = n // 2
    ref_stitched = np.full((n, n), np.nan)
    ref_stitched[:mid, :mid] = matrices["REF-left"][:mid, :mid]
    ref_stitched[mid:, mid:] = matrices["REF-right"][mid:, mid:]
    alt = matrices["ALT-junction"]

    pooled = np.concatenate([ref_stitched[np.isfinite(ref_stitched)], alt[np.isfinite(alt)]])
    limit = float(np.nanpercentile(np.abs(pooled), 99)) or 1.0
    norm = TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit)
    max_sep_mb = n * resolution / 2e6

    fig, axes = plt.subplots(2, 1, figsize=(15, 6.8), sharex=True, constrained_layout=True)
    im = triangular_mesh(axes[0], ref_stitched, resolution, norm)
    triangular_mesh(axes[1], alt, resolution, norm)
    for ax, label in zip(axes, ("REF contacts (stitched; cross-junction undefined)", "ALT contacts (continuous allele)")):
        ax.axvline(JUNCTION / 1e6, color="#334e68", linestyle="--", linewidth=1.1)
        ax.set_ylim(0, max_sep_mb)
        ax.set_ylabel("Half-separation (Mb)")
        ax.text(0.006, 0.92, label, transform=ax.transAxes, fontweight="bold", va="top")
        ax.grid(False)
    width_mb = n * resolution / 1e6
    seam_mb = JUNCTION / 1e6
    # Draw only the portion of the cross-junction boundary that lies inside
    # the ALT contact triangle; do not extend it through undefined white space.
    x_guide = np.linspace(width_mb / 4, 3 * width_mb / 4, 500)
    axes[1].plot(
        x_guide, np.abs(x_guide - seam_mb),
        color="#6f42c1", linestyle="--", linewidth=1.3,
    )
    detail = selected.DETAIL[cid]
    tss_genomic = detail["gene_span"][0] if detail["strand"] == "+" else detail["gene_span"][1] - 1
    tss = base.project(specs["ALT-junction"], row["chrom"], tss_genomic)
    if tss is None:
        raise RuntimeError(f"{cid}: target TSS is absent from ALT-junction")
    donor_interval = (
        JUNCTION + int(selected_bin["relative_start_bp"]),
        JUNCTION + int(selected_bin["relative_end_bp"]),
    )
    triangular_contact_box(
        axes[1], (tss - 10_000, tss + 10_001), donor_interval, resolution
    )
    axes[1].set_xlabel("Compressed allelic coordinate (Mb; junction at 0.524 Mb)")
    axes[1].text(
        0.5, 0.94, "Above the purple V = cross-junction contacts",
        transform=axes[1].transAxes, ha="center", va="top", color="#6f42c1", fontweight="bold"
    )
    fig.colorbar(im, ax=axes, shrink=0.72, pad=0.015, label="AlphaGenome contact log-fold over distance expectation")
    fig.suptitle(f"{cid} {row['case_name']} structural contact architecture | deletion seam")

    outdir = OUTROOT / f"{cid}_{row['case_name']}"
    outdir.mkdir(parents=True, exist_ok=True)
    outfile = outdir / "REF_stitched_ALT_continuous_contact_architecture.png"
    fig.savefig(outfile, dpi=220, bbox_inches="tight")
    plt.close(fig)
    (outdir / "track_metadata.txt").write_text(selection["metadata"] + "\n")
    print(outfile, flush=True)


if __name__ == "__main__":
    main()
