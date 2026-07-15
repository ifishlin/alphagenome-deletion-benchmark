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
import numpy as np
from scipy.ndimage import rotate

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_new_hijacking_cases_complete as base
import plot_hijacking_selected_tracks as selected
from run_alphagenome_benchmark import API_KEY_ENV, build_input, import_alphagenome, read_fai


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "config/enhancer_hijacking_gt1mb_inputs.tsv"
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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", default="EH01")
    parser.add_argument("--cached", action="store_true", help="Use existing local EH01 prediction pickles")
    args = parser.parse_args()

    rows = list(csv.DictReader(INPUT.open(), delimiter="\t"))
    row = next(r for r in rows if r["case_id"] == args.case)
    cid = row["case_id"]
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
