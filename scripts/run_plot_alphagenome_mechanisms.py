#!/usr/bin/env python3
"""Query and plot regulatory/contact mechanisms for deletion benchmarks."""

from __future__ import annotations

import argparse
import gc
import json
import os
from pathlib import Path
import re
import sys
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import rotate

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_alphagenome_benchmark import (  # noqa: E402
    API_KEY_ENV, DEFAULT_CONFIG, ROOT, build_input, import_alphagenome,
    load_config, project_position, read_fai, selected_cases,
)


DEFAULT_OUTDIR = ROOT / "results" / "benchmark_mechanism_plots"
ONE_D_OUTPUTS = ["ATAC", "DNASE", "CHIP_HISTONE", "CHIP_TF"]
DISPLAY_NAMES = {"ATAC": "ATAC", "DNASE": "DNase", "CHIP_HISTONE": "H3K27ac", "CHIP_TF": "CTCF"}


def meta_text(metadata: Any, index: int) -> str:
    if metadata is None or index >= len(metadata):
        return ""
    return " ".join(str(x) for x in metadata.iloc[index].fillna("").tolist()).lower()


def select_track_indices(output_name: str, data: Any) -> list[int]:
    selected = []
    for index in range(data.values.shape[-1]):
        text = meta_text(data.metadata, index)
        if output_name == "CHIP_HISTONE" and "h3k27ac" not in text:
            continue
        if output_name == "CHIP_TF" and "ctcf" not in text:
            continue
        selected.append(index)
    return selected


def summarized_signal(output_name: str, data: Any) -> tuple[np.ndarray, int, int] | None:
    indices = select_track_indices(output_name, data)
    if not indices:
        return None
    values = np.asarray(data.values[..., indices], dtype=np.float32)
    signal = np.nanmean(values, axis=-1)
    return signal, int(data.resolution), len(indices)


def target_relative(case: dict[str, Any], input_spec: dict[str, Any]) -> int | None:
    target = case["targets"][0]
    tss = target["start"] if target["strand"] == "+" else target["end"] - 1
    return project_position(input_spec, target["chrom"], tss)


def plot_1d_pair(
    case: dict[str, Any], output_name: str, ref: tuple[np.ndarray, int, int],
    alt: tuple[np.ndarray, int, int], ref_spec: dict[str, Any], alt_spec: dict[str, Any],
    outdir: Path,
) -> None:
    ref_signal, ref_res, ref_n = ref
    alt_signal, alt_res, alt_n = alt
    if ref_res != alt_res or ref_signal.shape != alt_signal.shape:
        return
    target = target_relative(case, ref_spec)
    alt_target = target_relative(case, alt_spec)
    if target is None or alt_target is None or target != alt_target:
        return
    x = np.arange(len(ref_signal)) * ref_res
    diff = alt_signal - ref_signal
    junction = alt_spec["segments"][0][2] - alt_spec["segments"][0][1] if len(alt_spec["segments"]) > 1 else None
    fig, axes = plt.subplots(3, 2, figsize=(15, 8), constrained_layout=True)
    panels = [
        (ref_signal, f"{ref_spec['id']}"),
        (alt_signal, f"{alt_spec['id']}"),
        (diff, f"{alt_spec['id']} − {ref_spec['id']}"),
    ]
    half = 100_000
    zoom = (x >= target - half) & (x <= target + half)
    for row, (signal, label) in enumerate(panels):
        color = "#805ad5" if "−" in label else ("#4a5568" if label == ref_spec["id"] else "#c53030")
        axes[row, 0].plot(x / 1000, signal, color=color, linewidth=0.8)
        axes[row, 0].axvline(target / 1000, color="black", linestyle="--", linewidth=0.7)
        if junction is not None:
            axes[row, 0].axvline(junction / 1000, color="#dd6b20", linestyle=":", linewidth=1.1)
        axes[row, 0].set_ylabel(label)
        axes[row, 1].plot((x[zoom] - target) / 1000, signal[zoom], color=color, linewidth=0.9)
        axes[row, 1].axvline(0, color="black", linestyle="--", linewidth=0.7)
        if junction is not None and abs(junction - target) <= half:
            axes[row, 1].axvline((junction - target) / 1000, color="#dd6b20", linestyle=":", linewidth=1.1)
        axes[row, 0].grid(alpha=0.15); axes[row, 1].grid(alpha=0.15)
    axes[-1, 0].set_xlabel("Sequence-relative position (kb)")
    axes[-1, 1].set_xlabel("Position relative to target TSS (kb)")
    axes[0, 0].set_title("Full 1-Mb input")
    axes[0, 1].set_title("Target TSS ±100 kb")
    axes[0, 0].text(0.01, 0.92, "black dashed: target TSS; orange dotted: REF-aligned breakpoint / ALT junction", transform=axes[0, 0].transAxes, fontsize=8)
    display_name = DISPLAY_NAMES[output_name]
    fig.suptitle(f"Case {case['id']} {case['name']} — {display_name} ({ref_n}/{alt_n} selected tracks)")
    fig.savefig(outdir / f"{display_name}.png", dpi=180)
    plt.close(fig)


def plot_contact_pair(
    case: dict[str, Any], ref_data: Any, alt_data: Any, outdir: Path,
) -> None:
    ref = np.nanmean(np.asarray(ref_data.values, dtype=np.float32), axis=-1)
    alt = np.nanmean(np.asarray(alt_data.values, dtype=np.float32), axis=-1)
    if ref.shape != alt.shape or ref.ndim != 2:
        return
    diff = alt - ref
    resolution = int(ref_data.resolution)
    extent = (0, ref.shape[0] * resolution / 1000, 0, ref.shape[1] * resolution / 1000)
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), constrained_layout=True)
    for axis, matrix, title in zip(axes, [ref, alt, diff], ["REF", "ALT", "ALT − REF"], strict=True):
        if title == "ALT − REF":
            vmax = float(np.nanpercentile(np.abs(matrix), 99)) or 1.0
            axis.imshow(matrix, origin="lower", extent=extent, cmap="coolwarm", vmin=-vmax, vmax=vmax)
        else:
            vmax = float(np.nanpercentile(matrix, 99)) or 1.0
            axis.imshow(matrix, origin="lower", extent=extent, cmap="magma", vmin=0, vmax=vmax)
        axis.set_title(title); axis.set_xlabel("Sequence position (kb)")
    axes[0].set_ylabel("Sequence position (kb)")
    fig.suptitle(f"Case {case['id']} {case['name']} — CONTACT_MAPS")
    fig.savefig(outdir / "CONTACT_MAPS.png", dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(3, 1, figsize=(15, 9), constrained_layout=True)
    for axis, matrix, title in zip(axes, [ref, alt, diff], ["REF", "ALT", "ALT − REF"], strict=True):
        rotated = rotate(matrix, 45, reshape=True, order=1, mode="constant", cval=np.nan)
        triangular = rotated[rotated.shape[0] // 2 :, :]
        if title == "ALT − REF":
            vmax = float(np.nanpercentile(np.abs(triangular), 99)) or 1.0
            axis.imshow(triangular, origin="lower", aspect="auto", cmap="coolwarm", vmin=-vmax, vmax=vmax)
        else:
            vmax = float(np.nanpercentile(triangular, 99)) or 1.0
            axis.imshow(triangular, origin="lower", aspect="auto", cmap="magma", vmin=0, vmax=vmax)
        axis.set_title(title); axis.set_yticks([]); axis.set_xticks([])
    fig.suptitle(f"Case {case['id']} {case['name']} — triangular CONTACT_MAPS")
    fig.savefig(outdir / "CONTACT_MAPS_TRIANGULAR.png", dpi=180)
    plt.close(fig)


def run_case(model: Any, dna_client: Any, config: dict[str, Any], case: dict[str, Any], outroot: Path, force: bool, contact_only: bool, regulatory_only: bool) -> None:
    fasta = Path(config["reference_fasta"]); fai = read_fai(Path(str(fasta) + ".fai"))
    specs = {x["id"]: x for x in case["inputs"]}
    ref_spec, alt_spec = specs[case["ref_input"]], specs[case["alt_input"]]
    sequences = {x["id"]: build_input(x, fasta, fai) for x in [ref_spec, alt_spec]}
    outdir = outroot / f"case_{case['id']}_{case['name']}"; outdir.mkdir(parents=True, exist_ok=True)
    missing = []
    regulatory_done = outdir / "regulatory_complete.txt"
    if not contact_only and (force or not regulatory_done.exists()):
        requested = [getattr(dna_client.OutputType, x) for x in ONE_D_OUTPUTS]
        outputs = {}
        for spec in [ref_spec, alt_spec]:
            print(f"[{case['id']}] regulatory {spec['id']}", flush=True)
            outputs[spec["id"]] = model.predict_sequence(
                sequences[spec["id"]], requested_outputs=requested,
                ontology_terms=case["ontology_terms"],
            )
        for name, output_type in zip(ONE_D_OUTPUTS, requested, strict=True):
            ref_data = outputs[ref_spec["id"]].get(output_type); alt_data = outputs[alt_spec["id"]].get(output_type)
            if ref_data is None or alt_data is None:
                missing.append(name); continue
            ref_signal = summarized_signal(name, ref_data); alt_signal = summarized_signal(name, alt_data)
            if ref_signal is None or alt_signal is None:
                missing.append(name); continue
            plot_1d_pair(case, name, ref_signal, alt_signal, ref_spec, alt_spec, outdir)
        del outputs; gc.collect()
        regulatory_done.write_text("complete\n")
    contact_path = outdir / "CONTACT_MAPS.png"
    contact_done = outdir / "contact_complete.txt"
    triangular_path = outdir / "CONTACT_MAPS_TRIANGULAR.png"
    if not regulatory_only and (force or not contact_done.exists() or not triangular_path.exists()):
        outputs = {}
        output_type = dna_client.OutputType.CONTACT_MAPS
        for spec in [ref_spec, alt_spec]:
            print(f"[{case['id']}] contact {spec['id']}", flush=True)
            outputs[spec["id"]] = model.predict_sequence(
                sequences[spec["id"]], requested_outputs=[output_type], ontology_terms=None,
            )
        ref_data = outputs[ref_spec["id"]].get(output_type); alt_data = outputs[alt_spec["id"]].get(output_type)
        if ref_data is not None and alt_data is not None:
            plot_contact_pair(case, ref_data, alt_data, outdir)
        else:
            missing.append("CONTACT_MAPS")
        del outputs; gc.collect()
        contact_done.write_text("complete\n")
    missing = [DISPLAY_NAMES[name] for name in ONE_D_OUTPUTS if not (outdir / f"{DISPLAY_NAMES[name]}.png").exists()]
    if not (outdir / "CONTACT_MAPS.png").exists(): missing.append("CONTACT_MAPS")
    (outdir / "status.txt").write_text(
        f"case\t{case['name']}\ncoordinate_confidence\t{case['coordinate_confidence']}\n"
        f"ontology_terms\t{','.join(case['ontology_terms'])}\nmissing_or_unsupported\t{','.join(sorted(set(missing)))}\n"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--cases", nargs="+")
    parser.add_argument("--allow-operational", action="store_true")
    parser.add_argument("--allow-synthetic", action="store_true")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--contact-only", action="store_true")
    parser.add_argument("--regulatory-only", action="store_true")
    args = parser.parse_args()
    config = load_config(args.config); cases = selected_cases(config, args.cases)
    cases = [c for c in cases if c["id"] != "9"]
    allowed = []
    for case in cases:
        if case["coordinate_confidence"] == "synthetic" and not args.allow_synthetic: continue
        if case["coordinate_confidence"] == "operational" and not args.allow_operational: continue
        allowed.append(case)
    api_key = os.environ.get(API_KEY_ENV)
    if not api_key: raise SystemExit(f"Missing {API_KEY_ENV}")
    _, dna_client = import_alphagenome(); model = dna_client.create(api_key)
    args.outdir.mkdir(parents=True, exist_ok=True)
    for case in allowed: run_case(model, dna_client, config, case, args.outdir, args.force, args.contact_only, args.regulatory_only)


if __name__ == "__main__":
    main()
