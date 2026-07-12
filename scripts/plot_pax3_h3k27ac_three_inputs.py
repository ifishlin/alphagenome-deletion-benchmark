#!/usr/bin/env python3
"""Plot PAX3 H3K27ac for both reference breakpoints and the ALT junction."""

from pathlib import Path
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_alphagenome_benchmark import API_KEY_ENV, DEFAULT_CONFIG, build_input, import_alphagenome, load_config, read_fai

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/benchmark_mechanism_plots/case_2_EPHA4_PAX3_boundary_deletion/H3K27ac_left_right_alt.png"

def main():
    key = os.environ.get(API_KEY_ENV)
    if not key:
        raise SystemExit(f"Missing {API_KEY_ENV}")
    config = load_config(DEFAULT_CONFIG)
    case = config["cases"][1]
    fasta = Path(config["reference_fasta"])
    fai = read_fai(Path(str(fasta) + ".fai"))
    # The case config originally retained only REF-right; add a 1-Mb window
    # centered on the left deletion breakpoint for a symmetric comparison.
    specs = [
        {"id": "REF-left", "kind": "REF", "segments": [["chr2", 219889222, 220937798]]},
        next(x for x in case["inputs"] if x["id"] == "REF-right"),
        next(x for x in case["inputs"] if x["id"] == "ALT-junction"),
    ]
    _, dna_client = import_alphagenome()
    model = dna_client.create(key)
    signals = {}
    resolution = None
    for spec in specs:
        print(f"Predicting {spec['id']}", flush=True)
        output = model.predict_sequence(
            build_input(spec, fasta, fai),
            requested_outputs=[dna_client.OutputType.CHIP_HISTONE],
            ontology_terms=case["ontology_terms"],
        )
        data = output.chip_histone
        mask = data.metadata.astype(str).agg(" ".join, axis=1).str.contains("H3K27ac", case=False).to_numpy()
        signals[spec["id"]] = np.nanmean(np.asarray(data.values[..., mask], float), axis=-1)
        resolution = int(data.resolution)

    signals["ALT-junction − REF-left"] = signals["ALT-junction"] - signals["REF-left"]
    signals["ALT-junction − REF-right"] = signals["ALT-junction"] - signals["REF-right"]
    names = ["REF-left", "REF-right", "ALT-junction", "ALT-junction − REF-left", "ALT-junction − REF-right"]
    colors = ["#4a5568", "#2b6cb0", "#c53030", "#805ad5", "#dd6b20"]
    x = np.arange(len(signals["REF-left"])) * resolution
    center = 524288
    zoom = (x >= center - 100000) & (x <= center + 100000)
    # PAX3 genomic chr2:222,199,886-222,298,998; relative to REF-right/ALT right segment.
    pax3_start, pax3_end = 574561, 673673
    fig, axes = plt.subplots(5, 2, figsize=(16, 13), constrained_layout=True)
    for i, (name, color) in enumerate(zip(names, colors)):
        y = signals[name]
        axes[i, 0].plot(x / 1000, y, color=color, lw=.8)
        axes[i, 1].plot((x[zoom] - center) / 1000, y[zoom], color=color, lw=.9)
        for ax in axes[i]:
            ax.grid(alpha=.15)
        axes[i, 0].axvline(center / 1000, color="#dd6b20", ls=":", lw=1.2)
        axes[i, 1].axvline(0, color="#dd6b20", ls=":", lw=1.2)
        axes[i, 0].set_ylabel(name)
        if name in {"REF-right", "ALT-junction"}:
            axes[i, 0].axvspan(pax3_start / 1000, pax3_end / 1000, color="#38a169", alpha=.22)
            # PAX3 begins 50 kb to the right of the junction and extends beyond this zoom.
            axes[i, 1].axvspan((pax3_start-center)/1000, (pax3_end-center)/1000, color="#38a169", alpha=.22)
            axes[i, 1].text(75, .9, "PAX3", transform=axes[i, 1].get_xaxis_transform(), ha="center", color="#276749", fontweight="bold")
        elif name == "REF-left":
            axes[i, 1].text(.02, .88, "PAX3 not present in REF-left", transform=axes[i, 1].transAxes, color="#276749", fontweight="bold")
        axes[i, 1].set_xlim(-100, 100)
    axes[0, 0].set_title("Full 1-Mb input; green = PAX3; orange = breakpoint/junction")
    axes[0, 1].set_title("Breakpoint / ALT junction ±100 kb")
    axes[-1, 0].set_xlabel("Sequence-relative position (kb)")
    axes[-1, 1].set_xlabel("Position relative to breakpoint/junction (kb)")
    fig.suptitle("chr2 EPHA4–PAX3 boundary deletion — H3K27ac: both reference breakpoints and ALT junction")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=200)
    plt.close(fig)
    print(OUT)

if __name__ == "__main__":
    main()
