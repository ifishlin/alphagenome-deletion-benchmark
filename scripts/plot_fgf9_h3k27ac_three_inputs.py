#!/usr/bin/env python3
"""Plot FGF9 H3K27ac for REF-left, REF-right, and ALT-junction."""

from pathlib import Path
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_alphagenome_benchmark import API_KEY_ENV, DEFAULT_CONFIG, build_input, import_alphagenome, load_config, read_fai

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/benchmark_mechanism_plots/case_1_chr13_FGF9_deletion/H3K27ac_left_right_alt.png"

def main():
    key = os.environ.get(API_KEY_ENV)
    if not key: raise SystemExit(f"Missing {API_KEY_ENV}")
    config = load_config(DEFAULT_CONFIG); case = config["cases"][0]
    fasta = Path(config["reference_fasta"]); fai = read_fai(Path(str(fasta)+".fai"))
    _, dna_client = import_alphagenome(); model = dna_client.create(key)
    signals = {}; resolution = None
    for spec in case["inputs"]:
        print(f"Predicting {spec['id']}", flush=True)
        output = model.predict_sequence(build_input(spec, fasta, fai), requested_outputs=[dna_client.OutputType.CHIP_HISTONE], ontology_terms=case["ontology_terms"])
        data = output.chip_histone
        mask = data.metadata.astype(str).agg(" ".join, axis=1).str.contains("H3K27ac", case=False).to_numpy()
        signals[spec["id"]] = np.nanmean(np.asarray(data.values[..., mask], float), axis=-1)
        resolution = int(data.resolution)
    signals["ALT-junction − REF-left"] = signals["ALT-junction"] - signals["REF-left"]
    signals["ALT-junction − REF-right"] = signals["ALT-junction"] - signals["REF-right"]
    names = ["REF-left", "REF-right", "ALT-junction", "ALT-junction − REF-left", "ALT-junction − REF-right"]
    colors = ["#4a5568", "#2b6cb0", "#c53030", "#805ad5", "#dd6b20"]
    x = np.arange(len(signals["REF-left"])) * resolution
    center = 524288; zoom = (x >= center-100000) & (x <= center+100000)
    fgf9_start, fgf9_end = 473361, 506787
    fig, axes = plt.subplots(5, 2, figsize=(16, 13), constrained_layout=True)
    for i,(name,color) in enumerate(zip(names,colors)):
        y=signals[name]
        axes[i,0].plot(x/1000,y,color=color,lw=.8); axes[i,1].plot((x[zoom]-center)/1000,y[zoom],color=color,lw=.9)
        for ax in axes[i]: ax.grid(alpha=.15)
        axes[i,0].axvline(center/1000,color="#dd6b20",ls=":",lw=1.2)
        axes[i,1].axvline(0,color="#dd6b20",ls=":",lw=1.2)
        axes[i,0].set_ylabel(name)
        if name in {"REF-left","ALT-junction"}:
            axes[i,0].axvspan(fgf9_start/1000,fgf9_end/1000,color="#38a169",alpha=.22)
            axes[i,1].axvspan((fgf9_start-center)/1000,(fgf9_end-center)/1000,color="#38a169",alpha=.22)
            axes[i,1].text((fgf9_start+fgf9_end-2*center)/2000,.9,"FGF9",transform=axes[i,1].get_xaxis_transform(),ha="center",color="#276749",fontweight="bold")
        elif name=="REF-right":
            axes[i,1].text(.02,.88,"FGF9 not present in REF-right",transform=axes[i,1].transAxes,color="#276749",fontweight="bold")
    axes[0,0].set_title("Full 1-Mb input; green = FGF9; orange = breakpoint/junction")
    axes[0,1].set_title("Breakpoint / ALT junction ±100 kb")
    axes[-1,0].set_xlabel("Sequence-relative position (kb)"); axes[-1,1].set_xlabel("Position relative to breakpoint/junction (kb)")
    fig.suptitle("chr13 deletion — H3K27ac: both reference breakpoints and ALT junction")
    fig.savefig(OUT,dpi=200); plt.close(fig); print(OUT)

if __name__ == "__main__": main()
