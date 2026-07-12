#!/usr/bin/env python3
"""Complete three-input mechanism plots for enhancer-hijacking cases 1 and 2."""
from pathlib import Path
import os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_alphagenome_benchmark import API_KEY_ENV, DEFAULT_CONFIG, build_input, import_alphagenome, load_config, project_position, read_fai

ROOT = Path(__file__).resolve().parents[1]
OUTROOT = ROOT / "results/benchmark_mechanism_plots"
MODALITIES = ["ATAC", "DNASE", "CHIP_HISTONE", "CHIP_TF", "CAGE", "PROCAP", "RNA_SEQ"]
LABELS = {"ATAC":"ATAC", "DNASE":"DNase", "CHIP_HISTONE":"H3K27ac", "CHIP_TF":"CTCF", "CAGE":"CAGE", "PROCAP":"PRO-cap", "RNA_SEQ":"RNA-seq"}

def specs_for(case):
    existing = {x["id"]: x for x in case["inputs"]}
    if case["id"] == "1":
        return [existing["REF-left"], existing["REF-right"], existing["ALT-junction"]]
    return [
        {"id":"REF-left", "kind":"REF", "segments":[["chr2",219889222,220937798]]},
        existing["REF-right"], existing["ALT-junction"],
    ]

def selected(data, modality):
    if data is None: return None
    idx = []
    for i in range(data.values.shape[-1]):
        text = " ".join(str(x) for x in data.metadata.iloc[i].fillna("").tolist()).lower()
        if modality == "CHIP_HISTONE" and "h3k27ac" not in text: continue
        if modality == "CHIP_TF" and "ctcf" not in text: continue
        idx.append(i)
    if not idx: return None
    y = np.nanmean(np.asarray(data.values[..., idx], float), axis=-1)
    while y.ndim > 1: y = np.nanmean(y, axis=-1)
    return y, int(data.resolution), len(idx)

def target_span(case, spec):
    t = case["targets"][0]
    a = project_position(spec, t["chrom"], t["start"])
    b = project_position(spec, t["chrom"], t["end"] - 1)
    if a is None or b is None: return None
    return min(a,b), max(a,b)

def plot_1d(case, specs, signals, modality, outdir):
    if any(signals.get(s["id"]) is None for s in specs): return False
    raw = {s["id"]: signals[s["id"]][0] for s in specs}
    res = signals[specs[0]["id"]][1]
    if len({v.shape for v in raw.values()}) != 1: return False
    raw["ALT-junction − REF-left"] = raw["ALT-junction"] - raw["REF-left"]
    raw["ALT-junction − REF-right"] = raw["ALT-junction"] - raw["REF-right"]
    names = ["REF-left","REF-right","ALT-junction","ALT-junction − REF-left","ALT-junction − REF-right"]
    colors = ["#4a5568","#2b6cb0","#c53030","#805ad5","#dd6b20"]
    x = np.arange(len(raw["REF-left"])) * res; center = 524288
    zoom = (x >= center-100000) & (x <= center+100000)
    gene = case["targets"][0]["name"]
    fig, ax = plt.subplots(5,2,figsize=(16,13),constrained_layout=True)
    by_id = {s["id"]:s for s in specs}
    for i,(name,color) in enumerate(zip(names,colors)):
        y=raw[name]; ax[i,0].plot(x/1000,y,color=color,lw=.8); ax[i,1].plot((x[zoom]-center)/1000,y[zoom],color=color,lw=.9)
        for a in ax[i]: a.grid(alpha=.15)
        ax[i,0].axvline(center/1000,color="#dd6b20",ls=":",lw=1.1); ax[i,1].axvline(0,color="#dd6b20",ls=":",lw=1.1); ax[i,0].set_ylabel(name)
        source = name if name in by_id else "ALT-junction"
        span = target_span(case, by_id[source])
        if span:
            lo,hi=span; ax[i,0].axvspan(lo/1000,hi/1000,color="#38a169",alpha=.22)
            ax[i,1].axvspan((lo-center)/1000,(hi-center)/1000,color="#38a169",alpha=.22)
            if i < 3: ax[i,1].text(np.clip(((lo+hi)/2-center)/1000,-85,85),.9,gene,transform=ax[i,1].get_xaxis_transform(),ha="center",color="#276749",fontweight="bold")
        elif i < 3:
            ax[i,1].text(.02,.88,f"{gene} not present in {source}",transform=ax[i,1].transAxes,color="#276749",fontweight="bold")
        ax[i,1].set_xlim(-100,100)
    ax[0,0].set_title(f"Full 1-Mb input; green = {gene}; orange = breakpoint/junction"); ax[0,1].set_title("Breakpoint / ALT junction ±100 kb")
    ax[-1,0].set_xlabel("Sequence-relative position (kb)"); ax[-1,1].set_xlabel("Position relative to breakpoint/junction (kb)")
    fig.suptitle(f"Case {case['id']} {case['name']} — {LABELS[modality]}")
    fig.savefig(outdir/f"{LABELS[modality].replace(' ','_')}_left_right_alt.png",dpi=180); plt.close(fig); return True

def plot_contacts(case, specs, outputs, outdir):
    mats={}; res=None
    for s in specs:
        d=outputs[s["id"]]
        if d is None: return False
        m=np.nanmean(np.asarray(d.values,float),axis=-1)
        if m.ndim != 2: return False
        mats[s["id"]]=m; res=int(d.resolution)
    mats["ALT-junction − REF-left"]=mats["ALT-junction"]-mats["REF-left"]
    mats["ALT-junction − REF-right"]=mats["ALT-junction"]-mats["REF-right"]
    names=["REF-left","REF-right","ALT-junction","ALT-junction − REF-left","ALT-junction − REF-right"]
    fig,axes=plt.subplots(2,3,figsize=(16,10),constrained_layout=True); axes=axes.ravel(); extent=(0,mats["REF-left"].shape[0]*res/1000)*2
    for a,name in zip(axes,names):
        m=mats[name]; diff="−" in name
        vmax=float(np.nanpercentile(np.abs(m) if diff else m,99)) or 1
        a.imshow(m,origin="lower",extent=extent,cmap="coolwarm" if diff else "magma",vmin=-vmax if diff else 0,vmax=vmax)
        a.axvline(524.288,color="#dd6b20",ls=":",lw=.8); a.axhline(524.288,color="#dd6b20",ls=":",lw=.8); a.set_title(name); a.set_xlabel("Sequence position (kb)")
    axes[-1].axis("off"); axes[0].set_ylabel("Sequence position (kb)")
    fig.suptitle(f"Case {case['id']} {case['name']} — contact maps; orange = breakpoint/junction")
    fig.savefig(outdir/"CONTACT_MAPS_left_right_alt.png",dpi=180); plt.close(fig); return True

def main():
    key=os.environ.get(API_KEY_ENV)
    if not key: raise SystemExit(f"Missing {API_KEY_ENV}")
    cfg=load_config(DEFAULT_CONFIG); fasta=Path(cfg["reference_fasta"]); fai=read_fai(Path(str(fasta)+".fai"))
    _,dc=import_alphagenome(); model=dc.create(key)
    for case in cfg["cases"][:2]:
        specs=specs_for(case); seq={s["id"]:build_input(s,fasta,fai) for s in specs}; outdir=OUTROOT/f"case_{case['id']}_{case['name']}"; outdir.mkdir(parents=True,exist_ok=True)
        req=[getattr(dc.OutputType,m) for m in MODALITIES]; predictions={}
        for s in specs:
            print(f"case {case['id']} regulatory/expression {s['id']}",flush=True)
            predictions[s["id"]]=model.predict_sequence(seq[s["id"]],requested_outputs=req,ontology_terms=case["ontology_terms"])
        status=[]
        for modality,otype in zip(MODALITIES,req):
            sig={s["id"]:selected(predictions[s["id"]].get(otype),modality) for s in specs}
            ok=plot_1d(case,specs,sig,modality,outdir); status.append(f"{LABELS[modality]}\t{'plotted' if ok else 'unavailable'}")
        contacts={}
        for s in specs:
            print(f"case {case['id']} contact {s['id']}",flush=True)
            o=model.predict_sequence(seq[s["id"]],requested_outputs=[dc.OutputType.CONTACT_MAPS],ontology_terms=None)
            contacts[s["id"]]=o.get(dc.OutputType.CONTACT_MAPS)
        status.append(f"CONTACT_MAPS\t{'plotted' if plot_contacts(case,specs,contacts,outdir) else 'unavailable'}")
        (outdir/"hijacking_modalities_status.tsv").write_text("modality\tstatus\n"+"\n".join(status)+"\n")
        print(outdir,flush=True)

if __name__=="__main__": main()
