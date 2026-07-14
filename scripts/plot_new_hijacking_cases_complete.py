#!/usr/bin/env python3
"""Run and plot complete three-input AlphaGenome analyses for EH03-EH05."""
from pathlib import Path
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_alphagenome_benchmark import API_KEY_ENV, build_input, import_alphagenome, read_fai

ROOT=Path(__file__).resolve().parents[1]
INPUT=ROOT/"config/enhancer_hijacking_gt1mb_inputs.tsv"
FASTA=Path("/Volumes/Fish/QC_gender/resources/reference/hg38.fa")
OUTROOT=ROOT/"results/enhancer_hijacking_gt1mb_plots"
MODS=["ATAC","DNASE","CHIP_HISTONE","CHIP_TF","CAGE","PROCAP","RNA_SEQ"]
LABEL={"ATAC":"ATAC","DNASE":"DNase","CHIP_HISTONE":"H3K27ac","CHIP_TF":"CTCF","CAGE":"CAGE","PROCAP":"PRO-cap","RNA_SEQ":"RNA-seq"}
DETAIL={
 "EH03":{"gene_span":(127735434,127742951),"ontology":["CL:0011012","UBERON:0000955"],"proxy":"neural crest cell + brain proxy for SK-N-MC"},
 "EH04":{"gene_span":(157007071,157010651),"ontology":["CL:0001059","UBERON:0000178"],"proxy":"common myeloid progenitor + blood proxy for AML"},
 "EH05":{"gene_span":(33858574,33891160),"ontology":["EFO:0002796","UBERON:0002370","CL:0000895"],"proxy":"Jurkat + thymus + naive CD4 T-cell proxy for T-ALL"},
}

def spec(row, which):
    chrom=row["chrom"]
    if which=="REF-left": seg=[[chrom,int(row["ref_left_start"]),int(row["ref_left_end"])]]
    elif which=="REF-right": seg=[[chrom,int(row["ref_right_start"]),int(row["ref_right_end"])]]
    else: seg=[[chrom,int(row["alt_left_start"]),int(row["alt_left_end"])],[chrom,int(row["alt_right_start"]),int(row["alt_right_end"])]]
    return {"id":which,"kind":"ALT" if which=="ALT-junction" else "REF","segments":seg}

def project(spec, chrom, pos):
    offset=0
    for c,a,b in spec["segments"]:
        if c==chrom and a<=pos<b: return offset+pos-a
        offset+=b-a
    return None

def target_span(row,s):
    lo,hi=DETAIL[row["case_id"]]["gene_span"]; a=project(s,row["chrom"],lo); b=project(s,row["chrom"],hi-1)
    return None if a is None or b is None else (min(a,b),max(a,b))

def regulatory_spans(row, s):
    """Project strand-aware TSS/promoter annotations into an input sequence."""
    detail=DETAIL[row["case_id"]];lo,hi=detail["gene_span"];strand=detail.get("strand","+")
    tss=lo if strand=="+" else hi-1
    core=(tss-2000,tss+500) if strand=="+" else (tss-500,tss+2000)
    extended=(tss-5000,tss+2000) if strand=="+" else (tss-2000,tss+5000)
    def projected(interval):
        a=project(s,row["chrom"],interval[0]);b=project(s,row["chrom"],interval[1]-1)
        return None if a is None or b is None else (min(a,b),max(a,b))
    return {"strand":strand,"tss":project(s,row["chrom"],tss),"core":projected(core),"extended":projected(extended)}

def selected(data,mod):
    if data is None:return None
    idx=[]
    for i in range(data.values.shape[-1]):
        text=" ".join(str(x) for x in data.metadata.iloc[i].fillna("").tolist()).lower()
        if mod=="CHIP_HISTONE" and "h3k27ac" not in text:continue
        if mod=="CHIP_TF" and "ctcf" not in text:continue
        idx.append(i)
    if not idx:return None
    y=np.nanmean(np.asarray(data.values[...,idx],float),axis=-1)
    while y.ndim>1:y=np.nanmean(y,axis=-1)
    return y,int(data.resolution),len(idx)

def plot_1d(row,specs,signals,mod,outdir):
    if any(signals.get(s["id"]) is None for s in specs):return False
    y={s["id"]:signals[s["id"]][0] for s in specs}; res=signals["REF-left"][1]
    if len({v.shape for v in y.values()})!=1:return False
    y["ALT-junction - REF-left"]=y["ALT-junction"]-y["REF-left"]; y["ALT-junction - REF-right"]=y["ALT-junction"]-y["REF-right"]
    names=["REF-left","REF-right","ALT-junction","ALT-junction - REF-left","ALT-junction - REF-right"]
    colors=["#4a5568","#2b6cb0","#c53030","#805ad5","#dd6b20"]; byid={s["id"]:s for s in specs}
    x=np.arange(len(y["REF-left"]))*res; center=524288; gene=row["target_gene"]
    alt_spec=next(s for s in specs if s["id"]=="ALT-junction")
    alt_span=target_span(row,alt_spec)
    zoom_half=100000
    if alt_span:
        zoom_half=max(zoom_half,max(abs(alt_span[0]-center),abs(alt_span[1]-center))+20000)
    zoom=(x>=center-zoom_half)&(x<=center+zoom_half); zoom_kb=zoom_half/1000
    fig,ax=plt.subplots(5,2,figsize=(16,13),constrained_layout=True)
    for i,(name,color) in enumerate(zip(names,colors)):
        ax[i,0].plot(x/1000,y[name],color=color,lw=.8); ax[i,1].plot((x[zoom]-center)/1000,y[name][zoom],color=color,lw=.9)
        for a in ax[i]:a.grid(alpha=.15)
        ax[i,0].axvline(center/1000,color="#dd6b20",ls=":",lw=1.1);ax[i,1].axvline(0,color="#dd6b20",ls=":",lw=1.1);ax[i,0].set_ylabel(name)
        source=name if name in byid else "ALT-junction"; span=target_span(row,byid[source])
        ann=regulatory_spans(row,byid[source])
        if ann["extended"]:
            elo,ehi=ann["extended"];ax[i,0].axvspan(elo/1000,ehi/1000,color="#90cdf4",alpha=.14);ax[i,1].axvspan((elo-center)/1000,(ehi-center)/1000,color="#90cdf4",alpha=.14)
        if ann["core"]:
            plo,phi=ann["core"];ax[i,0].axvspan(plo/1000,phi/1000,color="#3182ce",alpha=.28);ax[i,1].axvspan((plo-center)/1000,(phi-center)/1000,color="#3182ce",alpha=.28)
        if ann["tss"] is not None:
            tp=ann["tss"];ax[i,0].axvline(tp/1000,color="#1a202c",ls="--",lw=.9);ax[i,1].axvline((tp-center)/1000,color="#1a202c",ls="--",lw=.9)
        if span:
            lo,hi=span;ax[i,0].axvspan(lo/1000,hi/1000,color="#38a169",alpha=.25);ax[i,1].axvspan((lo-center)/1000,(hi-center)/1000,color="#38a169",alpha=.25)
            if i<3:
                arrow="→" if ann["strand"]=="+" else "←"
                ax[i,1].text(np.clip(((lo+hi)/2-center)/1000,-zoom_kb+15,zoom_kb-15),.9,f"{gene} ({ann['strand']}) {arrow}",transform=ax[i,1].get_xaxis_transform(),ha="center",color="#276749",fontweight="bold")
        elif i<3:ax[i,1].text(.02,.88,f"{gene} not present in {source}",transform=ax[i,1].transAxes,color="#276749",fontweight="bold")
        ax[i,1].set_xlim(-zoom_kb,zoom_kb)
    ax[0,0].set_title(f"Full 1-Mb input; green=gene, blue=promoter, black=TSS, orange=junction");ax[0,1].set_title(f"Breakpoint / ALT junction +/-{zoom_kb:.0f} kb")
    ax[-1,0].set_xlabel("Sequence-relative position (kb)");ax[-1,1].set_xlabel("Position relative to breakpoint/junction (kb)")
    fig.suptitle(f"{row['case_id']} {row['case_name']} - {LABEL[mod]} | {DETAIL[row['case_id']]['proxy']}")
    fig.savefig(outdir/f"{LABEL[mod].replace(' ','_')}_left_right_alt.png",dpi=180);plt.close(fig);return True

def plot_contacts(row,specs,data,outdir):
    mats={};res=None
    for s in specs:
        d=data.get(s["id"])
        if d is None:return False
        m=np.nanmean(np.asarray(d.values,float),axis=-1)
        if m.ndim!=2:return False
        mats[s["id"]]=m;res=int(d.resolution)
    mats["ALT-junction - REF-left"]=mats["ALT-junction"]-mats["REF-left"];mats["ALT-junction - REF-right"]=mats["ALT-junction"]-mats["REF-right"]
    names=["REF-left","REF-right","ALT-junction","ALT-junction - REF-left","ALT-junction - REF-right"]
    fig,axes=plt.subplots(2,3,figsize=(16,10),constrained_layout=True);axes=axes.ravel();end=mats["REF-left"].shape[0]*res/1000;byid={s["id"]:s for s in specs}
    for a,name in zip(axes,names):
        m=mats[name];diff=" - " in name;v=float(np.nanpercentile(np.abs(m) if diff else m,99)) or 1
        a.imshow(m,origin="lower",extent=(0,end,0,end),cmap="coolwarm" if diff else "magma",vmin=-v if diff else 0,vmax=v)
        a.axvline(524.288,color="#dd6b20",ls=":",lw=.8);a.axhline(524.288,color="#dd6b20",ls=":",lw=.8);a.set_title(name);a.set_xlabel("Sequence position (kb)")
        source=name if name in byid else "ALT-junction";spec=byid[source];span=target_span(row,spec);ann=regulatory_spans(row,spec)
        if ann["core"]:
            lo,hi=ann["core"];lo/=1000;hi/=1000
            a.axvspan(lo,hi,color="#3182ce",alpha=.18);a.axhspan(lo,hi,color="#3182ce",alpha=.18)
        if ann["tss"] is not None:
            t=ann["tss"]/1000;a.axvline(t,color="white",ls="--",lw=1);a.axhline(t,color="white",ls="--",lw=1)
        if span:
            mid=sum(span)/2000;arrow="→" if ann["strand"]=="+" else "←";a.text(mid,end*.98,f"{row['target_gene']} ({ann['strand']}) {arrow}",color="#68d391",ha="center",va="top",fontweight="bold")
    axes[-1].axis("off");axes[0].set_ylabel("Sequence position (kb)");fig.suptitle(f"{row['case_id']} {row['case_name']} - contact maps; blue=promoter, white dashed=TSS, orange=junction")
    fig.savefig(outdir/"CONTACT_MAPS_left_right_alt.png",dpi=180);plt.close(fig);return True

def main():
    key=os.environ.get(API_KEY_ENV)
    if not key:raise SystemExit(f"Missing {API_KEY_ENV}")
    rows=[r for r in csv.DictReader(INPUT.open(),delimiter="\t") if r["case_id"] in DETAIL];fai=read_fai(Path(str(FASTA)+".fai"));_,dc=import_alphagenome();model=dc.create(key)
    for row in rows:
        specs=[spec(row,x) for x in ["REF-left","REF-right","ALT-junction"]];seq={s["id"]:build_input(s,FASTA,fai) for s in specs};outdir=OUTROOT/f"{row['case_id']}_{row['case_name']}";outdir.mkdir(parents=True,exist_ok=True);terms=DETAIL[row["case_id"]]["ontology"]
        req=[getattr(dc.OutputType,m) for m in MODS];pred={}
        for s in specs:
            print(row["case_id"],"regulatory/expression",s["id"],flush=True);pred[s["id"]]=model.predict_sequence(seq[s["id"]],requested_outputs=req,ontology_terms=terms)
        status=[]
        for mod,otype in zip(MODS,req):
            sig={s["id"]:selected(pred[s["id"]].get(otype),mod) for s in specs};status.append((LABEL[mod],"plotted" if plot_1d(row,specs,sig,mod,outdir) else "unavailable"))
        contacts={}
        for s in specs:
            print(row["case_id"],"contact",s["id"],flush=True);o=model.predict_sequence(seq[s["id"]],requested_outputs=[dc.OutputType.CONTACT_MAPS],ontology_terms=None);contacts[s["id"]]=o.get(dc.OutputType.CONTACT_MAPS)
        status.append(("CONTACT_MAPS","plotted" if plot_contacts(row,specs,contacts,outdir) else "unavailable"))
        with (outdir/"analysis_status.tsv").open("w") as f:
            f.write("field\tvalue\n");f.write(f"case\t{row['case_name']}\nproxy\t{DETAIL[row['case_id']]['proxy']}\nontology_terms\t{','.join(terms)}\ncoordinate_confidence\t{row['coordinate_confidence']}\nsource\t{row['primary_source_url']}\n");[f.write(f"modality_{a}\t{b}\n") for a,b in status]
        print(outdir,flush=True)

if __name__=="__main__":main()
