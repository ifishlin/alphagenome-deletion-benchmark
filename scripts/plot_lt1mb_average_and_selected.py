#!/usr/bin/env python3
"""Plot average and pre-rule-selected AlphaGenome tracks for verified <1 Mb deletions."""
from __future__ import annotations

import argparse, csv, gc, json, os, re, sys
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_alphagenome_benchmark import (API_KEY_ENV, build_input, import_alphagenome,
    load_config, project_position, read_fai, selected_cases)

ROOT=Path(__file__).resolve().parents[1]
CONFIG=ROOT/"config/benchmark_alphagenome_cases.json"
OUTROOT=ROOT/"results/benchmark_lt1mb_verified_plots"
MODS=["RNA_SEQ","CAGE","PROCAP","ATAC","DNASE","CHIP_HISTONE","CHIP_TF"]
LABEL={"RNA_SEQ":"RNA-seq","CAGE":"CAGE","PROCAP":"PRO-cap","ATAC":"ATAC",
       "DNASE":"DNase","CHIP_HISTONE":"H3K27ac","CHIP_TF":"CTCF"}
KEYWORDS={
 "3":["brain","forebrain","oligodendro","neural"],
 "4":["eye","retina","brain","neural"],
 "5":["lung","pulmonary","fibroblast"],
 "6":["osteoblast","bone","mesench"],
 "7":["thymus","jurkat","t cell","blood"],
 "8":["ovary","granulosa","gonad","eyelid"],
}

def meta(data:Any,i:int)->str:
    if getattr(data,"metadata",None) is None:return f"track_index={i}"
    row=data.metadata.iloc[i]
    return " | ".join(f"{c}={row[c]}" for c in data.metadata.columns if str(row[c]) not in {"","nan","None"})

def eligible(data:Any,mod:str,strand:str)->list[int]:
    if data is None:return []
    out=[]
    for i in range(data.values.shape[-1]):
        t=meta(data,i).lower()
        if mod=="CHIP_HISTONE" and "h3k27ac" not in t:continue
        if mod=="CHIP_TF" and "ctcf" not in t:continue
        if mod in {"RNA_SEQ","CAGE","PROCAP"}:
            strands=re.findall(r"strand[^|=]*[= ]([+-])",t)
            if strands and strand not in strands:continue
        out.append(i)
    return out

def choose(data:Any,indices:list[int],case:dict,target:dict)->tuple[int|None,str]:
    best=None
    for i in indices:
        t=meta(data,i); low=t.lower(); score=0; reasons=[]
        for rank,term in enumerate(case["ontology_terms"]):
            if term.lower() in low:score+=200-rank*20;reasons.append(f"ontology={term}");break
        for rank,kw in enumerate(KEYWORDS[case["id"]]):
            if kw in low:score+=80-rank*10;reasons.append(f"keyword={kw}");break
        if target["strand"] in re.findall(r"strand[^|=]*[= ]([+-])",low):
            score+=25;reasons.append(f"strand={target['strand']}")
        candidate=(score,-i,i,",".join(reasons) or "first eligible track")
        if best is None or candidate>best:best=candidate
    return (None,"") if best is None else (best[2],best[3])

def one_d(data:Any,indices:list[int])->tuple[np.ndarray,int]|None:
    if data is None or not indices:return None
    y=np.asarray(data.values[...,indices],float)
    while y.ndim>2:y=np.nanmean(y,axis=-2)
    return np.nanmean(y,axis=-1),int(data.resolution)

def target_rel(spec:dict,target:dict)->int|None:
    tss=target["start"] if target["strand"]=="+" else target["end"]-1
    pos=project_position(spec,target["chrom"],tss)
    if pos is not None:return pos
    # A fusion deletion may remove the annotated reference TSS (STIL-TAL1).
    # Fall back to a retained gene-body edge so REF/ALT profiles remain
    # homologously anchored without pretending that the deleted TSS survives.
    for anchor in (target["start"],target["end"]-1,(target["start"]+target["end"])//2):
        pos=project_position(spec,target["chrom"],anchor)
        if pos is not None:return pos
    return None

def annotation_rel(spec:dict,target:dict)->dict[str,Any]:
    strand=target["strand"];tss=target["start"] if strand=="+" else target["end"]-1
    core=(tss-2000,tss+500) if strand=="+" else (tss-500,tss+2000)
    extended=(tss-5000,tss+2000) if strand=="+" else (tss-2000,tss+5000)
    def interval(span):
        a=project_position(spec,target["chrom"],span[0]);b=project_position(spec,target["chrom"],span[1]-1)
        return None if a is None or b is None else (min(a,b),max(a,b))
    return {"strand":strand,"tss":project_position(spec,target["chrom"],tss),
            "gene":interval((target["start"],target["end"])),"core":interval(core),"extended":interval(extended)}

def mark_1d(axis,ann:dict[str,Any],origin:int=0,show_label:bool=True)->None:
    conv=lambda x:(x-origin)/1000
    if ann["extended"]:axis.axvspan(conv(ann["extended"][0]),conv(ann["extended"][1]),color="#90cdf4",alpha=.14)
    if ann["core"]:axis.axvspan(conv(ann["core"][0]),conv(ann["core"][1]),color="#3182ce",alpha=.28)
    if ann["gene"]:
        lo,hi=ann["gene"];axis.axvspan(conv(lo),conv(hi),color="#38a169",alpha=.22)
        if show_label:
            arrow="→" if ann["strand"]=="+" else "←";axis.text(conv((lo+hi)//2),.9,f"({ann['strand']}) {arrow}",transform=axis.get_xaxis_transform(),ha="center",color="#276749",fontweight="bold")
    if ann["tss"] is not None:axis.axvline(conv(ann["tss"]),color="#1a202c",ls="--",lw=.9)

def plot_pair(case,target,mod,ref,alt,refspec,altspec,path,title_suffix):
    if ref is None or alt is None:return False
    yr,rr=ref; ya,ra=alt
    if rr!=ra:return False
    pr=target_rel(refspec,target);pa=target_rel(altspec,target)
    if pr is None or pa is None:return False
    xr=np.arange(len(yr))*rr;xa=np.arange(len(ya))*ra;half=100_000
    br=(xr>=pr-half)&(xr<=pr+half);ba=(xa>=pa-half)&(xa<=pa+half)
    n=min(br.sum(),ba.sum());dr=yr[br][:n];da=ya[ba][:n]
    fig,ax=plt.subplots(2,2,figsize=(15,7),constrained_layout=True)
    ax[0,0].plot(xr/1000,yr,lw=.7,color="#4a5568");mark_1d(ax[0,0],annotation_rel(refspec,target));ax[0,0].set_title(refspec["id"])
    ax[0,1].plot(xa/1000,ya,lw=.7,color="#c53030");mark_1d(ax[0,1],annotation_rel(altspec,target));ax[0,1].set_title(altspec["id"])
    rel=(np.arange(n)-n//2)*rr/1000
    ax[1,0].plot(rel,dr,label="REF",c="#4a5568",lw=.8);ax[1,0].plot(rel,da,label="ALT",c="#c53030",lw=.8);ax[1,0].axvline(0,ls="--",c="black",lw=.7);ax[1,0].legend();ax[1,0].set_title(f"{target['name']} ({target['strand']}) TSS ±100 kb")
    ax[1,1].plot(rel,da-dr,c="#805ad5",lw=.8);ax[1,1].axhline(0,c="black",lw=.6);ax[1,1].axvline(0,ls="--",c="black",lw=.7);ax[1,1].set_title("ALT − REF, target-aligned")
    for a in ax.ravel():a.grid(alpha=.15);a.set_xlabel("kb")
    fig.suptitle(f"Case {case['id']} {target['name']} — {LABEL[mod]} — {title_suffix}")
    fig.savefig(path,dpi=170);plt.close(fig);return True

def contact_signal(data,indices):
    if data is None or not indices:return None
    v=np.asarray(data.values[...,indices],float)
    return np.nanmean(v,axis=-1),int(data.resolution)

def plot_contact(case,target,ref,alt,refspec,altspec,path,title_suffix):
    if ref is None or alt is None:return False
    r,res=ref;a,_=alt
    fig,ax=plt.subplots(1,2,figsize=(12,5),constrained_layout=True)
    for z,m,spec,name in zip(ax,[r,a],[refspec,altspec],["REF","ALT"]):
        vmax=float(np.nanpercentile(m,99)) or 1;z.imshow(m,origin="lower",cmap="magma",vmin=0,vmax=vmax)
        ann=annotation_rel(spec,target);p=ann["tss"]
        if ann["core"]:
            lo,hi=ann["core"][0]/res,ann["core"][1]/res;z.axvspan(lo,hi,color="#3182ce",alpha=.18);z.axhspan(lo,hi,color="#3182ce",alpha=.18)
        if p is not None:z.axvline(p/res,c="white",ls="--",lw=.8);z.axhline(p/res,c="white",ls="--",lw=.8)
        z.set_title(name)
    arrow="→" if target["strand"]=="+" else "←";fig.suptitle(f"Case {case['id']} {target['name']} ({target['strand']}) {arrow} — contact maps — {title_suffix}")
    fig.savefig(path,dpi=170);plt.close(fig);return True

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--cases",nargs="+",default=["3","4","5","6","7","8"]);args=ap.parse_args()
    key=os.environ.get(API_KEY_ENV)
    if not key:raise SystemExit(f"Missing {API_KEY_ENV}")
    cfg=load_config(CONFIG);cases=selected_cases(cfg,args.cases)
    fasta=Path(cfg["reference_fasta"]);fai=read_fai(Path(str(fasta)+".fai"));_,dc=import_alphagenome();model=dc.create(key)
    for case in cases:
        specs={x["id"]:x for x in case["inputs"]};rs=specs[case["ref_input"]];als=specs[case["alt_input"]]
        seq={s["id"]:build_input(s,fasta,fai) for s in [rs,als]}; req=[getattr(dc.OutputType,m) for m in MODS]
        pred={}
        for s in [rs,als]:
            print(f"[{case['id']}] plot data {s['id']}",flush=True)
            pred[s["id"]]=model.predict_sequence(seq[s["id"]],requested_outputs=req,ontology_terms=case["ontology_terms"])
        contacts={}
        for s in [rs,als]:
            print(f"[{case['id']}] contact data {s['id']}",flush=True)
            contacts[s["id"]]=model.predict_sequence(seq[s["id"]],requested_outputs=[dc.OutputType.CONTACT_MAPS],ontology_terms=None).get(dc.OutputType.CONTACT_MAPS)
        out=OUTROOT/f"case_{case['id']}_{case['name']}";out.mkdir(parents=True,exist_ok=True);records=[]
        for target in case["targets"]:
            safe=target["name"]
            for mod,otype in zip(MODS,req):
                rd=pred[rs["id"]].get(otype);ad=pred[als["id"]].get(otype);inds=eligible(rd,mod,target["strand"]);idx,reason=choose(rd,inds,case,target)
                avgr=one_d(rd,inds);avga=one_d(ad,inds);selr=one_d(rd,[] if idx is None else [idx]);sela=one_d(ad,[] if idx is None else [idx])
                p1=plot_pair(case,target,mod,avgr,avga,rs,als,out/f"{safe}_{LABEL[mod]}_AVERAGE.png",f"average of {len(inds)} eligible tracks")
                p2=plot_pair(case,target,mod,selr,sela,rs,als,out/f"{safe}_{LABEL[mod]}_SELECTED.png","single selected track")
                records.append({"target":safe,"modality":LABEL[mod],"eligible_track_count":len(inds),"selected_index":"" if idx is None else idx,"selection_reason":reason,"selected_metadata":"" if idx is None else meta(rd,idx),"average_plot":p1,"selected_plot":p2})
            rd=contacts[rs["id"]];ad=contacts[als["id"]];inds=eligible(rd,"CONTACT_MAPS",target["strand"]);idx,reason=choose(rd,inds,case,target)
            p1=plot_contact(case,target,contact_signal(rd,inds),contact_signal(ad,inds),rs,als,out/f"{safe}_CONTACT_MAPS_AVERAGE.png",f"average of {len(inds)} tracks")
            p2=plot_contact(case,target,contact_signal(rd,[] if idx is None else [idx]),contact_signal(ad,[] if idx is None else [idx]),rs,als,out/f"{safe}_CONTACT_MAPS_SELECTED.png","single selected track")
            records.append({"target":safe,"modality":"CONTACT_MAPS","eligible_track_count":len(inds),"selected_index":"" if idx is None else idx,"selection_reason":reason,"selected_metadata":"" if idx is None else meta(rd,idx),"average_plot":p1,"selected_plot":p2})
        with (out/"track_selection.tsv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=records[0].keys(),delimiter="\t");w.writeheader();w.writerows(records)
        (out/"run_context.json").write_text(json.dumps({"case":case["name"],"coordinate_confidence":case["coordinate_confidence"],"ontology_terms":case["ontology_terms"],"ref":rs,"alt":als},indent=2)+"\n")
        del pred,contacts;gc.collect();print(out,flush=True)

if __name__=="__main__":main()
