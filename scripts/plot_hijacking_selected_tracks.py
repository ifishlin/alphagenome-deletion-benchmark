#!/usr/bin/env python3
"""Select and plot one most relevant AlphaGenome track per modality for EH01-EH05."""
from pathlib import Path
from types import SimpleNamespace
import argparse, csv, json, os, re, sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import plot_new_hijacking_cases_complete as base
from run_alphagenome_benchmark import API_KEY_ENV, build_input, import_alphagenome, read_fai

ROOT=Path(__file__).resolve().parents[1]; INPUT=ROOT/"config/enhancer_hijacking_gt1mb_inputs.tsv"; OUTROOT=ROOT/"results/enhancer_hijacking_selected_tracks"
DETAIL={
 "EH01":{"gene_span":(21671072,21704498),"strand":"+","ontology":["UBERON:0001134"],"keywords":["skeletal muscle","muscle"],"proxy":"skeletal muscle proxy"},
 "EH02":{"gene_span":(222199886,222298998),"strand":"-","ontology":["UBERON:0001134"],"keywords":["skeletal muscle","muscle"],"proxy":"skeletal muscle proxy for embryonic limb"},
 "EH03":{"gene_span":(127735434,127742951),"strand":"+","ontology":["CL:0011012","UBERON:0000955"],"keywords":["neural crest","brain","neural","neuron"],"proxy":"neural crest preferred; brain fallback"},
 "EH04":{"gene_span":(157007071,157010651),"strand":"-","ontology":["CL:0001059","UBERON:0000178"],"keywords":["common myeloid progenitor","myeloid","blood"],"proxy":"common myeloid progenitor preferred; blood fallback"},
 "EH05":{"gene_span":(33858574,33891160),"strand":"-","ontology":["EFO:0002796","UBERON:0002370","CL:0000895"],"keywords":["jurkat","thymus","t cell","cd4"],"proxy":"Jurkat preferred; thymus/T-cell fallback"},
}
base.DETAIL=DETAIL

def row_text(metadata,i):
    return " | ".join(f"{c}={metadata.iloc[i][c]}" for c in metadata.columns if str(metadata.iloc[i][c]) not in {"","nan","None"})

def choose(data,case_id,modality):
    if data is None:return None
    d=DETAIL[case_id]; best=None
    for i in range(data.values.shape[-1]):
        text=row_text(data.metadata,i).lower()
        if modality=="CHIP_HISTONE" and "h3k27ac" not in text:continue
        if modality=="CHIP_TF" and "ctcf" not in text:continue
        score=0; reasons=[]
        for rank,term in enumerate(d["ontology"]):
            if term.lower() in text: score+=200-rank*30; reasons.append(f"ontology={term}"); break
        for rank,kw in enumerate(d["keywords"]):
            if kw in text: score+=80-rank*10; reasons.append(f"keyword={kw}"); break
        if modality in {"CAGE","PROCAP","RNA_SEQ"}:
            strand=d["strand"]
            if re.search(rf"strand[^|=]*[= ]{re.escape(strand)}(?:\s|\||$)",text):score+=25;reasons.append(f"target_strand={strand}")
        if "replicate=1" in text or "replicate 1" in text:score+=3
        candidate=(score,-i,i,reasons,row_text(data.metadata,i))
        if best is None or candidate>best:best=candidate
    return None if best is None else {"index":best[2],"score":best[0],"reasons":",".join(best[3]) or "first available matching modality","metadata":best[4]}

def signal(data,selection):
    if selection is None:return None
    y=np.asarray(data.values[...,selection["index"]],float)
    while y.ndim>1:y=np.nanmean(y,axis=-1)
    return y,int(data.resolution),1

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--case",action="append",dest="cases",help="Only run a case ID, e.g. EH01")
    args=parser.parse_args()
    key=os.environ.get(API_KEY_ENV)
    if not key:raise SystemExit(f"Missing {API_KEY_ENV}")
    rows=list(csv.DictReader(INPUT.open(),delimiter="\t"))
    if args.cases:rows=[r for r in rows if r["case_id"] in set(args.cases)]
    fai=read_fai(Path(str(base.FASTA)+".fai"));_,dc=import_alphagenome();model=dc.create(key)
    for row in rows:
        cid=row["case_id"];specs=[base.spec(row,x) for x in ["REF-left","REF-right","ALT-junction"]];seq={s["id"]:build_input(s,base.FASTA,fai) for s in specs};outdir=OUTROOT/f"{cid}_{row['case_name']}";outdir.mkdir(parents=True,exist_ok=True);terms=DETAIL[cid]["ontology"]
        req=[getattr(dc.OutputType,m) for m in base.MODS];pred={}
        for s in specs:
            print(cid,"selected-track regulatory/expression",s["id"],flush=True);pred[s["id"]]=model.predict_sequence(seq[s["id"]],requested_outputs=req,ontology_terms=terms)
        records=[]
        for mod,otype in zip(base.MODS,req):
            datasets={s["id"]:pred[s["id"]].get(otype) for s in specs};selection=choose(datasets["REF-left"],cid,mod)
            signals={s["id"]:signal(datasets[s["id"]],selection) if datasets[s["id"]] is not None else None for s in specs}
            ok=base.plot_1d(row,specs,signals,mod,outdir)
            records.append({"modality":base.LABEL[mod],"status":"plotted" if ok else "unavailable","track_index":"" if selection is None else selection["index"],"score":"" if selection is None else selection["score"],"selection_reason":"" if selection is None else selection["reasons"],"track_metadata":"" if selection is None else selection["metadata"]})
        contact_raw={}
        for s in specs:
            print(cid,"selected-track contact",s["id"],flush=True);o=model.predict_sequence(seq[s["id"]],requested_outputs=[dc.OutputType.CONTACT_MAPS],ontology_terms=None);contact_raw[s["id"]]=o.get(dc.OutputType.CONTACT_MAPS)
        cs=choose(contact_raw["REF-left"],cid,"CONTACT_MAPS");contact={}
        for s in specs:
            d=contact_raw[s["id"]]
            contact[s["id"]]=None if d is None or cs is None else SimpleNamespace(values=np.asarray(d.values[...,cs["index"]],float)[...,None],resolution=d.resolution)
        ok=base.plot_contacts(row,specs,contact,outdir)
        records.append({"modality":"CONTACT_MAPS","status":"plotted" if ok else "unavailable","track_index":"" if cs is None else cs["index"],"score":"" if cs is None else cs["score"],"selection_reason":"" if cs is None else cs["reasons"],"track_metadata":"" if cs is None else cs["metadata"]})
        with (outdir/"track_selection.tsv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=records[0].keys(),delimiter="\t");w.writeheader();w.writerows(records)
        (outdir/"selection_context.json").write_text(json.dumps({"case_id":cid,"target_gene":row["target_gene"],"proxy":DETAIL[cid]["proxy"],"ontology_priority":terms,"coordinate_confidence":row["coordinate_confidence"],"source":row["primary_source_url"]},indent=2)+"\n")
        print(outdir,flush=True)

if __name__=="__main__":main()
