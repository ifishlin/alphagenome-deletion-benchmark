#!/usr/bin/env python3
"""Convert the illustrated benchmark Markdown to print-ready local HTML."""
from __future__ import annotations
import argparse, html, re
from pathlib import Path

def inline(s):
    s=html.escape(s,quote=False)
    s=re.sub(r"`([^`]+)`",r"<code>\1</code>",s)
    s=re.sub(r"\*\*([^*]+)\*\*",r"<strong>\1</strong>",s)
    s=re.sub(r"!\[([^]]*)\]\(([^)]+)\)",r'<figure><img src="\2"><figcaption>\1</figcaption></figure>',s)
    return re.sub(r"\[([^]]+)\]\(([^)]+)\)",r'<a href="\2">\1</a>',s)

def convert(src):
    lines=src.splitlines(); out=[]; para=[]; bullets=[]; i=0
    def fp():
        if para: out.append("<p>"+inline(" ".join(x.strip() for x in para))+"</p>");para.clear()
    def fb():
        if bullets: out.append("<ul>"+"".join(f"<li>{inline(x)}</li>" for x in bullets)+"</ul>");bullets.clear()
    while i<len(lines):
        line=lines[i]
        if line.startswith("|") and i+1<len(lines) and re.match(r"^\|[ :\-|]+\|$",lines[i+1]):
            fp();fb(); heads=[x.strip() for x in line.strip("|").split("|")];i+=2;rows=[]
            while i<len(lines) and lines[i].startswith("|"): rows.append([x.strip() for x in lines[i].strip("|").split("|")]);i+=1
            out.append("<table><thead><tr>"+"".join(f"<th>{inline(x)}</th>" for x in heads)+"</tr></thead><tbody>")
            out += ["<tr>"+"".join(f"<td>{inline(x)}</td>" for x in row)+"</tr>" for row in rows];out.append("</tbody></table>");continue
        if not line.strip(): fp();fb();i+=1;continue
        if line.strip()=="---": fp();fb();out.append("<hr>");i+=1;continue
        m=re.match(r"^(#{1,6})\s+(.*)$",line)
        if m:
            fp();fb();n=len(m.group(1));cls=' class="case"' if n==2 and re.match(r"\d+\.",m.group(2)) else "";out.append(f"<h{n}{cls}>{inline(m.group(2))}</h{n}>");i+=1;continue
        if line.startswith("- "): fp();bullets.append(line[2:].strip());i+=1;continue
        if line.lstrip().startswith("<img "): fp();fb();out.append('<div class="pair">'+line.strip()+"</div>");i+=1;continue
        if re.match(r"^!\[[^]]*\]\([^)]+\)$",line.strip()): fp();fb();out.append(inline(line.strip()));i+=1;continue
        para.append(line);i+=1
    fp();fb();return "\n".join(out)

CSS='''
@page { size:A4 portrait; margin:13mm 12mm 15mm; }
* { box-sizing:border-box; }
body { font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif; color:#17202a; font-size:10pt; line-height:1.42; margin:0; }
h1 { font-size:24pt; color:#153b5b; border-bottom:2px solid #2c7fb8; padding-bottom:4mm; }
h2 { font-size:17pt; color:#174a6e; margin:8mm 0 3mm; }
h2.case { break-before:page; page-break-before:always; border-bottom:1px solid #9ecae1; padding-bottom:2mm; }
h3 { font-size:12.5pt; color:#285f7d; margin:6mm 0 2mm; }
p { margin:0 0 3mm; } ul { margin:2mm 0 4mm 6mm; }
code { font-family:Menlo,monospace; background:#edf2f7; padding:.2mm .8mm; }
hr { border:0; border-top:1px solid #cbd5e0; margin:7mm 0; }
table { width:100%; border-collapse:collapse; font-size:7.2pt; line-height:1.25; margin:3mm 0 5mm; }
th { background:#1f5f85; color:white; } th,td { border:.25mm solid #b7c9d6; padding:1.2mm; vertical-align:top; }
tr:nth-child(even) td { background:#f4f8fb; }
figure { margin:3mm 0 6mm; break-inside:avoid; page-break-inside:avoid; }
figure img { width:100%; height:auto; display:block; border:.25mm solid #d7e2ea; }
figcaption { font-size:8pt; color:#526778; margin-top:1mm; }
.pair { display:flex; gap:2%; align-items:flex-start; margin:3mm 0 6mm; break-inside:avoid; page-break-inside:avoid; }
.pair img { width:49% !important; height:auto; border:.25mm solid #d7e2ea; }
a { color:#1769aa; text-decoration:none; } strong { color:#102f45; }
'''

def main():
    ap=argparse.ArgumentParser();ap.add_argument("source",type=Path);ap.add_argument("output",type=Path);a=ap.parse_args()
    a.output.write_text(f"<!doctype html><html><head><meta charset='utf-8'><title>AlphaGenome deletion benchmark</title><style>{CSS}</style></head><body>{convert(a.source.read_text())}</body></html>")
    print(a.output)
if __name__=="__main__": main()
