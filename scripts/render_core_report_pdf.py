#!/usr/bin/env python3
"""Render the core Markdown report to PDF with local images."""

from pathlib import Path
import subprocess
import tempfile

import markdown


ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "ALPHAGENOME_ENHANCER_HIJACKING_CORE_REPORT.md"
OUTPUT = ROOT / "ALPHAGENOME_ENHANCER_HIJACKING_CORE_REPORT.pdf"
CHROME = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")

CSS = """
@page { size: A4 portrait; margin: 13mm 12mm 15mm; }
* { box-sizing: border-box; -webkit-print-color-adjust: exact; print-color-adjust: exact; }
html, body { background: white; }
body { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Arial, sans-serif;
       color: #17202a; font-size: 9.5pt; line-height: 1.42; margin: 0; }
h1 { font-size: 23pt; color: #153b5b; border-bottom: 2px solid #2c7fb8; padding-bottom: 4mm; }
h2 { font-size: 16pt; color: #174a6e; margin: 8mm 0 3mm; }
h3 { font-size: 12.5pt; color: #285f7d; margin: 6mm 0 2mm; }
p { margin: 0 0 3mm; }
ol, ul { margin: 2mm 0 4mm 6mm; }
code { font-family: Menlo, monospace; background: #edf2f7; padding: .2mm .8mm; }
pre { font-size: 7.5pt; line-height: 1.25; background: #f7fafc; border: .25mm solid #d7e2ea;
      padding: 3mm; overflow: hidden; break-inside: avoid; }
table { width: 100%; border-collapse: collapse; font-size: 6.8pt; line-height: 1.22;
        margin: 3mm 0 5mm; }
th { background: #1f5f85; color: white; }
th, td { border: .25mm solid #b7c9d6; padding: 1.1mm; vertical-align: top; }
tr:nth-child(even) td { background: #f4f8fb; }
img { width: 100%; height: auto; display: block; border: .25mm solid #d7e2ea;
      margin: 3mm 0 6mm; break-inside: avoid; }
a { color: #1769aa; text-decoration: none; }
strong { color: #102f45; }
"""


def main() -> None:
    body = markdown.markdown(
        SOURCE.read_text(),
        extensions=["tables", "fenced_code", "sane_lists"],
    )
    html = (
        "<!doctype html><html><head><meta charset='utf-8'>"
        f"<base href='{ROOT.as_uri()}/'><style>{CSS}</style></head><body>"
        f"{body}</body></html>"
    )
    with tempfile.TemporaryDirectory(prefix="alphagenome-core-") as tmp:
        html_path = Path(tmp) / "report.html"
        html_path.write_text(html)
        subprocess.run(
            [
                str(CHROME), "--headless", "--disable-gpu", "--no-pdf-header-footer",
                f"--print-to-pdf={OUTPUT}", html_path.as_uri(),
            ],
            check=True,
        )
    print(OUTPUT)


if __name__ == "__main__":
    main()
