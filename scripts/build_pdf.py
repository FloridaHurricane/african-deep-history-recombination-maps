#!/usr/bin/env python3
"""Build manuscript.html + Flagship_2_0_R_Taylor.pdf and Supplementary_Information_R_Taylor.html/.pdf (headless Chrome, no header/footer).
Author: R. Taylor."""
import pathlib, subprocess, markdown, re, sys
ROOT = pathlib.Path(__file__).resolve().parent.parent
TITLE = "Recombination maps tip the balance between competing models of deep African history"
CSS = """
@page { size: Letter; margin: 0.85in 0.85in 0.9in 0.85in; }
body { font-family: 'Times New Roman', 'Liberation Serif', 'DejaVu Serif', serif; font-size: 10.8pt; line-height: 1.42; color: #111; }
h1 { font-size: 17pt; line-height: 1.25; margin: 0 0 10pt 0; }
h2 { font-size: 13pt; margin: 16pt 0 6pt; border-bottom: 1px solid #999; padding-bottom: 2pt; page-break-after: avoid; }
h3 { font-size: 11.2pt; margin: 12pt 0 4pt; page-break-after: avoid; }
p { margin: 0 0 6.5pt 0; text-align: justify; }
blockquote { border: 1.2px solid #1f4e79; background: #eef4fa; margin: 8pt 0; padding: 4pt 10pt; font-size: 9.2pt; line-height: 1.3; }
blockquote ol { margin: 2pt 0; padding-left: 14pt; } blockquote li { font-size: 9.2pt; margin-bottom: 2pt; }
blockquote p { text-align: left; }
table { border-collapse: collapse; width: 100%; font-size: 7.9pt; line-height: 1.25; margin: 6pt 0 12pt; page-break-inside: auto; }
th, td { border: 0.6px solid #888; padding: 2.5pt 3.5pt; vertical-align: top; text-align: left; }
th { background: #e6e6e6; }
tr { page-break-inside: avoid; }
img { max-width: 100%; max-height: 4.1in; display: block; margin: 8pt auto 4pt; page-break-inside: avoid; }
p:has(img) { page-break-after: avoid; }
ul { padding-left: 16pt; } li { margin-bottom: 3pt; font-size: 9.6pt; }
hr { border: 0; border-top: 1px solid #bbb; margin: 10pt 0; }
code { font-size: 9.5pt; }
ul.refs { columns: 2; column-gap: 14pt; padding-left: 10pt; margin-top: 2pt; } ul.refs li { font-size: 8.3pt; line-height: 1.22; margin-bottom: 2pt; break-inside: avoid; text-align: left; }
"""
MAIN_CSS = """
@page { margin: 0.78in 0.82in 0.82in 0.82in; }
body { font-size: 10.3pt; line-height: 1.32; }
h2 { margin: 13pt 0 5pt; }
h3 { margin: 10pt 0 4pt; }
p { margin: 0 0 5pt 0; }
table { margin: 5pt 0 10pt; }
img { margin: 6pt auto 4pt; max-height: 4.1in; }
li { margin-bottom: 2.5pt; }
"""
def build(mdname, htmlname, pdfname, title):
    md = (ROOT / mdname).read_text()
    md = re.sub(r"<!-- TABLE\d (START|END) -->\n?", "", md)
    body = markdown.markdown(md, extensions=["tables", "sane_lists"])
    body = re.sub(r"(<h2>(?:References|Full references)</h2>\s*<ul)>", r'\1 class="refs">', body)
    html = f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{title}</title><meta name='author' content='R. Taylor'><style>{CSS}{MAIN_CSS if mdname == 'manuscript.md' else ''}</style></head><body>{body}</body></html>"
    (ROOT / htmlname).write_text(html)
    pdf = ROOT / pdfname
    subprocess.run(["/usr/bin/google-chrome", "--headless=new", "--no-sandbox", "--disable-gpu", "--no-pdf-header-footer",
                    f"--print-to-pdf={pdf}", (ROOT / htmlname).as_uri()], check=True,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=180)
    print("wrote", pdf, pdf.stat().st_size)
which = sys.argv[1] if len(sys.argv) > 1 else "both"
if which in ("main", "both"): build("manuscript.md", "manuscript.html", "Flagship_2_0_R_Taylor.pdf", TITLE)
if which in ("si", "both") and (ROOT / "Supplementary_Information_R_Taylor.md").exists():
    build("Supplementary_Information_R_Taylor.md", "Supplementary_Information_R_Taylor.html", "Supplementary_Information_R_Taylor.pdf", "Supplementary Information: " + TITLE)
