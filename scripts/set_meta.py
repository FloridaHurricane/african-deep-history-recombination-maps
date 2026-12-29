#!/usr/bin/env python3
"""Set clean PDF document metadata (Author 'R. Taylor') on both rendered PDFs without touching page content.
Run after build.py:  uv run --with pypdf python set_meta.py"""
import os, pypdf
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITLE = 'Shifting recombination maps reopen deep African origins'
for fn, title in [('Taylor_2026_African_History_Paper_3_0.pdf', TITLE), ('Taylor_2026_African_History_Paper_3_0_Supplement.pdf', 'Supplementary Information: ' + TITLE)]:
    p = ROOT + fn; r = pypdf.PdfReader(p); w = pypdf.PdfWriter(clone_from=r)
    w.metadata = None
    w.add_metadata({'/Title': title, '/Author': 'R. Taylor', '/Subject': 'Preprint (not peer reviewed)', '/Creator': 'HTML to PDF', '/Producer': 'pypdf'})
    tmp = p + '.tmp'; w.write(tmp); os.replace(tmp, p)
    print(fn, len(pypdf.PdfReader(p).pages), 'pages', pypdf.PdfReader(p).metadata)
