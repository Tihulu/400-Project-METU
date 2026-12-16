# SPDX-License-Identifier: AGPL-3.0-only
"""Make the three optional local Pages downloads from the complete research archive.

Run after sync-ringdown.py, paper-pages.py and build-home.py. The main download
button always offers the portable archive with all measurements at the second public site.
"""
from pathlib import Path
import zipfile,io,hashlib
WEB=Path(__file__).resolve().parents[1]
LAB=WEB/'2026/ringdown'
FULL='https://metu-vqe-cagil-benibol.steelycookie8.chatgpt.site/2026/ringdown/Kerr-Ringdown.zip'
archive=LAB/'Kerr-Ringdown.zip'
with zipfile.ZipFile(archive) as z:
    entries={p:z.read(p) for p in z.namelist()}
counts={n:b for n,b in entries.items() if n.endswith('.csv.gz')}
gates={n:b for n,b in entries.items() if n.endswith('.csv.xz')}
assert len(counts)==6 and len(gates)==6, 'Run sync-ringdown.py to regenerate the complete archive first.'
core={n:b for n,b in entries.items() if n not in counts and n not in gates}
notice="""Kerr ringdown • 1,560 searches and the GW250114 single-tone analysis

The portable ZIP contains every histogram and checkpoint. Two optional
parameter caches can be regenerated or obtained from the mirror below.
The portable archive is available at
"""+FULL+"""

The optional GitHub Pages mirror uses three standard ZIP files. Extract all three
into the same directory to get all code and raw measurement records.

https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown.zip
https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown-counts.zip
https://tihulu.github.io/400-Project-METU/2026/ringdown/Kerr-Ringdown-gates.zip

The first contains the offline study, scripts, plots, detector data,
all summaries and optimizer histories. The second contains six raw
histogram logs for the first two experiments. The third contains four compiled
search logs and two parameter caches. Check all restored files against
SHA256SUMS.txt. See 2026/ringdown/README.md for instructions and sources.
"""
def make_zip(path,group,label):
    out=io.BytesIO()
    with zipfile.ZipFile(out,'w') as z:
        for name,value in list(group.items())+[(label+'.txt',notice.encode())]:
            zi=zipfile.ZipInfo(name,(2026,12,16,0,0,0));zi.external_attr=0o100644<<16
            z.writestr(zi,value,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    with zipfile.ZipFile(out) as z:
        assert z.testzip() is None and all(z.read(p)==b for p,b in group.items())
    path.write_bytes(out.getvalue())
    print(path.name,path.stat().st_size)
make_zip(LAB/'Kerr-Ringdown-counts.zip',counts,'COUNTS')
make_zip(LAB/'Kerr-Ringdown-gates.zip',gates,'COMPILED-COUNTS')
make_zip(archive,core,'READ-ME-FIRST')
for page,rel in ((WEB/'index.html','2026/ringdown/'),(WEB/'tr.html','2026/ringdown/'),
                 (LAB/'index.html',''),(LAB/'tr.html','')):
    h=page.read_text()
    h=h.replace('href="'+rel+'Kerr-Ringdown.zip" download','href="'+FULL+'"')
    if page==LAB/'index.html' and 'Kerr-Ringdown-counts.zip' not in h:
        h=h.replace('Source and counts (ZIP)</a>','Study and counts (ZIP)</a>')
        h=h.replace('</footer>', '<p style="font-size:14px;line-height:1.55">Alternative download from GitHub Pages · Extract <a href="Kerr-Ringdown.zip" download>study files</a>, <a href="Kerr-Ringdown-counts.zip" download>initial and replication counts</a> and <a href="Kerr-Ringdown-gates.zip" download>compiled search counts and parameters</a> into the same folder.</p></footer>')
        assert 'Kerr-Ringdown-counts.zip' in h and 'Kerr-Ringdown-gates.zip' in h
    assert FULL in h
    page.write_text(h)
