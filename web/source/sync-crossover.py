# SPDX-License-Identifier: AGPL-3.0-only
"""Copy the archived crossover results to the web tree and add study navigation.

The archive manifest guards the scientific record. Rebuild the manifest for
a new release only after verifying the regenerated data and publications.
"""
from pathlib import Path
import hashlib,shutil,zipfile

ROOT=Path(__file__).resolve().parents[2]
STUDY=ROOT/'2026/crossover'
WEB=ROOT/'web'

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def verify_manifest():
    records={}
    for line in (STUDY/'SHA256SUMS.txt').read_text().splitlines():
        sha,name=line.split('  ',1)
        p=STUDY/name
        assert p.is_file() and p.resolve().is_relative_to(STUDY.resolve())
        assert digest(p)==sha, name
        records[name]=p
    return records

def hosted_html():
    text=(STUDY/'Crossover.html').read_text()
    text=text.replace('https://tihulu.github.io/400-Project-METU/2026/ringdown/','../ringdown/index.html')
    links='''<div class="wrap release-links" aria-label="Research files"><a href="../../index.html">Project home</a><a href="Crossover.pdf">Paper (PDF)</a><a href="Crossover.ipynb" download>Executed notebook</a><a href="Kerr-Crossover.zip" download>Source and counts (ZIP)</a><a href="https://github.com/Tihulu/400-Project-METU/tree/main/2026/crossover/">GitHub source</a><a href="../spectral-barriers/index.html">Next study · Kerr–Newman filters →</a></div>'''
    style='''.release-links{display:flex;flex-wrap:wrap;gap:12px 24px;padding-top:18px;padding-bottom:18px;color:#14313a;background:#e4efea;font-size:15px}.release-links a{text-decoration:underline;text-underline-offset:4px}'''
    assert text.count('</header>')==1
    return text.replace('</header>','</header>'+links,1).replace('</style>',style+'</style>',1)

def ringdown_link(text,tr=False):
    import re
    text = re.sub(r'<aside id="crossover-followup".*?</aside>', '', text, count=1, flags=re.S)
    label = 'Kerr devre maliyeti' if tr else 'Kerr circuit crossover'
    next_title = 'Kerr–Newman modları ve kuantum avantajının sınırları' if tr else 'Kerr–Newman modes and the limits of quantum advantage'
    caption = 'Sonraki çalışmalar (İngilizce)' if tr else 'Follow-up studies'
    banner = f'''<aside id="crossover-followup" style="background:#dcefe8;color:#14312e;text-align:center;padding:11px 20px;font-size:15px;line-height:1.55">{caption} · <a style="color:inherit;font-weight:650;text-decoration:underline" href="../crossover/index.html">{label}</a> · <a style="color:inherit;font-weight:650;text-decoration:underline" href="../spectral-barriers/index.html">{next_title}</a></aside>'''
    # Keep all research data and existing navigation intact.
    assert text.count('<body>')==1
    return text.replace('<body>','<body>'+banner,1)

def main():
    rows=verify_manifest()
    dest=WEB/'2026/crossover'
    dest.mkdir(parents=True,exist_ok=True)
    (dest/'index.html').write_text(hosted_html())
    for name in ('paper/Crossover.pdf','Crossover.ipynb','Crossover.html'):
        shutil.copyfile(STUDY/name,dest/Path(name).name)
    with zipfile.ZipFile(dest/'Kerr-Crossover.zip','w',zipfile.ZIP_DEFLATED,compresslevel=8) as z:
        for name,p in sorted(rows.items()):
            z.write(p,'Kerr-Crossover/'+name)
        z.write(STUDY/'SHA256SUMS.txt','Kerr-Crossover/SHA256SUMS.txt')
    for name in ['index.html','tr.html']:
        p=WEB/'2026/ringdown'/name
        p.write_text(ringdown_link(p.read_text(),name=='tr.html'))

if __name__=='__main__':main()
