"""Verify the executed notebooks against their commented Python source files."""
from pathlib import Path
import ast
import json
import re
import sys
import zipfile
from urllib.parse import unquote
import nbformat
from build import ROOT, parse

def check():
    catalog=json.loads((ROOT/'catalog.json').read_text(encoding="utf-8"))
    counts={"pairs":0,"code_cells":0,"figures":0,"markdown_cells":0,"pilot_archives":0}
    listed={entry['path'] for entry in catalog}
    assert len(listed)==len(catalog)
    present={p.relative_to(ROOT).with_suffix('.py').as_posix()
             for p in ROOT.rglob('*.ipynb') if '.ipynb_checkpoints' not in p.parts}
    assert listed==present,listed^present
    for entry in catalog:
        path=ROOT/entry['path']
        text=path.read_text(encoding="utf-8")
        ast.parse(text,filename=str(path))
        book=nbformat.read(path.with_suffix('.ipynb'),as_version=4)
        nbformat.validate(book)
        cells=parse(text)
        assert len(cells)==len(book.cells),path
        num=0
        for i,(a,b) in enumerate(zip(cells,book.cells)):
            # Markdown and code alike must match. Only the notebook holds outputs.
            assert (a.source,a.cell_type)==(b.source,b.cell_type),(path,i)
            if a.cell_type=="markdown":
                counts['markdown_cells']+=1
                for url in re.findall(r'\]\(([^ )\n]+)\)',a.source):
                    if url.startswith(('http://','https://','#','mailto:','data:')):continue
                    target=path.parent/unquote(url.partition('#')[0])
                    assert target.exists(),(path,url)
                continue
            num+=1
            assert i>0 and cells[i-1].cell_type=="markdown" and cells[i-1].source.strip(),(path,num)
            assert any(line.strip().startswith('#') for line in a.source.splitlines()),(path,num)
            assert b.execution_count==num,(path,num,b.execution_count)
            for out in b.outputs:
                assert out.output_type!='error',(path,num)
                if 'image/png' in out.get('data',{}):counts['figures']+=1
        assert num==entry['steps'],(path,num,entry['steps'])
        counts['pairs']+=1
        counts['code_cells']+=num
    for z in sorted((ROOT/'pilots/archives').glob('*.zip')):
        with zipfile.ZipFile(z) as ar:
            assert ar.testzip() is None and any(x.endswith('.py') for x in ar.namelist()),z
            counts['pilot_archives']+=1
    assert counts['pilot_archives']==5
    print(json.dumps(counts,indent=2))
    print("All pairs match. All code cells were executed without exceptions.")

if __name__=="__main__":
    if not __debug__:sys.exit("Run without -O so validation checks remain active.")
    check()

