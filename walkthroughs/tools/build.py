"""Convert annotated # %% Python files into executed notebooks.

Run with a path relative to the walkthroughs directory. Only scientific code
belongs in the paired script. The Markdown sections become full notebook cells.
"""
from pathlib import Path
import argparse, hashlib, os, re, sys, time
import nbformat as nb
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[key] = "1"
os.environ.update(QISKIT_PARALLEL="FALSE", PYTHONDONTWRITEBYTECODE="1")
os.environ["PATH"]=str(Path(sys.executable).parent)+os.pathsep+os.environ.get("PATH","")

def bootstrap(rel):
    """The same path logic works in a checked-out repository and the course ZIP."""
    sub = rel.parent.as_posix()
    return f'''# Locate the original study so local imports and data files have the same paths
# in a terminal and a Jupyter kernel. Run the pair inside the complete checkout.
from pathlib import Path as _StudyPath
import os as _study_os
import sys as _study_sys
_study_here = _StudyPath(globals().get("__file__", ".")).resolve()
_study_root = next((p for p in (_study_here, *_study_here.parents)
                    if (p / "walkthroughs").is_dir() and (p / "{sub}").is_dir()), None)
if _study_root is None:
    raise FileNotFoundError("Extract the entire project or open the notebook inside its repository.")
_study_source = _study_root / "{sub}"
_study_os.chdir(_study_source)
if str(_study_source) not in _study_sys.path:
    _study_sys.path.insert(0, str(_study_source))
# End of local path setup.

'''
def prepare(path):
    rel=path.relative_to(ROOT)
    text=path.read_text(encoding="utf-8")
    if rel.parts[0] not in ("pilots","history") and "# End of local path setup." not in text:
        pos=re.search(r"^# %%[ \t]*\n", text, re.M)
        if not pos: raise ValueError(f"No code marker found in {path}")
        block=bootstrap(rel)
        if "from __future__ import " in text:
            futures=re.findall(r"^from __future__ import .*$",text,re.M)
            text=re.sub(r"^from __future__ import .*\n","",text,flags=re.M)
            block="\n".join(dict.fromkeys(futures))+"\n"+block
        text=text[:pos.end()]+block+text[pos.end():]
        path.write_text(text,encoding="utf-8")
    compile(text,str(path),"exec")
    return text

def parse(text):
    blocks=re.split(r"^# %%[ \t]*(\[markdown\])?[ \t]*\r?\n",text,flags=re.M)
    if blocks[0].strip() and not all(s.startswith("#") for s in blocks[0].splitlines() if s):
        raise ValueError("Start with a # %% [markdown] block")
    cells=[]
    for kind,body in zip(blocks[1::2],blocks[2::2]):
        body=body.strip("\n")
        if not body.strip():continue
        if kind:
            if not all(s.startswith("#") or not s.strip() for s in body.splitlines()): raise ValueError(body[:120])
            source="\n".join(re.sub(r'^# ?', '', s) for s in body.splitlines()).strip("\n")
            cell=nb.v4.new_markdown_cell(source)
        else:
            compile(body,"<cell>","exec")
            cell=nb.v4.new_code_cell(body)
        cell.id=hashlib.sha256((str(len(cells))+cell.source).encode()).hexdigest()[:12]
        cells.append(cell)
    return cells

def run(name,execute=True):
    path=(ROOT/name).resolve()
    rel=path.relative_to(ROOT)
    t=time.monotonic()
    cells=parse(prepare(path))
    meta={"kernelspec":dict(name="python3",display_name="Python 3",language="python")}
    book=nb.v4.new_notebook(cells=cells,metadata=meta)
    if execute:
        # In-process IPython works in environments where local sockets are disabled.
        # Run each notebook in a new interpreter to isolate imports and state.
        from ipykernel.inprocess.manager import InProcessKernelManager
        from IPython.utils.capture import capture_output
        os.environ["MPLBACKEND"]="module://matplotlib_inline.backend_inline"
        from matplotlib_inline.backend_inline import configure_inline_support
        os.chdir(path.parent)
        sys.path.insert(0,str(path.parent))
        manager=InProcessKernelManager()
        manager.start_kernel()
        shell=manager.kernel.shell
        configure_inline_support(shell,"module://matplotlib_inline.backend_inline")
        for c in book.cells:
            if c.cell_type!="code":continue
            with capture_output() as captured:
                result=shell.run_cell(c.source,store_history=True)
            if not result.success:
                print(captured.stdout,captured.stderr)
                result.raise_error()
            c.execution_count=result.execution_count
            for key in ["stdout","stderr"]:
                if getattr(captured,key):
                    c.outputs.append(nb.v4.new_output("stream",name=key,text=getattr(captured,key)))
            for output in captured.outputs:
                c.outputs.append(nb.v4.new_output("display_data",data=output.data,metadata=output.metadata or {}))
        manager.shutdown_kernel()
        book.metadata.language_info={"name":"python","version":sys.version.split()[0]}
    nb.validate(book)
    out=path.with_suffix(".ipynb")
    nb.write(book,out)
    print(f"{rel}: {sum(c.cell_type=='code' for c in cells)} code cells, {out.stat().st_size} bytes, {time.monotonic()-t:.1f} s",flush=True)

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("names",nargs="+",help="Python files relative to walkthroughs")
    cli.add_argument("--no-execute",action="store_true",help="Write notebook source without outputs")
    args=cli.parse_args()
    if len(args.names)==1: run(args.names[0],not args.no_execute)
    else:
        for name in args.names:
            subprocess.run([sys.executable,str(Path(__file__).resolve()),name]+(["--no-execute"] if args.no_execute else []),check=True)

