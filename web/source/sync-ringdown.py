# SPDX-License-Identifier: AGPL-3.0-only
"""Refresh the English laboratory, PDF and research archive from study sources."""
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
ROOT=Path(__file__).resolve().parents[2]
REL=Path("2026/ringdown")
STUDY,WEB=ROOT/REL,ROOT/"web"/REL
WEB.mkdir(parents=True,exist_ok=True)
subprocess.run([sys.executable,'build_site.py','--hosted',str(WEB/'index.html')],cwd=STUDY,check=True)
copyfile(STUDY/'paper/Ringdown.pdf',WEB/'Ringdown.pdf')
subprocess.run([sys.executable,'package_release.py',str(WEB/'Kerr-Ringdown.zip')],cwd=STUDY,check=True)
