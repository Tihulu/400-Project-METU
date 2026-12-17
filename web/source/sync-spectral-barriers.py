# SPDX-License-Identifier: AGPL-3.0-only
"""Package the verified Kerr–Newman study. Run before paper-pages.py and build-home.py."""
import hashlib
from pathlib import Path
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[2]
WEB = ROOT / 'web'
STUDY = ROOT / '2026/spectral-barriers'
BASE = 'https://tihulu.github.io/400-Project-METU/'
NAME = 'Spectral-Barriers'


def package(study, dest):
    files = []
    for line in (study / 'SHA256SUMS').read_text().splitlines():
        sha, name = line.split('  ', 1)
        p = study / name
        assert p.is_file() and p.resolve().is_relative_to(study.resolve())
        assert hashlib.sha256(p.read_bytes()).hexdigest() == sha, name
        files.append(name)
    dest.mkdir(parents=True, exist_ok=True)
    for ext in ('.pdf', '.ipynb', '.html'):
        shutil.copyfile(study / (NAME + ext), dest / (NAME + ext))
    page = (study / (NAME + '.html')).read_text()
    for before, after in [('2026/spectral-barriers/Spectral-Barriers.zip', 'Spectral-Barriers.zip'),
                          ('2026/ringdown/', '../ringdown/index.html'),
                          ('2026/crossover/', '../crossover/index.html'),
                          ('', '../../index.html')]:
        page = page.replace('href="' + BASE + before + '"', 'href="' + after + '"')
    page = page.replace('<style>', '<link rel="stylesheet" href="../../type.css">\n<style>', 1)
    (dest / 'index.html').write_text(page)
    with zipfile.ZipFile(dest / (NAME + '.zip'), 'w', compression=zipfile.ZIP_DEFLATED) as z:
        for name in sorted(files + ['SHA256SUMS']):
            info = zipfile.ZipInfo(NAME + '/' + name, (2026, 12, 17, 0, 0, 0))
            info.external_attr = 0o100644 << 16
            z.writestr(info, (study / name).read_bytes(), compress_type=zipfile.ZIP_DEFLATED, compresslevel=8)


if __name__ == '__main__':
    package(STUDY, WEB / '2026/spectral-barriers')

