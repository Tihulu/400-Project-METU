# SPDX-License-Identifier: AGPL-3.0-only
"""Render the study catalogue. Run from the checkout with Python 3.10+."""
from argparse import ArgumentParser
from html import escape
import json
from pathlib import Path, PurePosixPath
from urllib.parse import quote

WEB = Path(__file__).resolve().parents[1]
GITHUB = "https://github.com/Tihulu/400-Project-METU"
RECORDS = WEB.parent / "walkthroughs" / "catalog.json"

PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Step-by-step code · Curved Space</title>
<meta name="author" content="Çağıl Benibol">
<meta name="description" content="Search the Python scripts and Jupyter notebooks for curved-space particle models, black hole ringdown, Hawking radiation and quantum measurement experiments.">
<meta name="theme-color" content="#090e16">
<link rel="icon" href="../orbit.svg">
<link rel="stylesheet" href="../type.css">
<style>
:root{color-scheme:dark;--bg:#090e16;--ink:#f6f5f0;--soft:#c3cfde;--line:#2c3849;--muted:#a8b7c8;--gold:#ffbf7e;--mint:#9ae3d5;--serif:'Newsreader Variable',Georgia,serif}
*{box-sizing:border-box}
[hidden]{display:none!important}
body{margin:0;background:var(--bg);color:var(--ink);font:1rem/1.53 'DM Sans Variable',Arial,sans-serif}
a{color:inherit;text-underline-offset:.25em}
input,button,select{font:inherit;color:inherit;min-width:0}
button,select{cursor:pointer}
a:focus-visible,button:focus-visible,select:focus-visible,summary:focus-visible{outline:3px solid #ffdb9d;outline-offset:3px}
a:hover{text-decoration:underline}
.wrap{width:min(90%,1170px);margin-inline:auto}
header{border-bottom:1px solid var(--line);background:#070b12}
nav,.brand,.links,.intro,.toolbar,.search,.heading,.files,.item-head,.foot{display:flex;align-items:center}
nav,.intro,.heading,.foot{justify-content:space-between}
nav{min-height:74px;gap:14px}
.brand,.links a,.files a,.download{text-decoration:none}
.brand{font-size:1.2rem;letter-spacing:-.03em;font-weight:650;gap:.65rem}
.links,.files,.toolbar{gap:12px}
.links{gap:clamp(16px,2.4vw,36px);color:var(--soft);font-size:.94rem}
.links a{padding:.55rem 0}
.intro{gap:30px;padding:clamp(34px,4.2vw,64px) 0}
.intro>div{max-width:680px}
h1,h2,h3,p{margin:0}
h1,h2{font-family:var(--serif);font-weight:440;line-height:1.1;letter-spacing:-.04em}
h1{font-size:clamp(2.8rem,5.6vw,5.1rem);margin-bottom:13px}
h2{font-size:clamp(1.7rem,2.6vw,2.2rem);line-height:1.2;text-wrap:balance}
h3{font-size:1.12rem;font-weight:620;letter-spacing:-.02em;line-height:1.3}
.intro p{font-size:1.08rem;line-height:1.52;color:var(--soft);max-width:60ch;text-wrap:pretty}
.download,.files a{display:inline-flex;align-items:center;justify-content:center;gap:9px;font-size:.94rem;border-radius:8px;font-weight:610;min-height:46px;padding:9px 16px}
.download{background:var(--gold);color:#281604;white-space:nowrap;margin-right:2px}
.download:hover{background:#ffdbad;text-decoration:none}
.toolbar{align-items:stretch}
.search,.pick{position:relative;background:#121d2b;border:1px solid #435771;border-radius:10px;display:flex;align-items:center;min-width:0}
.search{width:100%;padding:0 12px 0 17px;gap:13px}
.search svg{flex:none;color:var(--mint)}
.search:focus-within,.pick:focus-within{border-color:var(--mint);outline:2px solid #9ae3d541}
.search input{flex:1;padding:13px 0;background:transparent;border:0;outline:none}
.search input::placeholder{color:#adbacb;opacity:1}
kbd{font:1rem/1.2 ui-monospace,monospace;display:grid;place-items:center;min-width:1.7rem;height:1.7rem;color:var(--muted);border:1px solid #475972;border-radius:4px}
.pick{display:none}
.pick select{appearance:none;outline:0;width:100%;border:0;background:none;font-size:.96rem;padding:11px 42px 11px 15px}
.pick option{background:var(--bg)}
.pick svg{pointer-events:none;position:absolute;right:14px}
.heading{gap:14px;margin:12px 0 26px;color:var(--muted);font-size:.91rem;min-height:32px}
.heading button{border:0;background:none;color:var(--mint);padding:4px;text-decoration:underline;text-underline-offset:4px}
.layout{display:grid;grid-template-columns:clamp(215px,22%,265px) minmax(0,1fr);gap:clamp(30px,5vw,75px);align-items:start}
aside{position:sticky;top:24px}
aside h2{color:var(--muted);font:600 .94rem/1.5 'DM Sans Variable',Arial,sans-serif;letter-spacing:0;margin:0 0 12px 12px}
#topics{display:grid;gap:4px}
#topics button{display:flex;align-items:baseline;justify-content:space-between;gap:12px;text-align:left;background:none;border:1px solid transparent;color:var(--soft);font-size:.94rem;line-height:1.4;padding:11px 12px;border-radius:8px}
#topics button:hover{background:#14202d}
#topics button[aria-pressed=true]{border-color:#355e60;background:#122e31;color:var(--mint)}
#topics small{font-size:.87rem;font-variant-numeric:tabular-nums}
.hint{margin:25px 10px 0;color:var(--muted);font-size:.93rem}
.hint a,.foot a{color:var(--mint)}
section+section{margin-top:42px}
section h2{border-bottom:1px solid #40536a;padding:0 0 13px;color:#ffdaaf}
article{display:grid;grid-template-columns:minmax(0,1fr) max-content;gap:24px;align-items:center;border-bottom:1px solid var(--line);padding:20px 0}
article p{color:var(--soft);margin-top:6px;max-width:65ch;line-height:1.48}
.item-head{gap:5px 13px;flex-wrap:wrap}
.item-head span{font-size:.88rem;color:var(--muted);white-space:nowrap}
.files{gap:8px}
.files a{font-size:.9rem;min-height:43px;line-height:1.3;padding:10px 14px;white-space:nowrap;border:1px solid #435467;color:#d7e4f2;background:#101a27}
.files a:first-child{color:var(--mint);border-color:#32585b;background:#102527}
.files a:hover{color:#fff;border-color:#8498ac;text-decoration:none}
#none{padding:20px 0 40px;color:var(--soft)}
#none h2{padding:0 0 12px}
.foot{flex-wrap:wrap;gap:14px;border-top:1px solid var(--line);padding:25px 0 36px;margin-top:55px;color:var(--muted);font-size:.94rem}
@media(max-width:1000px){article{grid-template-columns:1fr;gap:14px}.intro{gap:25px}.layout{gap:30px}}
@media(max-width:800px){
 .intro{display:block}.intro p{font-size:1rem}.download{margin-top:18px}
 .layout{display:block}aside{display:none}.pick{display:flex;flex:0 0 min(41%,315px)}.search kbd{display:none}
}
@media(max-width:650px){
 .links a:first-child{display:none}.links{font-size:.9rem}.brand{font-size:1.03rem;gap:.45rem}.brand img{width:31px;height:31px}
 nav{min-height:64px}.intro{padding:29px 0 24px}.toolbar{flex-direction:column;gap:9px}.pick{flex-basis:auto}
 .search{padding-left:13px;gap:10px}.search input{padding:11px 0}.heading{margin:7px 0 22px}
 h1{font-size:clamp(2.3rem,9.3vw,3.8rem)}h3{font-size:1.07rem}
 article{padding:17px 0 19px}.files a{flex:auto}.foot{margin-top:32px}
}
@media(max-width:380px){.brand img{width:26px;height:26px}.links{gap:10px;font-size:.86rem}.brand{font-size:.98rem}.files a{padding:9px 8px}}
</style>
</head>
<body id="top">
<header><nav class="wrap" aria-label="Project links">
<a class="brand" href="../index.html"><img src="../orbit.svg" width="38" height="38" alt="">Curved Space</a>
<div class="links"><a href="../index.html#papers">Papers</a><a href="@TREE">Setup guide</a><a href="@REPO">GitHub</a></div>
</nav></header>
<main class="wrap">
<div class="intro">
<div><h1>Step-by-step code</h1>
<p>Follow the equations and saved results in a Jupyter notebook, or run the same calculation as a Python script. To keep the data paths intact, extract the full project before running either file.</p></div>
<a class="download" href="@REPO/archive/refs/heads/main.zip"><svg aria-hidden="true" width="19" height="19" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="M12 3v12m-5-5 5 5 5-5M4 16v4h16v-4"/></svg>Full project (ZIP)</a>
</div>
<div class="toolbar" hidden>
<label class="search">
<svg aria-hidden="true" width="22" height="22" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8"><circle cx="10.5" cy="10.5" r="7"/><path d="m16 16 5 5"/></svg>
<input type="search" aria-label="Search by topic, title or filename" placeholder="Search by topic, title or filename" id="query" autocomplete="off" spellcheck="false">
<kbd aria-hidden="true">/</kbd>
</label>
<label class="pick"><select id="topic" aria-label="Filter by topic">@OPTIONS</select>
<svg aria-hidden="true" width="17" height="17" viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.8"><path d="m4 7 6 6 6-6"/></svg></label>
</div>
<div class="heading"><span id="status" role="status" aria-live="polite">@SUMMARY</span><button id="reset" type="button" hidden>Clear filters</button></div>
<div class="layout">
<aside hidden>
<h2>Topics</h2>
<div id="topics" role="group" aria-label="Filter by topic">@BUTTONS</div>
<p class="hint">Each pair lives in <a href="@TREE">walkthroughs</a>. A step corresponds to one notebook code cell.</p>
</aside>
<div id="entries">
@ROWS
<div id="none" hidden><h2>No matches</h2><p>Try a shorter search or choose a different topic.</p></div>
</div>
</div>
<noscript><style>.layout{display:block}</style></noscript>
</main>
<footer class="wrap foot"><span>Çağıl Benibol · University of Cologne</span><a href="#top">Back to top</a></footer>
<script>
(() => {
  const get = id => document.getElementById(id);
  const input = get('query'), topic = get('topic'), reset = get('reset');
  const buttons = [...document.querySelectorAll('#topics button')];
  const clean = value => value.toLocaleLowerCase('en').normalize('NFKD').replace(/[^a-z0-9]+/g,' ').trim();
  const groups = [...document.querySelectorAll('#entries section')].map(section => ({
    section, group: section.dataset.group,
    rows: [...section.querySelectorAll('article')].map(row => ({
      row, text: clean(section.dataset.group+' '+row.textContent+' '+row.dataset.source+' '+row.dataset.source.slice(0,-3)+'.ipynb')
    }))
  }));
  const total = groups.reduce((n, group) => n + group.rows.length, 0);
  const params = new URLSearchParams(location.search);
  input.value = params.get('q') || '';
  topic.value = params.get('topic') || '';
  if (topic.selectedIndex < 0) topic.value = '';
  function render() {
    const words = clean(input.value).split(' ').filter(Boolean);
    let shown = 0, steps = 0;
    for (const {section, group, rows} of groups) {
      let matches = 0;
      for (const {row,text} of rows) {
        const match = (!topic.value || group === topic.value) && words.every(word => text.includes(word));
        row.hidden = !match;
        if (match) { matches++; steps += Number(row.dataset.steps); }
      }
      section.hidden = matches === 0;
      shown += matches;
    }
    for (const b of buttons) b.setAttribute('aria-pressed',String(b.value === topic.value));
    get('status').textContent = (shown === total ? total : shown+' of '+total)+' pairs · '+steps+' code steps';
    get('none').hidden = shown > 0;
    reset.hidden = !topic.value && !input.value;
    if (/^https?:$/.test(location.protocol)) {
      const url = new URL(location.href);
      for (const [k,v] of [['q',input.value],['topic',topic.value]]) {
        if (v) url.searchParams.set(k,v);
        else url.searchParams.delete(k);
      }
      history.replaceState(null,'',url);
    }
  }
  input.addEventListener('input',render);
  topic.addEventListener('change',render);
  for (const button of buttons) button.addEventListener('click',() => {
    topic.value=button.value;
    render();
    if (get('entries').getBoundingClientRect().top < 0) get('entries').scrollIntoView();
  });
  reset.addEventListener('click',() => {input.value='';topic.value='';render();input.focus()});
  document.addEventListener('keydown',e => {
    if (e.key==='/' && !e.ctrlKey && !e.altKey && !e.metaKey && document.activeElement!==input) {
      e.preventDefault();input.focus();input.select();
    }
  });
  document.querySelector('.toolbar').hidden = false;
  document.querySelector('aside').hidden = false;
  render();
})();
</script>
</body>
</html>
"""


def build(catalog: Path) -> str:
    """Render links as HTML so the full list also works without JavaScript."""
    items = json.loads(catalog.read_text(encoding="utf-8"))
    seen = set()
    groups = {}
    for entry in items:
        path = PurePosixPath(entry["path"])
        if path.is_absolute() or ".." in path.parts or path.suffix != ".py" or path in seen:
            raise ValueError(f"Invalid or duplicate script path {path}")
        seen.add(path)
        title, detail = escape(entry["title"]), escape(entry["detail"])
        n = entry["steps"]
        if not isinstance(n, int) or n <= 0:
            raise ValueError(f"Invalid step count for {path}")
        count = f'<span>{n} {"steps" if n != 1 else "step"}</span>' if n else ""
        link = GITHUB + "/blob/main/walkthroughs/"
        py = link + quote(path.as_posix())
        ipynb = link + quote(path.with_suffix(".ipynb").as_posix())
        groups.setdefault(entry["group"], []).append(
            f'<article data-source="{escape(str(path))}" data-steps="{n}"><div>'
            f'<div class="item-head"><h3>{title}</h3>{count}</div><p>{detail}</p></div>'
            f'<div class="files"><a href="{ipynb}" aria-label="Jupyter notebook for {title}">Notebook</a>'
            f'<a href="{py}" aria-label="Python script for {title}">Python</a></div></article>'
        )
    rows, buttons, options = [], [], []
    for group, contents in [("", items), *groups.items()]:
        key, label = escape(group), escape(group or "All topics")
        options.append(f'<option value="{key}">{label} ({len(contents)})</option>')
        buttons.append(f'<button type="button" value="{key}"><span>{label}</span><small>{len(contents)}</small></button>')
        if group:
            rows.extend([f'<section data-group="{key}"><h2>{label}</h2>', *contents, "</section>"])
    return (PAGE.replace("@REPO", GITHUB).replace("@TREE", GITHUB + "/tree/main/walkthroughs/")
            .replace("@OPTIONS", "\n".join(options)).replace("@BUTTONS", "\n".join(buttons))
            .replace("@SUMMARY", f"{len(items)} notebook and script pairs")
            .replace("@ROWS", "\n".join(rows)))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("catalog", nargs="?", type=Path, default=RECORDS)
    args = parser.parse_args()
    output = WEB / "source-code" / "index.html"
    output.parent.mkdir(exist_ok=True, parents=True)
    output.write_text(build(args.catalog), encoding="utf-8")
    print(output)
