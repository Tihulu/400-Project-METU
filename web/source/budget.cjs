// SPDX-License-Identifier: AGPL-3.0-only
// Compose step 16b after normal localization. Keep the existing 01–19 anchors.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),katex=require('katex')
const {execFileSync}=require('node:child_process')
const lab=path.join(__dirname,'../lab')
function rebuild(){
  execFileSync(process.env.PYTHON || (process.platform==='win32'?'python':'python3'),
    ['lab/budget.py','--out','web/lab/benchmarks.js'],{cwd:path.join(__dirname,'../..'),stdio:'inherit'})
}
function compose(html,lang){
  const tr=lang==='tr',t=(en,turkish)=>tr?turkish:en,suffix=tr?'tr.':''
  const asset=name=>name+'?v='+crypto.createHash('sha256').update(fs.readFileSync(path.join(lab,name))).digest('hex').slice(0,16)
  const panel=fs.readFileSync(path.join(__dirname,'budget.in'),'utf8')
    .replace(/«([^|»]+)\|([^»]+)»/g,(_,en,turkish)=>t(en,turkish))
    .replaceAll('SUFFIX',suffix)
    .replaceAll('REPO','https://github.com/Tihulu/400-Project-METU')
    .replace(/\[\[tex:(.*?)\]\]/gs,(_,s)=>katex.renderToString(s.trim(), {displayMode:true,throwOnError:true}))
  if(/«|»|\[\[tex:/.test(panel))throw Error('Missing translation or equation in 16b')
  function before(anchor,block){
    if(html.split(anchor).length!==2)throw Error('Expected one anchor for 16b: '+anchor)
    html=html.replace(anchor,()=>block+anchor)
  }
  before('</head>','<link rel="stylesheet" href="'+asset('planner.css')+'"><script defer src="'+asset('benchmarks.js')+'"></script><script defer src="'+asset('planner.js')+'"></script>\n')
  before('<option value="synthesis">','<option value="optimizer-lab">16b · '+t('Optimizers and shot planner','Optimizasyon ve ölçüm planı')+'</option>')
  before('<a href="#synthesis"><b>17–19','<a href="#optimizer-lab"><b>16b</b> '+t('Optimizers &amp; shots','Yöntem ve ölçüm sayısı')+'</a>\n')
  before('<section class="wrap exp" id="synthesis">',panel)
  before('<a href="https://github.com/Tihulu/400-Project-METU/blob/main/lab/modes.'+suffix+'ipynb">14c',
    '<a href="https://github.com/Tihulu/400-Project-METU/blob/main/lab/budget.'+suffix+'ipynb">16b · '+t('Optimizers and shot planner','Optimizasyon ve ölçüm planı')+' ↗</a>\n')
  before('<div class="actions"><a class="primary" href="#control">','<div class="vb-shortcut"><a href="../2026/'+t('index.html','tr.html')+'">'+t('Kerr experiment · 2026','Kerr deneyi · 2026')+' →</a> &nbsp; <a href="#measurement-plan">'+t('Plan a measurement','Ölçüm planı oluştur')+' →</a></div>\n')
  return html
}
module.exports={compose,rebuild}
