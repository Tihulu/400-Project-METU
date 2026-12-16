// SPDX-License-Identifier: AGPL-3.0-only
// Build the two static readings directly from the Python experiment.
const fs = require('node:fs'), crypto = require('node:crypto'), katex = require('katex')
process.chdir(__dirname)
const out = '../lab/', data = '../../lab/'
const read = file => fs.readFileSync(file, 'utf8')
function table(file, length, compact=false) {
  const [header,...lines] = read(data+file).trim().split(/\r?\n/)
  const names = header.split(',')
  if(lines.length !== length) throw Error('Check row count in '+file)
  return lines.map(line => {
    const row=line.split(',').map(Number)
    if(compact && (names.length!==(file==='measured.csv'?72:24) || names[21]!=='probe_zero')) throw Error('Rebuild runs.csv with all three probe energies')
    if(row.length !== names.length || !row.every(Number.isFinite)) throw Error('Invalid row in '+file)
    return compact ? row : Object.fromEntries(names.map((name,i)=>[name,row[i]]))
  })
}
const tables={summary:table('results.csv',120),runs:table('runs.csv',3840,true),control:table('control.csv',39)}
fs.writeFileSync(out+'tables.js','window.tables='+JSON.stringify(tables)+';\n')
const measured={summary:table('measured-summary.csv',120),runs:table('measured.csv',3840,true)}
fs.writeFileSync(out+'aer.js','window.measured='+JSON.stringify(measured)+';\n')
const budget=require('./budget.cjs')
budget.rebuild()
const template=require('./journey.cjs')({table,read,out})
for(const lang of ['en','tr']){
  const tr = lang==='tr', suffix=tr?'tr.':''
  const pdf='report.'+suffix+'pdf'
  fs.copyFileSync(data+pdf,out+pdf)
  const html=template
    .replace('STELLAR_PANEL',read('stellar.in'))
    .replace(/«([^|»]+)\|([^»]+)»/g,(_,a,b)=>tr?b:a)
    .replaceAll('LANG',lang).replaceAll('SUFFIX',suffix)
    .replaceAll('REPO','https://github.com/Tihulu/400-Project-METU')
    .replace(/\[\[tex:(.*?)\]\]/gs,(_,s)=>katex.renderToString(s.trim(), {displayMode:true,throwOnError:true}))
    .replace(/\[\[py:(.*?)\]\]/gs,(_,s)=>s.trim().replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;'))
    .replace(/(href|src)="((?:\.\.\/)?[a-z.]+\.(?:css|js|pdf))"/g,(_,attr,name)=>{
      const hash=crypto.createHash('sha256').update(fs.readFileSync(out+name)).digest('hex').slice(0,16)
      return attr+'="'+name+'?v='+hash+'"'
    })
  if(/«|»|\[\[tex:/.test(html)) throw Error('Unexpanded template')
  fs.writeFileSync(out+(tr?'tr':'index')+'.html',budget.compose(html,lang))
}
