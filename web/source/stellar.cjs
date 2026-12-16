// SPDX-License-Identifier: AGPL-3.0-only
// Build one shared stellar-mass experiment for the guide, lab and observatory.
const fs=require('node:fs'),assert=require('node:assert/strict')
process.chdir(__dirname)
function csv(file) {
  const [head,...lines]=fs.readFileSync('../../further/'+file+'.csv','utf8').trim().split(/\r?\n/)
  return lines.map(line=>{
    const values=line.split(',')
    return Object.fromEntries(head.split(',').map((k,i)=>[k,k==='instrument'?values[i]:Number(values[i])]))
  })
}
const ogle=csv('observatory/ogle').map(r=>Object.values(r))
const gaia=csv('observatory/gaia')
const runs=csv('peak_vqe'), peak={}
const {w,ideal,bose}=runs[0]
assert.equal(ogle.length,101)
assert.equal(gaia.length,4)
assert.equal(w,.228)
assert.equal(runs.length,96)
for(const shots of [256,1024,4096,16384]){
  peak[shots]=runs.filter(r=>r.shots===shots).map((row,i)=>{
    assert.equal(row.trial,i)
    assert.equal(row.w,w)
    assert.equal(row.bose,bose)
    for(const [p,key] of [['c','vqe'],['d','direct']]){
      const counts=Array.from({length:8},(_,j)=>row[p+j])
      assert.equal(counts.reduce((x,y)=>x+y),shots)
      assert.equal(counts.reduce((x,y,k)=>x+y*k,0)/shots,row[key])
    }
    return [row.vqe,row.direct,row.fitted]
  })
  assert.equal(peak[shots].length,24)
}
const {execFileSync}=require('node:child_process')
const bands=JSON.parse(execFileSync(process.env.PYTHON || (process.platform==='win32'?'python':'python3'),
  ['../../further/source_bands.py','--json'],{encoding:'utf8'}))
assert.equal(bands.length,29)
assert(bands.every(d=>Math.abs(d.peak_hz*d.mass_solar/(w*299792458**3/(2*Math.PI*1.3271244e20))-1)<1e-10))
const data={ogle,gaia,peak,w,ideal,bose,bands}
const code=fs.readFileSync('stellar.js','utf8')
fs.writeFileSync('../stellar.js',code.replace('/*DATA*/null',()=>JSON.stringify(data)).replace('/*SOURCE_BANDS*/',()=>fs.readFileSync('source-bands.js','utf8')))
