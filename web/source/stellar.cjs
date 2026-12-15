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
const data={ogle,gaia,peak,w,ideal,bose}
const code=fs.readFileSync('stellar.js','utf8')
fs.writeFileSync('../stellar.js',code.replace('/*DATA*/null',JSON.stringify(data)))
