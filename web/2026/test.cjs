// SPDX-License-Identifier: AGPL-3.0-only
const k=require('./model'),d=require('./data'),assert=require('node:assert/strict')
let worst=0
function same(a,b,tol=2e-12){const delta=Math.abs(a-b);assert.ok(delta<tol,JSON.stringify({a,b,delta}));worst=Math.max(delta,worst)}
const f=(v)=>k.sum(v.map(x=>x*x))
for(const row of d.scan){
 const x=k.box(2**row.q,row.spin,row.L),A=x.red.A
 same(x.grid,row.grid);same(x.red.E,row.projected);same(f(x.state),1)
 const v=k.state([row.t0,row.t1,row.t2])
 same(k.energy(A,v),row.vqe);same(k.optimize(A)[36].E,x.red.E)
 const gs=k.groups(x.coeff,v)
 same(x.coeff.II+k.sum(gs.map(g=>g.mean)),row.vqe)
 for(const g of gs)same(k.sum(g.p),1)
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)same(k.sum(Object.keys(k.ops).map(p=>k.ops[p][i].j===j?k.ops[p][i].real*x.coeff[p]:0)),A[i][j])
 for(const p of ['uniform','range','adaptive'])for(const n of [512,2048,8192]){
  const m=k.sample(x.coeff,v,p,n,400)
  assert.equal(k.sum(m.gs.map(g=>k.sum(g.c)))+m.pilot,n)
  assert.ok(m.sd>0)
 }
}
for(const r of d.basis.filter(r=>r.N<=64)){
 const x=k.box(r.N,.9,r.L)
 same(k.project(x.H,r.m).E,r.ritz)
}
for(const r of d.trials){
 const x=k.box(16,.9,r.L),v=k.state([r.theta0,r.theta1,r.theta2])
 same(k.energy(x.red.A,v),r.exact)
 same(r.training+r.readout,r.estimate-r.ref)
}
for(const r of d.summary){
 const list=d.trials.filter(t=>r.L===t.L&&r.method===t.plan).sort((a,b)=>a.training-b.training)
 same((list[15].training+list[16].training)/2,r.median)
 same(Math.sqrt(k.sum(list.map(t=>t.readout**2))/32),r.rmse)
}
for(const g of d.aer){
 const x=k.box(16,.9,3),v=k.state(k.optimize(x.red.A)[36].t)
 const group=k.groups(x.coeff,v).find(t=>t.name===g.basis)
 same(k.dot(group.val,[g.n00,g.n01,g.n10,g.n11])/4096,g.term)
}
console.log('96 ideal fits, 192 shot fits, Ritz tests, five readout groups. Largest absolute difference',worst)

