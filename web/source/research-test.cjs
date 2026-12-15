// SPDX-License-Identifier: AGPL-3.0-only
// Check browser predictions against Qiskit and replay all saved trainings.
const assert=require('node:assert/strict');
global.window={};
require('../lab/physics.js');
require('../lab/tables.js');
const {geometry,simulate,inspect}=window.ShellLab;
const {summary:results,runs}=window.tables;
assert.equal(results.length,120);
assert.equal(runs.length,3840);
let errors={};
function close(a,b,t,label){
 const e=Math.abs(a-b);errors[label]=Math.max(errors[label]||0,e);
 assert.ok(e<t, label+' difference '+e+' >= '+t);
}
const sum=a=>a.reduce((s,v)=>s+v,0);
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const π=Math.PI;
const d=R=>Math.sqrt(R*(R-10))+10*Math.acosh(Math.sqrt(R/10));
for(const r of results) {
 const g=geometry(r.x), ideal=inspect(r.x,r.theta), zero=inspect(r.x,0);
 assert.equal(g.R.length,16);
 g.R.forEach((v,i)=>close(d(v)-d(5*r.x),20*(i+1)/17,1e-12,'distance'));
 close(g.outer,r.R_out,2e-12,'outer');
 close(ideal.energy,r.ideal,1e-14,'ideal');
 close(zero.T,r.flat,1e-14,'flat');
 close(sum(ideal.p),1,1e-14,'normalization');
 close(Math.sqrt(dot(ideal.p,g.V.map(v=>(v-ideal.V)**2))/r.shots),r.position_se,1e-15,'se');
 const plus=inspect(r.x,π/2).energy,minus=inspect(r.x,-π/2).energy;
 close(Math.atan2((minus-plus)/2,(plus+minus)/2-zero.energy),r.theta,1e-12,'theta');
 const browser=Array.from({length:32},(_,i)=>simulate(r.x,r.shots,i));
 for(const b of browser) {
   assert.equal(sum(b.counts),r.shots);
   close(b.energy,inspect(r.x,b.theta).T+dot(b.counts,g.V)/r.shots,1e-14,'sampled JS');
 }
 assert.deepEqual(browser[0],simulate(r.x,r.shots,0));
 const z=(sum(browser.map(b=>b.energy))/32-r.ideal)/(r.position_se/Math.sqrt(32));
 errors.max_z=Math.max(Math.abs(z),errors.max_z||0);
}
for (const [x,shots,seed,theta,energy,...rest] of runs) {
 const counts=rest.slice(0,16), [e0,ep,em]=rest.slice(16);
 assert.equal(sum(counts),shots);
 close(Math.atan2(em-ep,ep+em-2*e0),theta,1e-13,'fit');
 close(inspect(x,theta).T+dot(counts,geometry(x).V)/shots,energy,1e-14,'saved counts');
}
for (const x of [0,2,NaN,Infinity,-5])assert.throws(()=>geometry(x),RangeError);
for (const seed of [-1,.1,Infinity,NaN,4294967296])assert.throws(()=>simulate(2.2,256,seed),RangeError);
for (const shots of [0,-1,.1,Infinity,NaN])assert.throws(()=>simulate(2.2,shots,0),RangeError);
console.log(results.length, 'summaries and',runs.length,'runs verified',errors);
