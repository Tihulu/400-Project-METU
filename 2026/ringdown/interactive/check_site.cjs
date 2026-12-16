/* Run node interactive/check_site.cjs [path-to-HTML].
 * This exercises the real embedded script against a minimal, non-rendering DOM.
 * It checks the stored data, controls and plot arithmetic, not browser layout.
 */
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const root = path.dirname(__dirname);
const file = process.argv[2] || path.join(root,'Ringdown.html');
const html = fs.readFileSync(file,'utf8');
const [page,js] = html.split('<script>');
assert(js && !html.match(/__(DATA|APP|STYLE|CIRCUITS|OPTIMIZER|RADIAL|PAPER)__/));
assert(!page.match(/<(script|img|iframe)[^>]+src=/));
const attr = (s,k)=>s.match(new RegExp(k+'="([^"]*)"'))?.[1]||'';
let width=453;
const dom={};
class Item {
  constructor(tag=''){
    this.value=attr(tag,'value');
    this.min=attr(tag,'min');
    this.max=attr(tag,'max');
    this.dataset={};
    this.classList={toggle(){}};
    this.style={};
    this.controls=[];
    this.textContent='';
    this._html='';
  }
  querySelectorAll(s){return s==='button'?this.controls:[]}
  getBoundingClientRect(){return {width}}
  setAttribute(k,v){this[k]=v}
  get innerHTML(){return this._html}
  set innerHTML(s){
    assert.doesNotMatch(s,/NaN|undefined|Infinity/);
    this._html=s;
    for(const id of s.matchAll(/\bid="([^"]+)"/g))dom[id[1]] ||= new Item();
  }
}
for(const t of page.matchAll(/<[^<>]+\bid="([^"]+)"[^<>]*>/g)){
  const id=t[1];
  assert(!dom[id],'Duplicate '+id);
  dom[id]=new Item(t[0]);
  const children=page.slice(t.index+t[0].length).split('</div>')[0];
  if(t[0].includes('class="toggle"'))dom[id].controls=[...children.matchAll(/<button\b/g)].map(()=>new Item());
}
for(const link of page.matchAll(/href="#([^"]+)"/g))assert(dom[link[1]],link[1]);
const script=js.split('</script>')[0];
const pdf=script.match(/atob\('([^']+)'\)/);
if(pdf){
  assert(Buffer.from(pdf[1],'base64').equals(fs.readFileSync(path.join(root,'paper/Ringdown.pdf'))));
}else assert(page.includes('href="Ringdown.pdf"'));
dom.readout.value='0';
const document={getElementById(k){assert(dom[k],k);return dom[k]},documentElement:{lang:'en'},querySelectorAll(){return []}};
const scope=vm.createContext({document,window:{addEventListener(){}},location:{search:''},URL,URLSearchParams,Blob,atob});
vm.runInContext(script,scope);
const exp=vm.runInContext('D.experiment',scope);
assert.equal(exp.runs.length,240);
dom.progress.open=true;
dom.progress.ontoggle();
let checkpoints=0;
for(const r of exp.runs){
  width=r.seed%2===0?257:677;
  dom.target.controls[r.mode-220].onclick();
  dom.total.controls[Number(r.budget>97920)].onclick();
  dom.readout.value=String(r.noise);
  dom.readout.onchange();
  dom.method.value=r.method;
  dom.seed.value=String(r.seed);
  dom.seed.onchange();
  for(let i=0;i<11;i++){
    dom.step.value=i;
    dom.step.oninput();
    const pt=Object.fromEntries(exp.fields.map((k,j)=>[k,r.trace[i][j]]));
    const label=dom['monitor-number'].textContent;
    if(!i)assert.equal(label,'Before shots');
    else if(r.method==='pauli'){
      assert(label.startsWith('Ĉ = '));
      assert.equal(pt.pauli_counts.reduce((s,n)=>s+n,0),pt.eval_shots);
      assert(dom['raw-monitor'].innerHTML.includes('ZY'));
    }else{
      assert.equal(4*pt.k/pt.eval_shots,pt.cost);
      assert.equal(label,[pt.k,pt.eval_shots].map(n=>n.toLocaleString('en-US')).join(' / '));
    }
    checkpoints++;
  }
}
for(const i of [0,1,2])dom.analysis.controls[i].onclick();
for(const k of ['mode','jump','sampleMode'])for(const b of dom[k].controls)b.onclick();
for(let i=0;i<23;i++){dom.spin.value=i;dom.spin.oninput()}
for(let i=0;i<4;i++){dom.budget.value=i;dom.budget.oninput()}
for(const key of ['zero','twice','reset'])dom[key].onclick();
for(const key of ['progress-plot','bfgs-plot','wave','bar0','bar1','errors','trajectory','distribution','wins','circuit-table','gw15-f','gw25-f']){
  assert(dom[key].innerHTML.length>160,key);
}
console.log('Passed static DOM checks for '+exp.runs.length+' optimization runs, '+checkpoints+' checkpoints, and legacy controls.');
