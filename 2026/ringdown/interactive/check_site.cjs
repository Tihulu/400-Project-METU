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
assert(js && !html.match(/__(DATA|APP|STYLE|CIRCUITS|OPTIMIZER|RADIAL|PAPER|COMPILED|NOISE|REPLICA|REPLICATION|STRAIN|ALLOCATION|FACTORIAL)__/));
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
  getBoundingClientRect(){return {width,left:0}}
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
dom['compiled-probe'].value='vote';
dom.readout.value='0';
dom.contrast.value='ancilla-pauli';
dom['gate-flip'].value='0.01';
dom['fit-det'].value='network';
dom['fit-size'].value='128';
dom['fit-time'].value='10.5';
const document={getElementById(k){assert(dom[k],k);return dom[k]},documentElement:{lang:'en'},querySelectorAll(){return []}};
const scope=vm.createContext({document,window:{addEventListener(){}},location:{search:''},URL,URLSearchParams,Blob,atob});
vm.runInContext(script,scope);
const exp=vm.runInContext('D.experiment',scope);
assert.equal(exp.runs.length,240);
dom.progress.open=true;
dom.progress.ontoggle();
let checkpoints=0, previousConfig=null;
for(const r of exp.runs){
  width=r.seed%2===0?257:677;
  const selectedConfig=[r.mode,r.budget,r.noise].join('/');
  if(previousConfig!==selectedConfig){
    dom.target.controls[r.mode-220].onclick();
    dom.total.controls[Number(r.budget>97920)].onclick();
    dom.readout.value=String(r.noise);
    dom.readout.onchange();
    previousConfig=selectedConfig;
  }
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

const replica=vm.runInContext('D.replication',scope);
assert.equal(Object.keys(replica.trace).length,480);
let replayed=0;
for(const i of [0,1]){
  dom['rep-mode'].controls[i].onclick();
  for(const noise of ['0','0.01']){dom['gate-flip'].value=noise; dom['gate-flip'].onchange()}
  for(const key of ['ancilla-pauli','ancilla-identity','ancilla-flip','vote-flip','ancilla-vote']){
    dom.contrast.value=key;
    dom.contrast.onchange();
    for(let s=301;s<=348;s++){
      dom['rep-seed'].value=String(s);
      dom['rep-seed'].onchange();
      for(let j=0;j<=10;j++){
        dom['rep-step'].value=String(j);
        dom['rep-step'].oninput();
        const point=replica.trace[[220+i,'vote',s].join('-')][j];
        if(j)assert(dom['vote-summary'].innerHTML.includes(point[4].toLocaleString('en-US')+' voted zeros'));
        replayed++;
      }
    }
  }
}
for(const event of dom['strain-event'].controls){
  event.onclick();
  for(const detector of dom['strain-site'].controls){
    detector.onclick();
    for(const i of [0,512,1023]){dom['strain-t'].value=i;dom['strain-t'].oninput()}
  }
}
for(const det of ['H1','L1','network'])for(const n of [64,128,256])for(const t of [6,10.5,15,20]){
  dom['fit-det'].value=det;
  dom['fit-size'].value=n;
  dom['fit-time'].value=t;
  dom['fit-time'].onchange();
  if(det==='network'&&n===128&&t===10.5)assert(dom['fit-report'].textContent.includes('248 Hz and γ = 210'));
}
console.log('Passed '+replayed+' comparisons of fresh search checkpoints, 4 detector traces, and 36 grid fits.');

const compiled=vm.runInContext('D.gate_runs',scope);
assert.equal(Object.keys(compiled.trace).length,480);
assert.equal(compiled.summary.length,24);
assert.equal(compiled.contrasts.length,40);
assert.equal(compiled.probes.length,24);
assert.equal(compiled.budget.length,6);
assert.equal(compiled.budget.reduce((s,r)=>s+r.new_shots,0),70260800);
for(const label of ['57,693','161,872'])assert(dom['compiled-budget-result'].textContent.includes(label));
for(const r of compiled.budget){
  assert(dom['compiled-budget'].innerHTML.includes(r.empirical_rms.toExponential(2)));
}
assert.equal(compiled.summary.reduce((n,r)=>n+r.total_shots,0),752025600);
let compiledVisits=0;
for(const m of [220,221]){
  dom['compiled-mode'].controls[m-220].onclick();
  for(const [ie,e] of [0,.01].entries()){
    dom['compiled-flip'].controls[ie].onclick();
    for(const [id,d] of [0,.001,.005].entries()){
      width=[242,510,721][id];
      dom['compiled-dep'].controls[id].onclick();
      assert.equal(dom['compiled-setting'].textContent,m+' · λ = '+d+' · '+(100*e)+'% bit flips');
      for(const field of ['compiled-summary','compiled-all','compiled-resources','compiled-effects','compiled-win-plot']){
        assert(dom[field].innerHTML.length>160,field);
      }
      for(const arm of ['ancilla','vote']){
        dom['compiled-probe'].value=arm;
        dom['compiled-probe'].onchange();
        if(m===221&&e===.01&&d===.001&&arm==='vote')assert(dom['compiled-match'].textContent.includes('161,872'));
        const summary=compiled.summary.find(r=>r.readout===arm&&r.mode===m&&r.dep===d&&r.flip===e);
        let wins=0;
        for(let seed=501;seed<=520;seed++){
          const seq=compiled.trace[[m,arm,d,e,seed].join('-')];
          assert.equal(seq.length,11);
          assert.equal(seq[0][4],null);
          const endpoint=seq.at(-1);
          wins+=Number(endpoint[2]<=.01&&endpoint[3]===m);
        }
        assert.equal(summary.wins,wins);
      }
      for(let seed=501;seed<=520;seed++){
        dom['compiled-seed'].value=String(seed);
        dom['compiled-seed'].onchange();
        for(let j=1;j<=10;j++){
          dom['compiled-step'].value=String(j);
          dom['compiled-step'].oninput();
          const plotted=dom['compiled-point'].innerHTML;
          for(const arm of ['ancilla','vote']){
            const pt=compiled.trace[[m,arm,d,e,seed].join('-')][j];
            assert(plotted.includes('<td>'+pt[4]+'</td>'));
            assert(plotted.includes('<td>'+(4*pt[4]/9216).toExponential(2)+'</td>'));
            assert(plotted.includes('<td>'+(pt[2]*100).toFixed(3)+'%</td>'));
            compiledVisits++;
          }
        }
      }
    }
  }
}
assert.equal(compiledVisits,4800);
console.log('Passed compiled-circuit checks for 480 runs, 4,800 monitor counts, 24 probe diagnostics, and 40 contrasts.');

const factorial=vm.runInContext('D.allocation',scope);
assert.equal(Object.keys(factorial.trace).length,320);
assert.equal(Object.keys(factorial.schedule).length,160);
assert.equal(factorial.contrasts.length,20);
assert.equal(factorial.summary.reduce((n,r)=>n+r.total_shots,0),501350400);
const sourceTable=fs.readFileSync(path.join(root,'allocation','schedule.csv'),'utf8').trim().split(/\r?\n/);
const cols=sourceTable.shift().split(',');
assert.equal(sourceTable.length,25600);
const sourceDoses={};
for(const line of sourceTable){
  const values=line.split(',');
  const read=k=>values[cols.indexOf(k)];
  const key=[read('mode'),read('encoding'),read('allocation'),+read('dep'),read('seed')].join('-');
  const raw=sourceDoses[key] ||= Array.from({length:10},()=>Array(8));
  raw[+read('step')-1][+read('direction')-1]=+read('shots');
}
let allocationVisits=0;
for(const m of [220,221]){
  dom['design-mode'].controls[m-220].onclick();
  for(const [j,gates] of [26,18,15].entries()){
    dom['encoder-pick'].controls[j].onclick();
    assert(dom['encoder-total'].textContent.includes('= '+gates+' controlled-X gates'));
    assert(dom['encoder-picture'].innerHTML.length>240);
  }
  for(const [di,d] of [0,.001].entries()){
    width=di?248:544;
    dom['design-dep'].controls[di].onclick();
    for(const [i,[encoder,policy]] of [['dense','uniform'],['dense','adaptive'],['compact','uniform'],['compact','adaptive']].entries()){
      if(i%2){
        dom['design-trial'].value=String(i);
        dom['design-trial'].onchange();
      }else dom['design-grid'].controls[i].onclick();
      const summary=factorial.summary.find(r=>r.mode===m&&r.encoding===encoder&&r.allocation===policy&&r.dep===d);
      assert(dom['design-result'].textContent.includes('in '+summary.wins+' of 20 runs'));
      assert(dom['design-grid'].controls[i]['aria-pressed']==='true');
      for(let seed=701;seed<=720;seed++){
        dom['design-seed'].value=String(seed);
        dom['design-seed'].onchange();
        const key=[m,encoder,policy,d,seed].join('-');
        const seq=factorial.trace[key];
        const unpacked=vm.runInContext('aSchedule('+i+','+seed+')',scope);
        assert.equal(JSON.stringify(unpacked),JSON.stringify(sourceDoses[key]));
        for(let step=1;step<=10;step++){
          dom['design-step'].value=String(step);
          dom['design-step'].oninput();
          const point=seq[step];
          const chart=dom['allocation-map'];
          const doses=sourceDoses[key][step-1];
          assert.equal(doses.reduce((a,b)=>a+b,0),73728);
          assert(chart['aria-label'].includes(doses.join(', ')));
          assert(dom['design-points'].innerHTML.includes('<td>'+point[4]+'</td>'));
          assert(dom['design-points'].innerHTML.includes('<td>'+(point[2]*100).toFixed(3)+'%</td>'));
          allocationVisits++;
        }
      }
      dom['allocation-map'].onclick({clientX:27+(width-88)*.45});
      assert.equal(+dom['design-step'].value,5);
    }
  }
}
assert.equal(allocationVisits,3200);
console.log('Passed 320 runs in the crossed design, 3,200 monitor readings, all 25,600 per-direction allocations, and all three encoder views.');

const geo=vm.runInContext('D.geometry',scope);
assert.equal(geo.summary.length,2);
assert.equal(geo.summary.reduce((n,r)=>n+r.total_shots,0),62668800);
for(const r of geo.summary)assert(dom['geometry-check'].innerHTML.includes(r.wins+'/20'));
console.log('Verified the independent 40-run geometry control.');
