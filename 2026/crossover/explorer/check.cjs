/* Run from any directory with node explorer/check.cjs after build_explorer.py.
   Minimal deterministic DOM harness. No network, packages or browser required. */
'use strict';
const fs=require('node:fs'),vm=require('node:vm'),path=require('node:path');
const assert=require('node:assert/strict');
const page=fs.readFileSync(path.join(__dirname,'..','Crossover.html'),'utf8');
assert(!/<(?:link|script|img|iframe)\b[^>]+(?:href|src)=|@@|@import/.test(page));
const elements=new Map();
for(const [tag,id] of page.matchAll(/<[^<>]+\bid="([^"]+)"[^<>]*>/g)){
  assert(!elements.has(id),'Duplicate '+id);
  elements.set(id,{
    id,innerHTML:'',value:(tag.match(/value="(.*?)"/)||[])[1],
    clientWidth:460,setAttribute(k,v){this[k]=v},click(){this.onclick()}
  });
}
const get=id=>{assert(elements.has(id),'Missing '+id);return elements.get(id)};
get('data').textContent=page.match(/<script id="data"[^>]*>(.*?)<\/script>/s)[1];
const db=JSON.parse(get('data').textContent);
const window={addEventListener(k,f){this[k]=f}};
vm.runInNewContext(page.match(/<script>(.*?)<\/script>/s)[1],{document:{getElementById:get},window});
const html=id=>get(id).innerHTML;
const good=()=>{
  for(const [id,o] of elements){
    assert(!/NaN|undefined|Infinity|null/.test(o.innerHTML),'Bad content in '+id);
    if(id.endsWith('Plot'))assert(o.innerHTML.includes('<svg role="img"')&&o.innerHTML.includes('</svg>'));
  }
};
const active=id=>{get(id).click();assert.equal(get(id)['aria-pressed'],'true')};
assert.equal(db.search.filter(r=>!r.shared_q2||r.policy==='fixed').reduce((n,r)=>n+r.n,0),864);
for(const mode of [220,221]){
  active('m'+mode);
  for(const metric of ['cx','depth']){
    active(metric);
    assert(html('crossing').includes(metric==='cx'?'4 → 5':'3 → 4'));
    for(const q of [2,3,4,5,6]){
      active('q'+q);
      const u=db.unreduced.find(r=>r.mode===mode&&r.q===q);
      assert(html('unreduced').includes('N = '+u.N+'.'));
      assert(html('unreduced').includes('>'+u.finite_hits+'/48<'));
      assert(html('unreduced').includes('>'+u.hits+'/48<'));
      for(const name of ['dense','sparse']){
        const circuit=db[name].find(r=>r.mode===mode&&r.q===q);
        assert(html(name+'Stats').includes('>'+circuit[metric].toLocaleString('en-US')+'</b>'));
        const anchor=db.anchors.find(r=>r.mode===mode&&r.q===q&&r.encoding===name);
        assert(html('anchors').includes(anchor.k.toLocaleString('en-US')));
      }
      for(const policy of ['fixed','per_probe']){
        active(policy);
        const row=db.search.find(r=>r.mode===mode&&r.q===q&&r.policy===policy);
        assert(html('hits').includes(row.hits+' / '+row.n));
        assert(html('runStats').includes(row.shots.toLocaleString('en-US')));
        assert(html('choice').includes('D = '+row.d));
        assert.equal(html('retries').includes('no finite'),row.hits===0);
        const c=db.classical.find(r=>r.mode===mode&&r.N===192);
        assert(Math.abs(c.median_ms*1e6/row.shots-row.ns_per_shot)<1e-12);
        for(const dur of [-400,500]){
          get('duration').value=String(dur);get('duration').oninput();
          assert.equal(html('timeVerdict').startsWith('Below'),dur<0);
          good();
        }
      }
    }
  }
  for(const [i,r] of db.classical.filter(r=>r.mode===mode).entries()){
    get('cut').value=String(i);get('cut').oninput();
    assert(html('nLabel').endsWith('= '+r.N));assert(html('rootStats').includes(r.f_hz.toFixed(6)));
    good();
  }
}
for(const width of [250,320,460,590,700]){
  for(const item of elements.values())item.clientWidth=width;
  window.resize();
  get('rootPlot').onclick({target:{dataset:{i:'0'}}});assert.equal(html('nLabel'),'N = 3');
  get('circuitPlot').onclick({target:{dataset:{q:'3'}}});assert(html('rows').endsWith('= 8'));
  get('successPlot').onclick({target:{dataset:{q:'6'}}});assert(html('rows').endsWith('= 64'));
  good();
}
console.log('PASS · 40 circuit/search combinations, 10 unreduced cases, 24 roots, timing limits, plot selections, 5 SVG widths.');
