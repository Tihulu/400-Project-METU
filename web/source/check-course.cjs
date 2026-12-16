// SPDX-License-Identifier: AGPL-3.0-only
// CHROME=/path/to/chromium node web/source/check-course.cjs
const assert=require('node:assert/strict'),http=require('node:http'),path=require('node:path'),fs=require('node:fs');
const {chromium}=require('playwright');
const web=path.resolve(__dirname,'..');
const server=http.createServer((req,res)=>{
 const file=path.resolve(web,'.'+new URL(req.url,'http://localhost').pathname);
 if(!file.startsWith(web+path.sep)||!fs.existsSync(file)||!fs.statSync(file).isFile()){res.writeHead(404);res.end();return}
 const type={'.css':'text/css','.js':'text/javascript','.html':'text/html;charset=utf-8','.svg':'image/svg+xml','.woff2':'font/woff2'};
 res.setHeader('content-type',type[path.extname(file)]||'application/octet-stream');fs.createReadStream(file).pipe(res);
});
(async()=>{
 const browser=await chromium.launch({executablePath:process.env.CHROME||undefined,args:['--disable-dev-shm-usage','--no-sandbox','--disable-gpu']});
 try{
 await new Promise(resolve=>server.listen(0,'127.0.0.1',resolve));
 const site='http://127.0.0.1:'+server.address().port+'/lab/';
 const errors=[];
 for(const file of ['tr','index']){
 const page=await browser.newPage({viewport:{width:1250,height:910},reducedMotion:'reduce'});
 page.on('pageerror',e=>errors.push(e.message));page.on('console',e=>{if(e.type()==='error')errors.push(e.text().slice(-180))});
 await page.goto(site+file+'.html#particle-lab');
 assert.deepEqual(errors,[]);
 const linked=await page.evaluate(()=>{
  const $=id=>document.getElementById(id);
  $('observer-distance').value=10;
  $('observer-distance').dispatchEvent(new Event('input',{bubbles:true}));
  const points=['radio','spi','comptel','egret'].map(id=>{
    document.querySelector('[data-band="'+id+'"]').click();
    const [reference,model]=Array.from($('band-values').querySelectorAll('dd')).slice(0,2).map(d=>Number(d.textContent.split(' ')[0].replace(',','.')));
    return {href:$('band-open').href,reference,model,id};
  });
  $('observer-distance').value=1;
  $('observer-distance').dispatchEvent(new Event('input',{bubbles:true}));
  return points;
 });
 const observatory=await browser.newPage();
 for(const r of linked){
   await observatory.goto(r.href);
   const values=await observatory.evaluate(()=>['reference','pred','dist'].map(id=>+document.getElementById(id).dataset.value||+document.getElementById(id).value));
   assert.ok(Math.abs(values[0]/r.reference-1)<.0001,r.id+' observed');
   assert.ok(Math.abs(values[1]/r.model-1)<.0001,r.id+' predicted');
   assert.equal(values[2],1,'10 pc on the log scale');
 }
 await observatory.close();
 const measurements=await page.evaluate(()=>{
 const $=id=>document.getElementById(id);
 function check(test,msg){if(!test)throw Error(msg)}
 const value=id=>$(id).value;
 const n=s=>+s.replace(',','.').replace('−','-');
 const close=(x,y)=>Math.abs(x-y)<=1e-6*Math.max(1e-14,Math.abs(y));
 const set=(id,v)=>{const a=$(id);a.value=v;for(const type of ['input','change'])a.dispatchEvent(new Event(type,{bubbles:true}))};
 const click=id=>$(id).click();
 const text=id=>$(id).textContent;
 const ids=[...document.querySelectorAll('[id]')].map(e=>e.id);
 check(new Set(ids).size===ids.length,'duplicate IDs');
 check([...document.querySelectorAll('a[href^="#"]')].every(a=>$(a.hash.slice(1))),'unresolved internal link');
 const steps=Array.from($('courseSteps').options,o=>o.value);
 check(steps.length===21&&steps.includes('optimizer-lab')&&steps.every(id=>$(id)),'19 steps plus 16b');
 check(!/ICON\(|ROOT_URL|_PANEL|«|»/.test(document.body.textContent),'unexpanded directive');
 const old=()=>$('audit-results').rows;
 set('audit-m',0);set('audit-r',3);
 for(const [i,y] of [Math.PI/32,Math.PI/16,Math.PI/256,Math.PI/128,Math.PI/16].entries())
  check(close(n(old()[i].cells[2].textContent),y),'M=0 row '+i);
 set('audit-dir','back');check(close(n(old()[3].cells[2].textContent),Math.PI/8*.5**36),'reverse');
 set('op-regime','ideal');check($('op-rows').rows.length===6,'optimizers');
 set('lc-q',16);check(text('lc-results').includes('65536'),'Lanczos');
 set('pur-time',4);check(/0[.,]5/.test(text('pur-value')),'partial trace');
 for(const w of [.02,.08,.12,.3,.6])for(const q of [4,6,8]){
  set('pair-w',w);set('pair-q',q);set('pair-steps',32);
  check($('pair-rows').rows.length===5&&!/NaN|undefined/.test(text('pair-results')),'pairs');
 }
 set('check-grid',1024);set('check-shots',128);check(!text('grid-values').includes('NaN'),'grid');
 const m=[.51099895069,938.27208943,939.56542194,105.6583755];
 for(const x of [1.01,1.1,2,4.7,30]){
  set('pt-r',x);
  const a=Math.sqrt(1-1/x);
  for(const [i,mass] of m.entries()){
    const data=Array.from($('mass-rows').rows[i].cells).slice(1).map(e=>n(e.textContent));
    check(data.every((v,k)=>close(v,[mass,a*mass,mass/a,mass][k])),'redshift at '+x);
  }
  check($('set-wall').disabled===(x<1.1||x>5),'shell handoff bounds');
 }
 set('pt-r','1');check($('same-valid').hidden&&$('qp-active').hidden,'invalid radius');
 set('pt-r',2);
 for(const particle of ['electron','proton','neutron','muon','photon','custom']){
  set('pt-particle',particle); click('pt-drop');check(text('pt-H').length>0&&!$('same-valid').hidden,'infall '+particle);
 }
 click('pt-reset');set('pt-particle','proton');
 click('pt-rest');const H=text('pt-H'),loc=text('pt-loc');
 click('pt-drop');check(H!==text('pt-H')&&loc===text('pt-H'),'energy conservation');
 const original=text('pt-H');
 for(const u of ['radius','gap','proper','ratio']){
   set('pt-unit',u);set('pt-r',value('pt-r'));check(text('pt-H')===original,'distance conversion');
 }
 click('set-wall');check(value('wall')==='9'&&value('radius')==='9'&&value('xx')==='9'&&value('dx')==='9','shell handoff');
 set('xx',39);click('use-wall');check(n(value('pt-r'))===5,'reverse handoff');
 set('qp-k',1);set('qp-shots',4096);click('qp-next');check(text('qp-mean').includes('eV'),'packet');
 set('pt-mass','primordial');click('pt-transfer');check(+value('sk-mass')===2e12,'source handoff');
 const flux=()=>n(text('detector-value').split(' = ')[2].split(' ')[0]);
 for(const id of ['radio','spi','comptel','egret']){
  document.querySelector('[data-band="'+id+'"]').click();
  check($('band-values').children.length===6&&!/NaN|undefined/.test(text('band-values')),'observation '+id);
  check(new URL($('band-open').href).pathname.includes('/observatory/'),'observatory path');
  if(id==='radio'){
    const radio=()=>n($('band-values').querySelectorAll('dd')[1].textContent);
    const atOne=radio();click('double-d');check(Math.abs(atOne/radio()-4)<.001,'radio flux');
    check(text('lab-lens').includes('f₉₅')&&new URL($('band-open').href).searchParams.get('dist')==='2','OGLE and distance');
    click('half-d');
  }
 }
 const before=flux(),egret=text('sk-observed'),model=text('sk-pred');
 click('double-d');check(Math.abs(before/flux()-4)<.00004,'inverse square');
 check(egret===text('sk-observed')&&model===text('sk-pred'),'independent detector');
 click('sk-star');check($('from-sky').disabled,'outside mass grid');
 set('observer-unit','km');set('observer-distance',1);check(text('detector-value')==='—','far field guard');
 set('observer-unit','pc');set('observer-distance',3);
 set('smass',3);set('sband',4);set('sz',3);set('sobs','all');click('to-sky');
 check(+value('sk-mass')===3e12&&value('sk-fit')==='all'&&value('sk-bin')==='4'&&value('sk-z')==='3','to continuous');
 set('sk-mass',1.5e12);set('sk-bin',7);click('from-sky');
 check(value('smass')==='1.5'&&value('sband')==='7','to records');
 set('qsky-w',.3);set('qsky-shots',1024);click('qsky-next');
 check(text('qsky-mean').length>0,'quantum mode');
 set('pt-mass','stellar');set('pt-r',2.4);set('xq',6);
 return Object.fromEntries(['pt-mode','pt-r','pt-particle','qp-k','qp-seed','sk-mass','sk-bin','qsky-w','qsky-seed','observer-distance','audit-m','audit-dir','xq','sband','pair-q','lc-q'].map(id=>[id,value(id).replace(',','.')]));
 });
 for(const action of ['reload','lang']){
  if(action==='reload')await page.reload();else await page.goto(await page.locator('#lang').getAttribute('href'));
  for(const [id,value] of Object.entries(measurements)){
   const actual=(await page.locator('#'+id).inputValue()).replace(',','.');
   assert.ok(value===actual||Number(value)===Number(actual),id+' on '+action+' expected '+value+' got '+actual);
  }
 }
 for(const width of [320,390,800,1280]){
  await page.setViewportSize({width,height:900});
  await page.evaluate(()=>document.querySelectorAll('details').forEach(e=>e.open=true));
  await page.waitForTimeout(140);
  assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth-innerWidth),0,'page width '+width);
 }
 assert.deepEqual(errors,[]);await page.close();
 console.log(file,'19 steps plus 16b, 5 targets, particles, shell, field, detector, EGRET, reload and language switch passed');
 }
 }finally{await browser.close();server.close()}
})().catch(err=>{console.error(err);process.exitCode=1});
