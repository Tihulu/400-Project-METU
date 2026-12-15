// SPDX-License-Identifier: AGPL-3.0-only
// npm install playwright, then CHROME=/path/to/chromium node web/source/lab-browser.cjs
const {chromium}=require('playwright'),assert=require('node:assert/strict'),path=require('node:path');
const root=path.join(__dirname,'..','lab');
(async()=>{
 const browser=await chromium.launch({executablePath:process.env.CHROME||undefined,args:['--disable-dev-shm-usage','--no-sandbox','--disable-gpu']})
 try{
 const errors=[];
 const page=await browser.newPage({viewport:{width:1370,height:940},reducedMotion:'reduce'})
 page.on('pageerror',err=>{errors.push(err.message);console.log(String(err).slice(0,200))});
 page.on('requestfailed',r=>errors.push(r.url().slice(0,80)));
 page.setDefaultTimeout(20000);
 for(const file of process.argv.length>2?process.argv.slice(2):[path.join(root,'tr.html'),path.join(root,'index.html')]){
 await page.goto('file://'+path.resolve(file),{waitUntil:'load',timeout:60000});
 const loc=id=>page.locator('#'+id), click=id=>loc(id).evaluate(el=>el.click());
 await page.waitForFunction(()=>document.querySelector('#sresult').textContent.length>0);
 const move=(id,v)=>loc(id).evaluate((el,n)=>{el.value=n;el.dispatchEvent(new Event('input',{bubbles:true}));el.dispatchEvent(new Event('change',{bubbles:true}))},v);
 const lang=await page.locator('html').getAttribute('lang');
 console.log('Opened',lang);
 const screen=async(id,p)=>{if(!process.env.IMAGES||lang!=='tr')return;await page.evaluate(id=>document.getElementById(id).scrollIntoView({block:'start'}),id);await page.screenshot({path:process.env.IMAGES+'/'+p+'.png'})}
 await screen('top','first');
 await move('wall',12); await move('shots',256); await page.locator('[data-mode=error]').evaluate(e=>e.click());
 await move('trial',27);await click('rerun');await click('restore');await move('cr',32);
 assert.equal(await loc('xx').inputValue(),'12');
 await click('xnear');assert.equal(await loc('radius').inputValue(),'0');
 await screen('resolution','shell');
 const stats=await page.evaluate(()=>{
 let mx=0,count=0;
 for(const [q,points] of Object.entries(window.PhysData.shell))for(const p of points)for(let k=0;k<5;k++)for(let r=0;r<8;r++){
   const h=p.fits[k][r],g=window.checkShell(p,+q,k,r);
   mx=Math.max(mx,Math.abs(g.emp-h[1]),Math.abs(g.all-h[2]),Math.abs(g.trueMean-h[0]));
   count++;
 }
 return {mx,count};
 });
 console.log('Reconstructed both readouts and fitted states',stats);assert.ok(stats.mx<1e-12&&stats.count===9600);
 const screens=await page.evaluate(()=>{
 let changes=0; const errs=[];
 function set(id,v){let a=document.getElementById(id);a.value=v;a.dispatchEvent(new Event('input',{bubbles:true}));changes++}
 function check(id){if(/NaN|Infinity|undefined/.test(document.getElementById(id).innerHTML))errs.push(id)}
 for(let q=3;q<=8;q++){
   set('xq',q); set('xx',q%2?0:39);set('xread',q%2+1);set('xsite',2**q-1);
   for(let m=0;m<5;m++){set('xm',m);set('xrep',(m+q)%8);set('xview',['grid','error','energy'][m%3]);check('resolution');check('readout')}
 }
 for(let q of [4,6,8])for(let s of [256,1024,4096]){
   set('hq',q);set('hs',s);set('hrep',q===6?-1:q);
   for(let w of [0,4,29]){set('hw',w);set('hell',w%3);set('hview',w===4?'number':'power');check('hawking')}
   for(let m of [1,1.5,2,3,5]){set('smass',m);for(let z of [1,3,5]){set('sz',z);set('sscale',m===2?'ratio':'intensity');set('sband',z===3?0:9);check('observation')}}
 }
 for(let l of [0,1,2]){set('hpl',l);set('hpw','0.30');set('hpc','narrow');set('hqft',10+2*l);set('hqw','0.60');check('hawking')}
 return {changes,errs:errs.slice(0,3)};
 });
 console.log('Sequential changes',screens);assert.deepEqual(screens.errs,[]);
 await move('xq',8);await move('xm',4);await move('xview','grid');await click('xnear'); await move('xrep',2);
 await screen('readout','counts');
 await move('xview','precision');await move('bshots',4096);await move('bround',3);
 await click('bfixed');const start=await loc('bsummary').innerText();await click('bfresh');assert.notEqual(await loc('bsummary').innerText(),start);await click('bfixed');assert.equal(await loc('bsummary').innerText(),start);
 await move('bindex',4);await screen('bchart','fresh');await move('bshots',1024);await move('bround',1);
 await move('hq',6);await move('hs',4096);await move('hview','power');await move('hell','all');await move('hrep',-1);await move('hw',4);await click('sreset');
 await screen('hspectrum','field');await screen('ssky','sky');
 assert.ok((await loc('sresult').innerText()).includes('5.2863')||(await loc('sresult').innerText()).includes('5,2863'))
 await move('szoom','near');
 await move('sband',9);
 assert.ok((await loc('sresult').innerText()).includes('MeV'));
 assert.equal(await loc('ssky').locator('circle').count(),3);
 await move('sband',0);await screen('ssky','zoom');
 await click('sfit');assert.notEqual(await loc('sf').inputValue(),'-7');
 await click('sreset');assert.equal(await loc('szoom').inputValue(),'all');await move('sobs','all');await move('sband',1);
 for(const id of ['xcsv','xcountscsv','hcsv','scsv']){
   const ev=page.waitForEvent('download');await click(id);const d=await ev;const b=await d.createReadStream();let raw='';for await(const s of b)raw+=s.toString();const lines=raw.trim().split('\n');
   assert.equal(lines.length,{xcsv:321,xcountscsv:261,hcsv:31,scsv:11}[id]);
 }
 for(const width of [320,390,800,1280]){
  await page.setViewportSize({width,height:840});await page.waitForTimeout(120);
  const x=await page.evaluate(()=>({body:document.body.scrollWidth-innerWidth,wide:[...document.querySelectorAll('section')].filter(s=>s.scrollWidth-s.offsetWidth>2).map(s=>s.id)}));
  console.log(width,x);assert.ok(x.body<=1);assert.deepEqual(x.wide,[]);
  if(width===390)await screen('resolution','phone');
 }
 await click('lang');await page.waitForFunction(l=>document.documentElement.lang!==l&&document.getElementById('sresult')?.textContent.length>0,lang);
 for(const [id,v] of [['xm','4'],['xq','8'],['xrep','2'],['sobs','all'],['sband','1'],['hq','6'],['xx','0']])assert.equal(await loc(id).inputValue(),v,id);
 console.log('Language switch, controls and four CSV downloads checked.');
 }
 assert.deepEqual(errors,[]);console.log('PASS')
 }finally{await browser.close()}
})().catch(err=>{console.error(err);process.exit(1)})