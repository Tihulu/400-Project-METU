// SPDX-License-Identifier: AGPL-3.0-only
// CHROME=/path/to/chromium node web/source/check-budget.cjs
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
 const visit=async id=>page.goto(site+file+'.html#'+id);
 page.setDefaultTimeout(30000);
 const sel=(id,x)=>page.selectOption('#vb-'+id,String(x));
 const read=id=>page.locator('#vb-'+id).innerText();
 const input=id=>page.inputValue('#vb-'+id);
 await visit('optimizer-lab');
 assert.deepEqual(errors,[]);
 assert.match(await read('pf'),/Rotosolve/);
 assert.equal(await page.locator('#vb-pg circle').count(),66);
 await sel('pm','ideal');assert.match(await read('pf'),/SLSQP/);
 await sel('pt','.001');
 const move=async id=>{await page.locator('.vb-nav a[href="#'+id+'"]').click();await page.waitForSelector('#'+id+':visible')};
 await move('shell-errors');
 await page.evaluate(()=>{
  const el=document.querySelector('#vb-xx');
  for(let i=0;i<40;i++){
   el.value=i;el.dispatchEvent(new Event('input',{bubbles:true}));
   if(/NaN|undefined|Infinity/.test(document.querySelector('#shell-errors').innerHTML))throw Error('shell '+i);
  }
 });
 await sel('qq','5');assert.match(await read('sf'),/32/);
 await move('thermal-fit');
 for(const m of ['readout_median','fit_median'])for(const n of [3456,27648]){
  await sel('tb',n);await sel('tm',m);assert.match(await read('tinfo'),/5\/5/);
 }
 await move('readout-cost');
 for(const n of [256,1024,4096,16384]){
  await sel('ps',n);assert.equal(await page.locator('#vb-kg circle').count(),48)
 }
 await move('measurement-plan');
 assert.match(await read('zf'),/922/);assert.match(await read('zf'),/30[.,]806/);
 for(const w of [.12,.228,.60]){
  await sel('ww',w);
  for(const z of ['.90','.95','.99','.999']){
   await sel('cc',z);await page.click('#vb-use');
   const q=Math.exp(-8*Math.PI*w), log0=Math.log1p(-q)-Math.log1p(-(q**8)),s=+await input('planS');
   assert.ok(-Math.expm1(s*log0)>=+z && -Math.expm1((s-1)*log0)<+z)
  }
  for(const eps of ['.2','.1','.05','.01']){
   await sel('rel',eps);await page.click('#vb-precise');
   const s=+await input('planS'),q=Math.exp(-8*Math.PI*w),u=q/(1-q)-8*q**8/(1-q**8),v=q/(1-q)**2-64*q**8/(1-q**8)**2;
   assert.ok(Math.sqrt(v/s)/u<=+eps && Math.sqrt(v/(s-1))/u>+eps)
  }
 }
 await page.fill('#vb-mass','0');assert.ok(await page.isDisabled('#vb-download'));
 await page.fill('#vb-mass','100');await sel('ww',.228);
 await page.fill('#vb-planS','4096');assert.equal(await page.isDisabled('#vb-download'),false);
 const [dl]=await Promise.all([page.waitForEvent('download'),page.click('#vb-download')]);
 const csv=fs.readFileSync(await dl.path(),'utf8').trim().split('\n').map(l=>l.split(','));
 assert.equal(csv.length,5);assert.equal(+csv[1][csv[0].indexOf('recorded_all_vacuum')],19);assert.ok(Math.abs(+csv[1][2]-73.6725)<1e-4);
 assert.ok(csv.slice(1).every(row=>row.length===17&&row.every(x=>Number.isFinite(+x))));
 for(const action of ['reload','lang']){
  if(action==='reload')await page.reload();else await page.goto(await page.locator('#lang').getAttribute('href'));
  await page.waitForSelector('#measurement-plan:visible');
  assert.equal(await input('mass'),'100');
  assert.equal(await input('planS'),'4096');assert.equal(await input('qq'),'5');assert.equal(await input('pm'),'ideal');
 }
 await page.click('#vb-reset');assert.equal(await input('mass'),'10');
 assert.equal(await input('pm'),'sampled');
 for(const width of [1250,375,320]){
   await page.setViewportSize({width,height:820});
   for(const id of ['optimizer-lab','shell-errors','thermal-fit','readout-cost','measurement-plan']){
    await move(id);await page.waitForTimeout(70);
    const f=await page.evaluate(()=>[innerWidth,document.documentElement.scrollWidth,document.querySelector('#optimizer-lab article:not([hidden]) .vb-chart > svg').getBoundingClientRect().width]);
    assert.ok(f[1]<=f[0]+1&&f[2]>180,id+' overflow '+f);
    const widths=await page.locator('#optimizer-lab article:not([hidden]) tbody tr > td:first-child').evaluateAll(cells=>cells.map(c=>[c.clientWidth,c.scrollWidth,c.clientHeight]));
    assert.ok(widths.length>0&&widths.every(([w,s,h])=>w>=66&&s<=w+1&&h<86),id+' column '+widths);
    if(process.env.CAPTURE&&file==='index'&&((id==='optimizer-lab'&&width===1250)||(id==='measurement-plan'&&width===375)))await page.locator('#optimizer-lab').screenshot({path:process.env.CAPTURE+'/'+id+'.png'});
   }
 }
 assert.deepEqual(errors,[]);
 await page.close();
 console.log(file, '16b · 5 plots, 40 radii, 2 training budgets, 3 modes, planning, CSV, language, reload and mobile layout passed');
 }
 }finally{await browser.close();server.close()}
})().catch(err=>{console.error(err);process.exitCode=1});
