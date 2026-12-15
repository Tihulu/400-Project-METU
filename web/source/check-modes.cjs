// SPDX-License-Identifier: AGPL-3.0-only
// CHROME=/path/to/chromium node web/source/check-modes.cjs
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

 await page.goto(site+file+'.html#diagnostics');
 const read=id=>page.locator('#mo-'+id).innerText();
 const value=async id=>parseFloat((await read(id)).replace(',','.'));
 const choose=key=>page.locator('[data-mode-source="'+key+'"]').click();
 const within=(a,b)=>assert.ok(Math.abs(a/b-1)<.0001,a+' ≠ '+b);
 assert.deepEqual(errors,[]);
 assert.ok(await page.locator('#mo-body').isVisible(),await read('status'));
 within(await value('hz'),736.725);
 within(await value('temp'),6.17026e-9);
 const flux=await value('flux');
 within(flux,2.33246e-73);
 assert.match(await read('lensing'),/1[.,]1723/);
 await page.fill('#mo-d','2000');
 within(await value('flux'),flux/4);
 within(await value('hz'),736.725);
 assert.equal(new URL(page.url()).searchParams.get('mo-d'),'2000');
 await page.fill('#mo-d','1000');
 within(await value('flux'),flux);
 await page.fill('#mo-ne','0.001');
 assert.equal(await page.locator('#mo-axis circle').count(),2);
 assert.equal(+await page.inputValue('#st-ne'),-3);
 await page.fill('#mo-ne','0.08');
 await page.fill('#mo-m','10000');
 assert.match(await read('lensing'),/70[.,]96/);
 await page.fill('#mo-m','10001');
 assert.match(await read('lensing'),/outside|dışında/i);
 await page.fill('#mo-m','0');
 assert.equal(await page.isVisible('#mo-body'),false);
 await page.click('#observations [data-star="32.7"]');
 within(await value('hz'),225.298);
 await choose('gaia');
 assert.match(await read('geometry'),/27[.,]421/);
 await choose('m87');
 assert.match(await read('geometry'),/3[.,]819/);
 within(await value('hz'),1.13342e-6);
 await choose('hundred');
 within(await value('hz'),73.6725);
 await choose('cygnus');
 within(await value('hz'),347.512);
 await choose('demo');
 for(const [shots,n] of [[256,19],[1024,1],[4096,0],[16384,0]]){
   await page.selectOption('#mo-s',String(shots));
   assert.ok((await read('count')).includes(' '+n+' / 32'),await read('count'));
   assert.equal(await page.locator('#mo-trials circle').count(),32);
 }
 await page.selectOption('#mo-w','0.6');
 assert.match(await read('count'),/32 \/ 32/);
 assert.equal(new URL(page.url()).searchParams.get('mo-w'),'0.6');
 const [download]=await Promise.all([page.waitForEvent('download'),page.click('#mo-csv')]);
 const csv=fs.readFileSync(await download.path(),'utf8').trim().split('\n');
 assert.equal(csv.length,33);
 assert.ok(csv.slice(1).every(row=>row.split(',').every(x=>x!==''&&isFinite(+x))));
 await page.selectOption('#mo-w','0.228');
 await page.selectOption('#mo-s','256');
 await page.fill('#mo-ne','0.001');
 await choose('gaia');
 for(const action of ['reload','lang']){
  if(action==='reload')await page.reload();else await page.goto(await page.locator('#lang').getAttribute('href'));
  assert.match(await read('geometry'),/27[.,]421/);
  assert.match(await read('count'),/19 \/ 32/);
  assert.equal(await page.inputValue('#mo-ne'),'0.001');
  assert.equal(+await page.inputValue('#st-suns'),32.7);
 }
 await choose('demo');
 for(const width of [1280,390,320]){
   await page.setViewportSize({width,height:840});
   await page.waitForTimeout(100);
   const area=page.locator('#diagnostics');
   assert.ok(await area.evaluate(s=>s.scrollWidth<=s.clientWidth+1),file+' overflow at '+width);
   assert.doesNotMatch(await area.innerText(),/NaN|undefined|Infinity|SUFFIX|REPO/);
   if(process.env.STELLAR_SHOTS&&width===390)await area.screenshot({path:process.env.STELLAR_SHOTS+'/'+file+'.png'});
 }
 assert.deepEqual(errors,[]);
 await page.close();
 console.log(file, 'stellar masses, flux, plasma, OGLE, geometry, Aer, CSV, language and layout passed');
 }
 } finally {await browser.close();server.close()}
})().catch(err=>{console.error(err);process.exitCode=1});
