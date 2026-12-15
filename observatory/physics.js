// SPDX-License-Identifier: AGPL-3.0-only
// Source and population models. No requests, random draws or fitted sky parameters.
const Observatory = (() => {
  'use strict';
  const {PI:pi,log,log10,exp,expm1,sqrt}=Math;
  const G=6.67430e-11, c=299792458, h=6.62607015e-34, pc=3.0856775814913673e16;
  const solar=1.3271244e20/G, hMeV=h/1.602176634e-13, hb=hMeV/(2*pi);
  const H0=67400/(1e6*pc), om=.315, ol=1-om, rho=.265*3*H0**2/(8*pi*G);
  const A=hb*c**3/G, cutoff=100/(8*pi);
  const {photons,ideal,aer,ogle,radio,comptel,spi,egret}=ObservatoryData;
  const peakW=photons.reduce((a,b)=>a[1]/expm1(8*pi*a[0])>b[1]/expm1(8*pi*b[0])?a:b)[0];
  const peak=m=>({energy:peakW*A/m,frequency:peakW*A/m/hMeV,temp:h*c**3/(16*pi*pi*G*m*1.380649e-23)});
  const radioMeV=1000*hMeV;
  const windows={radio:[250*radioMeV,9180*radioMeV],spi:[.514,8],comptel:[.8,30],egret:[30,1e4]};
  const names={radio:'RAE-2',spi:'INTEGRAL/SPI',comptel:'COMPTEL',egret:'EGRET'};
  const examples={radio:3.733835021e28,spi:1e14,comptel:1.21e13,egret:2e12,star:10*solar};
  function locate(m){
    const e=peak(m).energy;
    // In a tie prefer an extragalactic comparison. At 30 MeV use EGRET.
    const options=['egret','comptel','spi','radio'].map(id=>{
      const [lo,hi]=windows[id];
      return {id,d:Math.max(0,log10(lo/e),log10(e/hi))};
    }).sort((a,b)=>a.d-b.d);
    return {match:options.filter(v=>!v.d).map(v=>v.id),nearest:options[0].id};
  }
  function bracket(grid,x){
    let l=0,r=grid.length-1;
    while(r-l>1){const mid=(l+r)>>1;if(grid[mid][0]<=x)l=mid;else r=mid;}
    return [l,(x-grid[l][0])/(grid[r][0]-grid[l][0])];
  }
  function limits(m){
    const x=log10(m/solar);
    if(x<ogle[0][0]||x>ogle.at(-1)[0])return null;
    const [i,f]=bracket(ogle,x);
    return [1,2,3].map(k=>ogle[i][k]*(ogle[i+1][k]/ogle[i][k])**f);
  }
  const logs=photons.map(([w,W])=>[log(w),log(W)]);
  function weight(w){
    if(w>2)return 27*w*w;
    if(w<photons[0][0])return photons[0][1]*(w/photons[0][0])**4;
    const [i,a]=bracket(logs,log(w));
    return exp((1-a)*logs[i][1]+a*logs[i+1][1]);
  }
  const knots=Array.from(new Set([...photons.map(d=>d[0]),...ideal.map(d=>d[0]),cutoff])).sort((a,b)=>a-b);
  const gl=[[-.8611363115940526,.3478548451374539],[-.3399810435848563,.6521451548625461],
            [.3399810435848563,.6521451548625461],[.8611363115940526,.3478548451374539]];
  const age=a=>2/(3*sqrt(ol))*Math.asinh(sqrt(ol/om)/a**1.5)/H0;
  // The quadrature is linear in occupation. Accumulate interpolation weights
  // once, then apply to 24 stored sweeps, retaining the zero-count outcomes.
  function estimate(setup,shots){
    const weights=new Float64Array(ideal.length);
    let full=0,shared=0,vqe=0;
    function put(w,norm){
      if(w>cutoff||w<=0||!(norm>0))return;
      const factor=norm*weight(w), exact=factor/expm1(8*pi*w);
      full+=exact;
      if(w<.02||w>.60)return;
      shared+=exact;
      const [i,a]=bracket(ideal,w);
      vqe+=factor*exp((1-a)*log(ideal[i][1])+a*log(ideal[i+1][1]));
      weights[i]+=factor*(1-a);
      weights[i+1]+=factor*a;
    }
    function integral(left,right,fn,extra=[]){
      if(!(left<right)||left>=cutoff)return;
      right=Math.min(right,cutoff);
      const points=knots.filter(x=>x>left&&x<right);
      points.push(...extra.filter(x=>x>left&&x<right),right);
      if(extra.length)points.sort((a,b)=>a-b);
      for(const end of points){
        const half=(end-left)/2;
        if(half>0)for(const [x,g] of gl){
          const w=left+(x+1)*half;
          put(w,g*half*fn(w));
        }
        left=end;
      }
    }
    setup(put,integral);
    if(!full)return {full:null,shared:null};
    if(!shared)return {full,shared:null};
    const trials=Array(24).fill(0);
    for(const [i,coeff] of weights.entries())if(coeff){
      const samples=aer[shots][i];
      for(let j=0;j<24;j++)trials[j]+=coeff*samples[j]/shots;
    }
    trials.sort((a,b)=>a-b);
    const quantile=p=>{
      const j=23*p, k=Math.floor(j);
      return trials[k]+(j-k)*(trials[k+1]-trials[k]);
    };
    return {full,shared,vqe,mean:trials.reduce((a,b)=>a+b)/24,p10:quantile(.1),p90:quantile(.9),trials};
  }
  const radioFit=khz=>1.38e-19*(khz/1000)**(-.76)*exp(-3.28*(khz/1000)**(-.64));
  const comFit=E=>1.05e-4*(E/5)**(-2.4);
  function points(id,s){
    if(id==='radio')return radio.map(([x,y,err])=>({x,y:y*s.beam,minus:y*err*s.beam,plus:y*err*s.beam}));
    if(id==='comptel')return comptel.map(([x,l,r,y,minus,plus])=>({x,l:x-l,r:x+r,y,minus,plus}));
    if(id==='spi')return spi.map(([l,r,y,stat,sys])=>({x:sqrt(l*r),l,r,y,minus:stat,plus:stat,sys}));
    return egret.map(([l,r,y,stat,sys])=>({x:sqrt(l*r),l,r,y,minus:Math.hypot(stat,sys*y),plus:Math.hypot(stat,sys*y),stat,sys:y*sys}));
  }
  function model(id,d,s){
    const {mass:m,dist,frac,z,shots,column}=s, b=m/A;
    if(id==='radio'){
      const nu=d.x*1000;
      // d²N/dνdt = 2Wn. Use the isotropic point-source flux at distance D.
      return estimate(put=>put(b*hMeV*nu,2*h*nu/(4*pi*(pc*dist)**2)),shots);
    }
    if(m<1e12||m>1e14)return {full:null,shared:null};
    const norm=1e-4*frac/(4*pi*m*pi*hb);
    if(id==='spi'){
      // Band-mean Galactic brightness from the assumed effective column.
      return estimate((put,integrate)=>integrate(b*d.l,b*d.r,()=>norm*column/(b*(d.r-d.l))),shots);
    }
    if(id==='comptel'){
      const start=b*d.x;
      return estimate((put,integrate)=>integrate(start,start*(1+z),
        w=>norm*rho*c/(start*H0*sqrt(om*(w/start)**3+ol))),shots);
    }
    // Integrate over w first and use the exact cosmic age interval for the
    // redshifts that can put a photon into this observed bin (further/sky.py).
    const l=b*d.l,r=b*d.r;
    return estimate((put,integrate)=>integrate(l,r*(1+z),
      w=>norm*rho*c/b*(age(Math.max(1,w/r))-age(Math.min(1+z,w/l))),[r,l*(1+z)]),shots);
  }
  function evaluate(id,d,s){
    const v=model(id,d,s);
    return {...d,...v,ratio:v.full==null?null:v.full/d.y};
  }
  function rows(id,s){return points(id,s).map(d=>evaluate(id,d,s));}
  function anchor(id,s){
    if(id==='radio'){
      const x=peak(s.mass).frequency/1000;
      if(x>=250&&x<=9180)return evaluate(id,{x,y:radioFit(x)*s.beam,fit:true},s);
    }
    if(id==='comptel')return evaluate(id,{x:5,y:comFit(5),minus:2e-5,plus:2e-5,fit:true},s);
    return null;
  }
  function mode(index,shots){
    const w=ideal[index][0];
    return {w,...estimate(put=>put(w,1/weight(w)),shots)};
  }
  return {locate,limits,rows,anchor,mode,peak,peakW,windows,names,examples,solar,radioMeV,radioFit,comFit};
})();
if(typeof module!=='undefined')module.exports=Observatory;
