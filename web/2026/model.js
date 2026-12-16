// SPDX-License-Identifier: AGPL-3.0-only
// Real symmetric radial operator, four-mode Ritz projection and exact two-qubit model.
const Kerr = (() => {
  const arr = (n,f) => Array.from({length:n},(_,i)=>f(i))
  const mat = (n,m,f) => arr(n,i=>arr(m,j=>f(i,j)))
  const sum = a => a.reduce((x,y)=>x+y,0)
  const dot = (a,b) => sum(a.map((x,i)=>x*b[i]))
  const mv = (a,v) => a.map(row=>dot(row,v))
  const energy = (H,v) => dot(v,mv(H,v))
  // Cyclic Jacobi rotations. Each eigenvector occupies one row of the output.
  function eigen(A) {
    const n=A.length, h=A.map(row=>row.slice()), v=mat(n,n,(i,j)=>+(i===j))
    for (let sweep=0;sweep<60;sweep++) {
      let off=0
      for(let i=0;i<n;i++) for(let j=i+1;j<n;j++){
        const d=h[i][j]
        if(Math.abs(d)<2e-15)continue
        off=Math.max(off,Math.abs(d))
        const b=(h[j][j]-h[i][i])/(2*d)
        const t=(b<0?-1:1)/(Math.abs(b)+Math.hypot(1,b))
        const c=1/Math.hypot(t,1), s=c*t
        h[i][i]-=t*d;h[j][j]+=t*d;h[i][j]=h[j][i]=0
        for(let k=0;k<n;k++){
          if(k!==i && k!==j){
            let x=h[i][k], y=h[j][k]
            h[k][i]=h[i][k]=c*x-s*y
            h[k][j]=h[j][k]=s*x+c*y
          }
          let x=v[i][k],y=v[j][k]
          v[i][k]=c*x-s*y;v[j][k]=s*x+c*y
        }
      }
      if(off===0)break
      if(sweep===59)throw Error('Jacobi convergence')
    }
    const idx=arr(n,i=>i).sort((i,j)=>h[i][i]-h[j][j])
    return {d:idx.map(i=>h[i][i]),v:idx.map(i=>v[i])}
  }
  function metric(r,a,L){
    const D=r*r-2*r+a*a, A=(r*r+a*a)**2-a*a*D
    return {D,A,w:2*a*r/A,V:r*r*D/A*(1+r*r*L*L/A),B:D*D/A}
  }
  function project(H,m){
    const n=H.length
    const basis=mat(m,n,(k,j)=>Math.sqrt(2/(n+1))*Math.sin(Math.PI*(j+1)*(k+1)/(n+1)))
    const M=basis.map(u=>mv(H,u))
    const A=mat(m,m,(i,j)=>dot(M[i],basis[j]))
    const eig=eigen(A), amps=eig.v[0]
    const state=arr(n,j=>sum(amps.map((c,k)=>c*basis[k][j])))
    return {A,basis,state,E:eig.d[0],amps}
  }
  const cache=new Map()
  function box(n,a,L) {
    const key=[n,a,L].join('/')
    if(cache.has(key))return cache.get(key)
    const h=12/(n+1), r=arr(n,j=>4+h*(j+1))
    const g=r.map(x=>metric(x,a,L))
    const b=arr(n+1,j=>metric(4+h*(j+.5),a,L).B/(h*h))
    const K=mat(n,n,(i,j)=>i===j?g[i].V+b[i]+b[i+1]:Math.abs(i-j)===1?-b[Math.max(i,j)]:0)
    const {d,v}=eigen(K)
    const root=mat(n,n,(i,j)=>sum(d.map((x,k)=>Math.sqrt(x)*v[k][i]*v[k][j])))
    const H=mat(n,n,(i,j)=>root[i][j]+(i===j?L*g[i].w:0))
    const eig=eigen(H), reduced=project(H,4)
    const result={h,r,K,H,root,grid:eig.d[0],state:eig.v[0],red:reduced,coeff:pauli(reduced.A)}
    if(cache.size>=56)cache.delete(cache.keys().next().value)
    cache.set(key,result);return result
  }
  const axes=['I','X','Y','Z']
  // Each Pauli row has one nonzero entry. Use powers of i for the complex phases.
  function product(p) {
    return arr(4,i=>{
      let j=i,k=0
      for(let x=0;x<2;x++){
        const bit=1<<(1-x), one=!!(i&bit)
        if('XY'.includes(p[x]))j^=bit
        if(p[x]==='Y')k+=one?1:3
        if(p[x]==='Z'&&one)k+=2
      }
      return {j,phase:k%4,real:[1,0,-1,0][k%4],imag:[0,1,0,-1][k%4]}
    })
  }
  const ops=Object.fromEntries(axes.flatMap(x=>axes.map(y=>[x+y,product(x+y)])))
  function pauli(A){
    return Object.fromEntries(Object.entries(ops).map(([k,op])=>[k,sum(op.map((e,i)=>e.real*A[i][e.j]))/4]))
  }
  function state(t) {
    const [a,b,c]=t.map(x=>x/2), [u,w,y]=[a,b,c].map(Math.cos),[v,x,z]=[a,b,c].map(Math.sin)
    return [w*u*y+x*v*z,w*u*z-x*v*y,x*u*y-w*v*z,x*u*z+w*v*y]
  }
  const expectation=(p,v)=>sum(ops[p].map((e,i)=>e.real*v[i]*v[e.j]))
  function optimize(A,start=[0,0,0]) {
    const t=start.slice(), steps=[]
    const f=t=>energy(A,state(t))
    steps.push({t:t.slice(),E:f(t)})
    for(let i=0;i<36;i++){
      const j=2-i%3, z=f(t), p=f(t.map((a,k)=>a+(k===j?Math.PI/2:0))),m=f(t.map((a,k)=>a-(k===j?Math.PI/2:0)))
      t[j]+=Math.atan2(m-p,p+m-2*z)
      steps.push({t:t.slice(),E:f(t),j,z,p,m})
    }
    return steps
  }
  const bases={XX:['XI','IX','XX'],ZZ:['ZI','IZ','ZZ'],XZ:['XZ'],ZX:['ZX'],YY:['YY']}
  function groups(coeff,v){
    return Object.entries(bases).map(([name,terms])=>{
      const a=expectation(name[0]+'I',v), b=expectation('I'+name[1],v), ab=expectation(name,v)
      const p=arr(4,i=>{const x=i&2?-1:1,y=i&1?-1:1;return Math.max(0,(1+x*a+y*b+x*y*ab)/4)})
      const val=arr(4,i=>sum(terms.map(k=>coeff[k]*((k[0]!=='I'&&i&2)?-1:1)*((k[1]!=='I'&&i&1)?-1:1))))
      return {name,p,val,mean:dot(p,val)}
    })
  }
  function counts(p,n,random) {
    const out=[0,0,0,0]
    for(let i=0;i<n;i++){let u=random(),k=0;while(k<3 && u>=p[k])u-=p[k++];out[k]++}
    return out
  }
  const variance=(v,p)=>{const a=dot(v,p);return dot(p,v.map(x=>(x-a)**2))}
  function sample(coeff,v,plan,total,seed){
    let s=seed>>>0
    const random=()=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s/4294967296}
    const gs=groups(coeff,v),pilot=plan==='adaptive'?120:0
    const w=gs.map(g=>{
      if(plan==='uniform')return 1
      if(plan==='range')return Math.max(...g.val)-Math.min(...g.val)
      const p=counts(g.p,24,random).map(c=>(c+.5)/26)
      return Math.sqrt(variance(g.val,p))
    })
    if(sum(w)===0)w.fill(1)
    const shares=w.map(x=>x*(total-pilot-10)/sum(w))
    const n=shares.map(x=>2+Math.floor(x))
    const frac=shares.map((x,i)=>({i,f:x%1})).sort((a,b)=>b.f-a.f)
    for(const {i} of frac.slice(0,total-pilot-sum(n)))n[i]++
    let E=coeff.II,varE=0
    gs.forEach((g,i)=>{
      g.n=n[i];g.c=counts(g.p,g.n,random);g.term=dot(g.val,g.c)/g.n
      E+=g.term;varE+=variance(g.val,g.p)/g.n
    })
    return {gs,pilot,E,sd:Math.sqrt(varE)}
  }
  return {arr,sum,dot,metric,project,box,ops,state,pauli,energy,expectation,optimize,bases,sample,groups}
})()
if(typeof module!=='undefined')module.exports=Kerr

