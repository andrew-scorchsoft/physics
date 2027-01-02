
function D(x,d=0){return [x,d]}const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],mul=(a,b)=>[a[0]*b[0],a[0]*b[1]+a[1]*b[0]],div=(a,b)=>[a[0]/b[0],(a[1]*b[0]-a[0]*b[1])/(b[0]*b[0])]; 
function M(A,B){return [add(mul(A[0],B[0]),mul(A[1],B[2])),add(mul(A[0],B[1]),mul(A[1],B[3])),add(mul(A[2],B[0]),mul(A[3],B[2])),add(mul(A[2],B[1]),mul(A[3],B[3]))]}
const mat=a=>a.map(x=>D(x)),inv=A=>[A[3],mul(D(-1),A[1]),mul(D(-1),A[2]),A[0]],delta=(a,b)=>sub(mul(a[0],b[1]),mul(a[1],b[0]));
function edge(a,i,xn){
 const x=D(xn,1),R=(4*a*a+1)/(a*(4*a*a-1)),d=1/(a*(4*a*a-1)),x0=16*a*a/(4*a*a+1)**2,s=mul(D(d/(1-2*x0)),sub(D(1),mul(D(2),x)));
 const rads=[mul(D(R),x),mul(D(R),mul(x,sub(D(1),x))),mul(D(R),sub(D(1),x)),D(R)];
 const bs=[add(D(R/2),s),sub(mul(D(R/2),sub(mul(D(2),x),D(1))),s),add(D(-R/2),s),sub(D(-R/2),s)];
 let qm=[D(0),x,D(1),D(0)].map((z,j)=>[add(rads[j],mul(z,bs[j])),z,bs[j],D(1)]);
 qm[3]=M(mat([0,1,-1,0]),qm[3]); // inverse u=-1/z
 const f1=mat([2,0,1,2*a]),f2=mat([1,2*a,-1,2*a]),f3=mat([1,-2*a,2,0]),S=mat([0,-1,1,0]);
 const G=M(M(qm[0],S),inv(f2));
 let ms=[]; ms[i]=M(G,f3);ms[(i+1)%5]=M(G,f1); for(let j=1;j<4;j++)ms[(i+1+j)%5]=qm[j];
 let h=ms.map(m=>[m[1],m[3]]);let A=h[0],B=h[1],C=h[3];
 let Bc=delta(B,C),Ba=delta(B,A);
 const N=[mul(A[1],Bc),mul(mul(D(-1),A[0]),Bc),mul(C[1],Ba),mul(mul(D(-1),C[0]),Ba)];
 let mm=ms.map(m=>M(N,m)),t=div(mm[4][1],mm[4][3]),r=div(mm[2][1],mm[2][3]); 
 let as=div(sub(mul(mm[0][0],mm[0][3]),mul(mm[0][1],mm[0][2])),mul(mm[0][3],mm[0][3]));
 return {r,t,as,primitive:t[0]*as[1]/as[0]/16, maps:ms,N,qm,G,x0}
}
function integrate(f,a,b,eps=1e-8){let fa=f(a),fb=f(b),mid=(a+b)/2,fm=f(mid),S=(b-a)*(fa+4*fm+fb)/6; function rec(a,b,fa,fb,fm,S,e,n){let m=(a+b)/2,l=(a+m)/2,r=(m+b)/2,fl=f(l),fr=f(r),Sl=(m-a)*(fa+4*fl+fm)/6,Sr=(b-m)*(fm+4*fr+fb)/6;if(n<=0||Math.abs(Sl+Sr-S)<=15*e)return Sl+Sr+(Sl+Sr-S)/15;return rec(a,m,fa,fm,fl,Sl,e/2,n-1)+rec(m,b,fm,fb,fr,Sr,e/2,n-1)}return rec(a,b,fa,fb,fm,S,eps,18)}

const Ndim=32;
function A(x,mask=0){let a=new Float64Array(Ndim);a[mask]=x;return a}
function plus(a,b){let c=new Float64Array(Ndim);for(let i=0;i<Ndim;i++)c[i]=a[i]+b[i];return c}
function times(a,b){let c=new Float64Array(Ndim);for(let i=0;i<Ndim;i++)if(a[i])for(let j=0;j<Ndim;j++)if(b[j]&&!(i&j))c[i|j]+=a[i]*b[j];return c}
const sm=(a,s)=>a.map(x=>x*s),minus=(a,b)=>plus(a,sm(b,-1));
function invv(a){let c=A(1/a[0]),b=sm(minus(a,A(a[0])),-1/a[0]),p=A(1);for(let k=1;k<=5;k++){p=times(p,b);c=plus(c,sm(p,1/a[0]))}return c}
function power(a,n){if(n<0)return power(invv(a),-n);let v=A(1);for(let i=0;i<n;i++)v=times(a,v);return v}
// Actual D (gh3), spectator Y (gh0), W, Wbar, gauge Y (gh0).
// Literal ordered ghosts: c c' eta ; c xi' ; W ; Wbar ; c xi'.
// Overall φ/matter regroup sign - for every stage; included here.
function ghostVertical(x,z,u,v,r,p,q,P,Q,which,fused){
  if(fused===2&&which==='v')return 0;
  let xp=plus(A(x),A(1,1)),zp=plus(A(z),A(1,2)),rp=plus(A(r),A(1,4));
  let a1=plus(A(p),A(2,8)),d1=plus(A(p),A(1,8)),b1=plus(A(p),A(1,8));
  let a2=plus(A(q),A(2,16)),d2=plus(A(q),A(1,16)),b2=plus(A(q),A(1,16));
  let phi=[[A(z),-2],[A(u),fused>=1?1:-1],[A(v),fused>=2?1:-1],[A(r),-2]];
  if(fused===0)phi.push([d1,2],[d2,2]);
  if(fused===1)phi.push([d1,2]);
  let F=A(1);for(let i=0;i<phi.length;i++)for(let j=i+1;j<phi.length;j++)F=times(F,power(minus(phi[i][0],phi[j][0]),-phi[i][1]*phi[j][1]));
  let g=[['c',A(x)],['c',xp],['eta',A(x)],['c',A(z)],['xi',zp],[fused>=1?'eta':'c',A(u)],[fused===2?'eta':'c',A(v)],['c',A(r)],['xi',rp]];
  if(fused===0)g.push(['eta',a1],['b',b1],['eta',a2],['b',b2]);
  if(fused===1)g.push(['eta',a1],['b',b1]);
  g.push(['b',A(0)],['xi',A(P)]);
  let j={v:6,r:7,rad:1}[which],base=g.length-2;
  const sgn=-((-1)**(base-j-1));
  g=g.filter((o,k)=>k!==j&&k!==base);
  let GD=ghostWickDiff(g,Q),H=times(F,GD);
  let mask=(which==='rad'?6:7)+(fused===0?24:fused===1?8:0);
  // Both local PCO coefficient signs multiply +1/16; literal φ/matter permutation -.
  return -H[mask]*sgn/(16*(u-v));
}
function verticalFull(x,z,u,v,r,p,q,P,Q,which){return ghostVertical(x,z,u,v,r,p,q,P,Q,which,0)}
function verticalFused(x,z,u,v,r,q,P,Q,which,numFused){return ghostVertical(x,z,u,v,r,q,0,P,Q,which,numFused)}
function ghostWickDiff(g,Q){
 let c=[],b=[],eta=[],xi=[],sign=1;const rank={'c':0,'b':1,'eta':2,'xi':3};
 for(let i=0;i<g.length;i++){let typ=g[i][0];if(typ==='c')c.push(g[i][1]);if(typ==='b')b.push(g[i][1]);if(typ==='eta')eta.push(g[i][1]);if(typ==='xi')xi.push(g[i][1]);for(let j=0;j<i;j++)if(rank[g[j][0]]>rank[typ])sign=-sign}
 if(c.length!==b.length+3||eta.length!==xi.length)return A(0);
 let B=A(sign);
 for(let i=0;i<c.length;i++){for(let j=i+1;j<c.length;j++)B=times(B,minus(c[i],c[j]));for(let j=0;j<b.length;j++)B=times(B,invv(minus(c[i],b[j])))}
 for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)B=times(B,minus(b[i],b[j]));
 let n=eta.length,mat=eta.map(e=>xi.map((x,j)=>j===n-1?minus(invv(minus(e,x)),invv(minus(e,A(Q)))):invv(minus(e,x))));
 function det(M){if(M.length===0)return A(1);if(M.length===1)return M[0][0];let val=A(0);for(let j=0;j<M.length;j++){let m=M.slice(1).map(row=>row.filter((_,k)=>k!==j));val=plus(val,sm(times(M[0][j],det(m)),(-1)**j))}return val}
 return times(B,sm(det(mat),(-1)**(n*(n-1)/2)));
}
function fastWick(g){
 let c=[],b=[],eta=[],xi=[],sign=1;for(let i=0;i<g.length;i++){let typ=g[i][0];if(typ==='c')c.push(g[i][1]);if(typ==='b')b.push(g[i][1]);if(typ==='eta')eta.push(g[i][1]);if(typ==='xi')xi.push(g[i][1]);
  const rank={'c':0,'b':1,'eta':2,'xi':3};
  for(let j=0;j<i;j++)if(rank[g[j][0]]>rank[typ])sign=-sign;
 }
 if(c.length!==b.length+3||eta.length!==xi.length)return A(0);
 let F=A(sign);for(let i=0;i<c.length;i++){for(let j=i+1;j<c.length;j++)F=times(F,minus(c[i],c[j]));for(let j=0;j<b.length;j++)F=times(F,invv(minus(c[i],b[j])))}
 for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)F=times(F,minus(b[i],b[j]));
 for(let i=0;i<eta.length;i++){for(let j=i+1;j<eta.length;j++)F=times(F,minus(eta[i],eta[j]));for(let j=0;j<xi.length;j++)F=times(F,invv(minus(eta[i],xi[j])))}
 for(let i=0;i<xi.length;i++)for(let j=i+1;j<xi.length;j++)F=times(F,minus(xi[i],xi[j]));
 return F;
}

function applyM(Mm,p){return div(add(mul(Mm[0],D(p)),Mm[1]),add(mul(Mm[2],D(p)),Mm[3]))}
function cyclicPair(x,k){let y=k%2?1-x:x,ps=[-1,2];for(let j=0;j<k;j++){ps=ps.map(p=>1-y/p);y=1-y}return ps}
function edgeV(a,i,xn,lambda=1/(16*a**4),reverse=false,choiceOnly=null){
 let e=edge(a,i,xn),Nn=M(mat([1,0,lambda,1]),e.N),pmap=M(Nn,e.G);
 let normal=p=>div(p,add(D(1),mul(D(lambda),p))),r=normal(e.r),v=normal(e.t),as=e.as;
 let x=0,z=1/(1+lambda),u=1/lambda,rr=r[0],vv=v[0];
 let total=0,items=0;
 for(let k=0;k<4;k++)for(let c of [.5,2,-1]){
  if(choiceOnly && (k!==choiceOnly[0]||c!==choiceOnly[1]))continue;
  let p=cyclicPair(xn,k).map(p=>applyM(Nn,p)[0]),hh=applyM(pmap,c)[0];
  if(reverse){p=[hh,p[1],p[0]]} // swap assignment, stage formulas order same
  else p.push(hh);
  let val=0;
  for(let [w,base] of [['r',r[1]],['v',v[1]],['rad',as[1]/as[0]]]){
   let a1=verticalFull(x,z,u,vv,rr,p[1],p[2],p[0],u,w);
   let a2=verticalFused(x,z,u,vv,rr,p[2],p[1],vv,w,1);
   let a3=verticalFused(x,z,u,vv,rr,0,p[2],rr,w,2);
   val+=base*(a1+a2+a3);
  }
  total+=val;items++;
 }
 return total/items;
}
function gaussLegendre(n,f,a,b){let sum=0;for(let i=1;i<=n;i++){let z=Math.cos(Math.PI*(i-.25)/(n+.5));for(let it=0;it<12;it++){let p=1,pp=0;for(let j=1;j<=n;j++){let p0=pp;pp=p;p=((2*j-1)*z*pp-(j-1)*p0)/j}let dp=n*(z*p-pp)/(z*z-1),dz=p/dp;z-=dz;if(Math.abs(dz)<1e-15)break}let p=1,pp=0;for(let j=1;j<=n;j++){let p0=pp;pp=p;p=((2*j-1)*z*pp-(j-1)*p0)/j}let dp=n*(z*p-pp)/(z*z-1),w=2/((1-z*z)*dp*dp);sum+=w*f((a+b)/2+(b-a)*z/2)}return sum*(b-a)/2}

function fastWickDiff(g,Q){
 let c=[],b=[],eta=[],xi=[],sign=1;const rank={'c':0,'b':1,'eta':2,'xi':3};
 for(let i=0;i<g.length;i++){let typ=g[i][0];if(typ==='c')c.push(g[i][1]);if(typ==='b')b.push(g[i][1]);if(typ==='eta')eta.push(g[i][1]);if(typ==='xi')xi.push(g[i][1]);for(let j=0;j<i;j++)if(rank[g[j][0]]>rank[typ])sign=-sign}
 if(c.length!==b.length+3||eta.length!==2||xi.length!==2)return A(0);
 let F=A(sign);for(let i=0;i<c.length;i++){for(let j=i+1;j<c.length;j++)F=times(F,minus(c[i],c[j]));for(let j=0;j<b.length;j++)F=times(F,invv(minus(c[i],b[j])))}
 for(let i=0;i<b.length;i++)for(let j=i+1;j<b.length;j++)F=times(F,minus(b[i],b[j]));
 let [p,q]=eta,[r,P]=xi,dd=minus(P,A(Q));
 let a=times(invv(minus(q,r)),times(invv(minus(p,P)),invv(minus(p,A(Q)))));
 let b0=times(invv(minus(p,r)),times(invv(minus(q,P)),invv(minus(q,A(Q)))));
 return times(F,times(dd,minus(a,b0)))
}

function directQuart(a,q,side){
 const f1=mat([2,0,1,2*a]),f2=mat([1,2*a,-1,2*a]),f3=mat([1,-2*a,2,0]),S=[D(0),mul(D(-1),q),D(1),D(0)];
 const G=M(M(f2,S),inv(f2)),z4=div(G[0],G[2]),T=[D(1),mul(D(-1),z4),D(1),D(0)];
 let maps=[M(M(T,G),f3),M(M(T,G),f1),M(T,f3),M(T,f1)],x=div(maps[1][1],maps[1][3]);
 let pc=[];
 for(let p of [.5,2,-1])for(let pp of [.5,2,-1])pc.push([applyM(T,p),applyM(M(T,G),pp)]);
 if(side==='R'){let C=[D(1),mul(D(-1),x),D(1),D(0)];maps=maps.map(z=>M(C,z));maps=maps.slice(1).concat(maps.slice(0,1));pc=pc.map(p=>p.map(z=>div(sub(z,x),z)));x=sub(D(1),x)}
 return {maps,pc,x};
}
function middleQuart(a,xn){
 let e=edge(a,0,xn);return {maps:e.qm,pc:Array.from({length:4},(_,k)=>cyclicPair(xn,k).map(p=>D(p))),x:D(xn,1)};
}
function outer(a,i,parent,qc){
 const f1=mat([2,0,1,2*a]),f2=mat([1,2*a,-1,2*a]),f3=mat([1,-2*a,2,0]),S=mat([0,-qc,1,0]);
 const G=M(M(parent.maps[0],S),inv(f2));
 let ms=[];ms[i]=M(G,f3);ms[(i+1)%5]=M(G,f1);
 for(let j=1;j<4;j++)ms[(i+1+j)%5]=parent.maps[j];
 let h=ms.map(m=>[m[1],m[3]]),A=h[0],B=h[1],C=h[3],Bc=delta(B,C),Ba=delta(B,A);
 let N=[mul(A[1],Bc),mul(mul(D(-1),A[0]),Bc),mul(C[1],Ba),mul(mul(D(-1),C[0]),Ba)];
 let mm=ms.map(m=>M(N,m)),t=div(mm[4][1],mm[4][3]),r=div(mm[2][1],mm[2][3]),as=div(sub(mul(mm[0][0],mm[0][3]),mul(mm[0][1],mm[0][2])),mul(mm[0][3],mm[0][3]));
 return {r,t,as,N,G,ms,pc:parent.pc,primitive:t[0]*as[1]/as[0]/16}
}
function outerV(a,i,e,lambda,reverse=false){
 let Nn=M(mat([1,0,lambda,1]),e.N),pmap=M(Nn,e.G),normal=p=>div(p,add(D(1),mul(D(lambda),p))),r=normal(e.r),v=normal(e.t),as=e.as;
 let x=0,z=1/(1+lambda),u=1/lambda,rr=r[0],vv=v[0],total=0,items=0;
 for(let pp of e.pc)for(let c of [.5,2,-1]){
   let p=pp.map(z=>div(add(mul(Nn[0],z),Nn[1]),add(mul(Nn[2],z),Nn[3]))[0]),hh=applyM(pmap,c)[0];
   if(reverse)p=[hh,p[1],p[0]];else p.push(hh);
   let val=0;for(let [w,base] of [['r',r[1]],['v',v[1]],['rad',as[1]/as[0]]]){
    let a1=verticalFull(x,z,u,vv,rr,p[1],p[2],p[0],u,w),a2=verticalFused(x,z,u,vv,rr,p[2],p[1],vv,w,1),a3=verticalFused(x,z,u,vv,rr,0,p[2],rr,w,2);
    val+=base*(a1+a2+a3);
   }total+=val;items++;
 }
 return total/items
}
function bestLambda(e,variant=0){
 const base=Math.max(1,Math.abs(e.r[0]),Math.abs(e.t[0]));
 let ps=e.pc.flat().map(p=>div(add(mul(e.N[0],p),e.N[1]),add(mul(e.N[2],p),e.N[3]))[0]);
 for(let p of [.5,2,-1])ps.push(applyM(M(e.N,e.G),p)[0]);
 let best=1/(2*base),score=-1;
 ps.push(e.r[0],e.t[0],1);let factors=variant?[.15,.35,.55,.75]:[.2,.4,.6,.8];
 for(let fac of factors)for(let s of [-1,1]){let lam=fac*s/base,ss=ps.reduce((m,p)=>Math.min(m,Math.abs(1+lam*p)/(1+Math.abs(lam*p))),1);if(ss>score){score=ss;best=lam}}
 return best;
}
function truncStable(a,T,n,variant=0,print=false){
 let qc=Math.exp(-T),x0=16*a*a/(4*a*a+1)**2,total=0,arr=[];
 for(let i=0;i<5;i++){
  function comp(e){let l=bestLambda(e,variant);return -outerZeroV(a,i,e,l,!!variant)}
  let Mv=gaussLegendre(n,u=>{let x=x0+(1-2*x0)*Math.sin(Math.PI*u/2)**2,dx=(1-2*x0)*Math.PI/2*Math.sin(Math.PI*u);return dx*comp(outer(a,i,middleQuart(a,x),qc))},0,1),
  Lv=-gaussLegendre(n,t=>comp(outer(a,i,directQuart(a,D(Math.exp(-t),-Math.exp(-t)),'L'),qc)),0,T),
  Rv=gaussLegendre(n,t=>comp(outer(a,i,directQuart(a,D(Math.exp(-t),-Math.exp(-t)),'R'),qc)),0,T),
  sum=Mv+Lv+Rv;arr.push({i,Mv,Lv,Rv,sum});total+=sum;if(print)console.log(arr[arr.length-1])
 }return {a,T,n,variant,total,arr};
}
function VFour(p,q,x) {
 let N=-(p**3)*q**2+p**3*q*x*x+p**3*q*x-p**3*x*x-p*p*q**3-2*p*p*q*q*x*x+4*p*p*q*q*x+2*p*p*q*q-2*p*p*q*x*x-3*p*p*q*x+2*p*p*x*x+p*q**3*x*x+p*q**3*x-2*p*q*q*x*x-3*p*q*q*x+2*p*q*x**3+2*p*q*x*x-p*x**3-(q**3)*x*x+2*q*q*x*x-q*x**3;
 return -N/(4*p*q*x*(p-q)**2*(x-1))
}
function weighted(par){let V=par.pc.reduce((s,[p,q])=>s+VFour(p[0],q[0],par.x[0]),0)/par.pc.length;
 let m=par.maps[0],a=div(sub(mul(m[0],m[3]),mul(m[1],m[2])),mul(m[3],m[3]));
 return [V,(V+.125)*a[1]/a[0]]
}
function WA(a,T,n){let x0=16*a*a/(4*a*a+1)**2,m=-gaussLegendre(n,x=>weighted(middleQuart(a,x))[1],x0,1-x0),
 l=gaussLegendre(n,t=>weighted(directQuart(a,D(Math.exp(-t),-Math.exp(-t)),'L'))[1],0,T),
 r=-gaussLegendre(n,t=>weighted(directQuart(a,D(Math.exp(-t),-Math.exp(-t)),'R'))[1],0,T);
 return [a,T,n,l,m,r,l+m+r]
}



function afterGauge(x,z,u,v,r,q,P,Q,which,stage){
 if(which==='r')return 0;
 let xp=plus(A(x),A(1,1)),zp=plus(A(z),A(1,2));
 let a1=plus(A(q),A(2,8)),d1=plus(A(q),A(1,8)),b1=plus(A(q),A(1,8));
 let phi=stage===1?[[A(z),-2],[A(u),-1],[A(v),-1],[d1,2]]:[[A(u),-1],[A(v),-1]];
 let F=A(1);for(let i=0;i<phi.length;i++)for(let j=i+1;j<phi.length;j++)F=times(F,power(minus(phi[i][0],phi[j][0]),-phi[i][1]*phi[j][1]));
 let g=[['c',A(x)],['c',xp],['eta',A(x)]];
 if(stage===1)g.push(['c',A(z)],['xi',zp]);
 g.push(['c',A(u)],['c',A(v)]);
 if(stage===1)g.push(['eta',a1],['b',b1]);
 g.push(['b',A(0)],['xi',A(P)]);
 let j=which==='rad'?1:stage===1?6:4,base=g.length-2;
 const sgn=-((-1)**(base-j-1));g=g.filter((o,k)=>k!==j&&k!==base);
 let GD=ghostWickDiff(g,Q),H=times(F,GD);
 let mask=(which==='rad'?0:1)+(stage===1?10:0);
 return H[mask]*sgn*(stage===1?1:-1)/(16*(u-v));
}
function outerZeroV(a,i,e,lambda,reverse=false){
 let Nn=M(mat([1,0,lambda,1]),e.N),pmap=M(Nn,e.G),normal=p=>div(p,add(D(1),mul(D(lambda),p))),r=normal(e.r),v=normal(e.t),as=e.as;
 let x=0,z=1/(1+lambda),u=1/lambda,rr=r[0],vv=v[0],total=0,items=0;
 for(let pp of e.pc)for(let c of [.5,2,-1]){
   let p=pp.map(z=>div(add(mul(Nn[0],z),Nn[1]),add(mul(Nn[2],z),Nn[3]))[0]),hh=applyM(pmap,c)[0];
   if(reverse)p=[hh,p[1],p[0]];else p.push(hh);
   let val=0;for(let [w,base] of [['r',r[1]],['v',v[1]],['rad',as[1]/as[0]]]){
    let a1=verticalFull(x,z,u,vv,rr,p[1],p[2],p[0],rr,w),a2=afterGauge(x,z,u,vv,rr,p[2],p[1],z,w,1),a3=afterGauge(x,z,u,vv,rr,0,p[2],u,w,2);
    val+=base*(a1+a2+a3);
   }total+=val;items++;
 }
 return total/items
}
function WFour(p,q,x){return (p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)}
function par1(a,x){let p=middleQuart(a,x);let W=p.pc.reduce((s,[p1,p2])=>s+WFour(p1[0],p2[0],x),0)/p.pc.length;let V=p.pc.reduce((s,[p1,p2])=>s+VFour(p1[0],p2[0],x),0)/p.pc.length;return {V,W,L:V/x+W}}

function outerOpp(a,i,parent,qc,OPP2=false){
 const f1=mat([2,0,1,2*a]),f2=mat([1,2*a,-1,2*a]),f3=mat([1,-2*a,2,0]),S=mat([0,-qc,1,0]);
 const G=M(M(parent.maps[0],S),inv(f2));
 let ms=[];ms[i]=M(G,f3);ms[(i+1)%5]=M(G,f1);
 for(let j=1;j<4;j++)ms[(i+1+j)%5]=parent.maps[j];
 let h=ms.map(m=>[m[1],m[3]]),A=h[0],B=h[4],C=h[OPP2?2:1],Bc=delta(B,C),Ba=delta(B,A);
 let N=[mul(A[1],Bc),mul(mul(D(-1),A[0]),Bc),mul(C[1],Ba),mul(mul(D(-1),C[0]),Ba)];
 N=[mul(D(-1),N[0]),mul(D(-1),N[1]),N[2],N[3]];let mm=ms.map(m=>M(N,m)),t=div(mm[OPP2?3:2][1],mm[OPP2?3:2][3]),r=div(mm[OPP2?1:3][1],mm[OPP2?1:3][3]),as=div(sub(mul(mm[0][0],mm[0][3]),mul(mm[0][1],mm[0][2])),mul(mm[0][3],mm[0][3]));
 return {r,t,as,N,G,ms,pc:parent.pc,primitive:t[0]*as[1]/as[0]/16}
}
function outerOppV(a,i,e,lambda,reverse=false){
 let Nn=M(mat([1,0,lambda,1]),e.N),pmap=M(Nn,e.G),normal=p=>div(p,add(D(1),mul(D(lambda),p))),r=normal(e.r),v=normal(e.t),as=e.as;
 let x=0,z=-1/(1-lambda),u=1/lambda,rr=r[0],vv=v[0],total=0,items=0;
 for(let pp of e.pc)for(let c of [.5,2,-1]){
   let p=pp.map(z=>div(add(mul(Nn[0],z),Nn[1]),add(mul(Nn[2],z),Nn[3]))[0]),hh=applyM(pmap,c)[0];
   if(reverse)p=[hh,p[1],p[0]];else p.push(hh);
   let val=0;for(let [w,base] of [['r',r[1]],['v',v[1]],['rad',as[1]/as[0]]]){
    let a1=verticalFull(x,z,u,vv,rr,p[1],p[2],p[0],rr,w),a2=afterGauge(x,z,u,vv,rr,p[2],p[1],z,w,1),a3=afterGauge(x,z,u,vv,rr,0,p[2],vv,w,2);
    val+=base*(a1+a2+a3);
   }total+=val;items++;
 }
 return total/items
}

function outerOrig2(a,i,parent,qc){
 const f1=mat([2,0,1,2*a]),f2=mat([1,2*a,-1,2*a]),f3=mat([1,-2*a,2,0]),S=mat([0,-qc,1,0]);
 const G=M(M(parent.maps[0],S),inv(f2));
 let ms=[];ms[i]=M(G,f3);ms[(i+1)%5]=M(G,f1);
 for(let j=1;j<4;j++)ms[(i+1+j)%5]=parent.maps[j];
 let h=ms.map(m=>[m[1],m[3]]),A=h[0],B=h[1],C=h[2],Bc=delta(B,C),Ba=delta(B,A);
 let N=[mul(A[1],Bc),mul(mul(D(-1),A[0]),Bc),mul(C[1],Ba),mul(mul(D(-1),C[0]),Ba)];
 let mm=ms.map(m=>M(N,m)),t=div(mm[3][1],mm[3][3]),r=div(mm[4][1],mm[4][3]),as=div(sub(mul(mm[0][0],mm[0][3]),mul(mm[0][1],mm[0][2])),mul(mm[0][3],mm[0][3]));
 return {r,t,as,N,G,ms,pc:parent.pc,primitive:t[0]*as[1]/as[0]/16}
}

let max=0;for(let second of [false,true])for(let x of [.3,.53])for(let T of [1,2])for(let i=0;i<5;i++){let qc=Math.exp(-T),e=(second?outerOrig2:outer)(3,i,middleQuart(3,x),qc),j=4-i,g=outerOpp(3,j,middleQuart(3,1-x),qc,second);let J=-outerZeroV(3,i,e,bestLambda(e),false),K=-outerOppV(3,j,g,bestLambda(g),false);max=Math.max(max,Math.abs(J-K));if(!Number.isFinite(J)||!Number.isFinite(K)||Math.abs(J-K)>1e-7)throw Error(JSON.stringify({second,x,T,i,J,K}));}console.log('PASS 40 reflected compact densities',max);
 
let maxTail=0;for(let second of [false,true])for(let q of [.4,.8])for(let i=0;i<5;i++)for(let side of ['L','R']){let qc=.13,e=(second?outerOrig2:outer)(3,i,directQuart(3,D(q,1),side),qc),j=4-i,g=outerOpp(3,j,directQuart(3,D(q,1),side==='L'?'R':'L'),qc,second);let J=-outerZeroV(3,i,e,bestLambda(e),false),K=-outerOppV(3,j,g,bestLambda(g),false);maxTail=Math.max(maxTail,Math.abs(J+K));if(!Number.isFinite(J)||!Number.isFinite(K)||Math.abs(J+K)>1e-6)throw Error(JSON.stringify({second,q,i,side,J,K}));}console.log('PASS 40 reflected tail densities',maxTail);