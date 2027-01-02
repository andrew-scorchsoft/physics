// D461 compact five-open vertex: exact rational/dual Wick and numerical line integration.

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
 return {r,t,as,primitive:-t[0]*as[1]/as[0]/4, maps:ms,N,qm,G,x0}
}
function integrate(f,a,b,eps=1e-8){let fa=f(a),fb=f(b),mid=(a+b)/2,fm=f(mid),S=(b-a)*(fa+4*fm+fb)/6; function rec(a,b,fa,fb,fm,S,e,n){let m=(a+b)/2,l=(a+m)/2,r=(m+b)/2,fl=f(l),fr=f(r),Sl=(m-a)*(fa+4*fl+fm)/6,Sr=(b-m)*(fm+4*fr+fb)/6;if(n<=0||Math.abs(Sl+Sr-S)<=15*e)return Sl+Sr+(Sl+Sr-S)/15;return rec(a,m,fa,fm,fl,Sl,e/2,n-1)+rec(m,b,fm,fb,fr,Sr,e/2,n-1)}return rec(a,b,fa,fb,fm,S,eps,18)}

const Ndim=16;
function A(x,mask=0){let a=new Float64Array(Ndim);a[mask]=x;return a}
function plus(a,b){let c=new Float64Array(Ndim);for(let i=0;i<Ndim;i++)c[i]=a[i]+b[i];return c}
function times(a,b){let c=new Float64Array(Ndim);for(let i=0;i<Ndim;i++)if(a[i])for(let j=0;j<Ndim;j++)if(b[j]&&!(i&j))c[i|j]+=a[i]*b[j];return c}
const sm=(a,s)=>a.map(x=>x*s),minus=(a,b)=>plus(a,sm(b,-1));
function invv(a){let c=A(1/a[0]),b=sm(minus(a,A(a[0])),-1/a[0]),p=A(1);for(let k=1;k<=4;k++){p=times(p,b);c=plus(c,sm(p,1/a[0]))}return c}
function power(a,n){if(n<0)return power(invv(a),-n);let v=A(1);for(let i=0;i<n;i++)v=times(a,v);return v}
function oldWick(g){
 let i=g.findIndex(o=>o[0]==='b'||o[0]==='eta');
 if(i<0){if(g.length!==3||!g.every(o=>o[0]==='c'))return A(0);return times(times(minus(g[0][1],g[1][1]),minus(g[0][1],g[2][1])),minus(g[1][1],g[2][1]))}
 let out=A(0),opp=g[i][0]==='b'?'c':'xi';
 for(let j=0;j<g.length;j++)if(g[j][0]===opp){let I=Math.min(i,j),J=Math.max(i,j),a=g[I],b=g[J],v=invv(minus(a[1],b[1]));let rest=g.filter((o,k)=>k!==I&&k!==J);out=plus(out,sm(times(v,oldWick(rest)),(-1)**(J-I-1)))}
 return out
}
function verticalFull(x,z,u,v,r,p,q,P,Q,which){
 const x2=plus(A(x),A(1,1)),rr=plus(A(r),A(1,2)),a1=plus(A(p),A(2,4)),d1=plus(A(p),A(1,4)),b1=plus(A(p),A(1,4)),a2=plus(A(q),A(2,8)),d2=plus(A(q),A(1,8)),b2=plus(A(q),A(1,8));
 const phi=[[A(x),-1],[A(z),-1],[A(u),-1],[A(v),-1],[A(r),-2],[d1,2],[d2,2]];
 let F=A(1);for(let i=0;i<phi.length;i++)for(let j=i+1;j<phi.length;j++)F=times(F,power(minus(phi[i][0],phi[j][0]),-phi[i][1]*phi[j][1]));
 let g=[['c',A(x)],['c',x2],['c',A(z)],['c',A(u)],['c',A(v)],['c',A(r)],['xi',rr],['eta',a1],['b',b1],['eta',a2],['b',b2],['b',A(0)],['xi',A(P)]];
 let j={v:4,r:5,rad:1}[which],base=11;
 const sgn=-((-1)**(base-j-1)); // contour residue when c precedes b: c(t)b(s)=1/(t-s)
 g=g.filter((o,k)=>k!==j&&k!==base);
 const G1=fastWick(g);g[g.length-1]=['xi',A(Q)];const G2=fastWick(g);
 let H=times(F,minus(G1,G2)),mask=which==='rad'?14:15;
 return H[mask]*sgn/(16*(x-z)*(u-v))
}

function verticalFused(x,z,u,v,r,q,P,Q,which,numFused){
  if(numFused===1 && which==='u')return 0;
  if(numFused===2 && which==='v')return 0;
 const x2=plus(A(x),A(1,1)),rr=plus(A(r),A(1,2));
 const a2=plus(A(q),A(2,8)),d2=plus(A(q),A(1,8)),b2=plus(A(q),A(1,8));
 const phi=[[A(x),-1],[A(z),-1],[A(u),1],[A(v),numFused===2?1:-1],[A(r),-2]];if(numFused===1)phi.push([d2,2]);
 let F=A(1);for(let i=0;i<phi.length;i++)for(let j=i+1;j<phi.length;j++)F=times(F,power(minus(phi[i][0],phi[j][0]),-phi[i][1]*phi[j][1]));
 let g=[['c',A(x)],['c',x2],['c',A(z)],['eta',A(u)],[numFused===2?'eta':'c',A(v)],['c',A(r)],['xi',rr]];
 if(numFused===1)g.push(['eta',a2],['b',b2]);g.push(['b',A(0)],['xi',A(P)]);
 let j={v:4,r:5,rad:1}[which],base=g.length-2;
 const sgn=-((-1)**(base-j-1));
 g=g.filter((o,k)=>k!==j&&k!==base);
 let G1=fastWick(g);g[g.length-1]=['xi',A(Q)];let G2=fastWick(g);
 let H=times(F,minus(G1,G2)),mask=(which==='rad'?2:3)+(numFused===1?8:0);
 return H[mask]*sgn/(16*(x-z)*(u-v))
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
   val-=base*(a1+a2+a3);
  }
  total+=val;items++;
 }
 return total/items;
}
function gaussLegendre(n,f,a,b){let sum=0;for(let i=1;i<=n;i++){let z=Math.cos(Math.PI*(i-.25)/(n+.5));for(let it=0;it<12;it++){let p=1,pp=0;for(let j=1;j<=n;j++){let p0=pp;pp=p;p=((2*j-1)*z*pp-(j-1)*p0)/j}let dp=n*(z*p-pp)/(z*z-1),dz=p/dp;z-=dz;if(Math.abs(dz)<1e-15)break}let p=1,pp=0;for(let j=1;j<=n;j++){let p0=pp;pp=p;p=((2*j-1)*z*pp-(j-1)*p0)/j}let dp=n*(z*p-pp)/(z*z-1),w=2/((1-z*z)*dp*dp);sum+=w*f((a+b)/2+(b-a)*z/2)}return sum*(b-a)/2}

// Reproduction: Node.js 20+, no dependencies. Default --quick validates local
// fixtures and all 5 compact edges at alpha=3; --full also alpha=5,8.
import assert from 'node:assert/strict';
const near=(a,b,t)=>assert.ok(Math.abs(a-b)<t, `${a} != ${b}`);
const fixture=[0,1,2,3,1.5];
near(-verticalFused(...fixture,0,1.75,1.5,'r',2),4/15,1e-12);
near(-verticalFused(...fixture,0,1.75,1.5,'rad',2),1/5,1e-12);
for(const w of ['r','rad','v']) near(verticalFull(...fixture,2+1e-6,2.75,1.75,1.5,w),verticalFused(...fixture,2.75,1.75,1.5,w,1),3e-5);
const ghosts=[['c',A(0)],['c',A(1)],['eta',A(3)],['c',A(4)],['b',A(5)],['c',A(7)],['xi',A(8)]];
near(oldWick(ghosts)[0],fastWick(ghosts)[0],1e-12);
for(let i=0;i<5;i++){let e=edgeV(3,i,.5),r=edgeV(3,i,.5,1/(32*3**4),true);near(e,r,3e-8)}
function report(a,n,cluster,lambda,rev){let x0=16*a*a/(4*a*a+1)**2,vs=[],att=[];for(let i=0;i<5;i++){
  let fun=x=>edgeV(a,i,x,lambda,rev);
  let v=cluster?gaussLegendre(n,u=>{let x=x0+(1-2*x0)*Math.sin(Math.PI*u/2)**2,dx=(1-2*x0)*Math.PI/2*Math.sin(Math.PI*u);return dx*fun(x)},0,1):gaussLegendre(n,fun,x0,1-x0);
  vs.push(v);att.push(integrate(x=>edge(a,i,x).primitive,x0,1-x0)*.25);
}let v=vs.reduce((s,v)=>s+v,0),b=att.reduce((s,v)=>s+v,0);console.log(JSON.stringify({alpha:a,n,cluster,lambda,rev,verticalEdges:vs,attachedEdges:att,verticalRaw:v,attached:b,withdrawnWrongPlus:v+b,compact:b-v}));return b-v}
const x=report(3,24,false,1/(16*3**4),false),y=report(3,16,true,1/(32*3**4),true);near(x,y,2e-7);near(x,-.3247114345,2e-7);
if(process.argv.includes('--full')){const p=report(5,24,false,1/(16*5**4),false),q=report(5,36,true,1/(32*5**4),true);near(p,q,3e-6);near(q,-1.4117494046,3e-6);const s=report(8,48,true,1/(8*8**4),true),t=report(8,56,true,1/(4*8**4),false);near(s,t,3e-6);near(t,-3.7316963869,3e-6);}
console.log('compact vertex checks passed; not a physical gauge period');
