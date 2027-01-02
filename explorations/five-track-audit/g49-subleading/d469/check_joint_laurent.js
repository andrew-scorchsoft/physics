// exact finite-field Laurent ring for leading corner fixtures
let PRIME=10007,ORDER=12;
function mod(x){x%=PRIME;return x<0?x+PRIME:x}
function binv(x){if(!x)throw Error("zero field inverse");let r=1,p=PRIME-2;for(;p;p>>=1,x=mod(x*x))if(p&1)r=mod(r*x);return r}
function br(a,b=1){return mod(a*binv(mod(b)))}
function S(x){if(x===null||typeof x==='object')return x;let r=Number.isInteger(x)?mod(x):br(Math.round(x*2),2);return r?{v:0,c:[r]}:null}
const qFormal={v:1,c:[1]};
function norm(v,c){let n=0;while(n<c.length&&!c[n])n++;if(n===c.length)return null;c=c.slice(n,n+ORDER);while(c.length&&!c[c.length-1])c.pop();return {v:v+n,c}}
function sa(a,b){a=S(a);b=S(b);if(!a)return b;if(!b)return a;let v=Math.min(a.v,b.v),n=Math.min(ORDER,Math.max(a.v+a.c.length,b.v+b.c.length)-v),c=Array(n).fill(0);for(let i=0;i<a.c.length&&i+a.v-v<n;i++)c[i+a.v-v]=mod(c[i+a.v-v]+a.c[i]);for(let i=0;i<b.c.length&&i+b.v-v<n;i++)c[i+b.v-v]=mod(c[i+b.v-v]+b.c[i]);return norm(v,c)}
function sn(a){a=S(a);return a?{v:a.v,c:a.c.map(x=>mod(-x))}:null}
function ss(a,b){return sa(a,sn(b))}
function smu(a,b){a=S(a);b=S(b);if(!a||!b)return null;let n=Math.min(ORDER,a.c.length+b.c.length-1),c=Array(n).fill(0);for(let i=0;i<a.c.length&&i<n;i++)if(a.c[i])for(let j=0;j<b.c.length&&i+j<n;j++)if(b.c[j])c[i+j]=mod(c[i+j]+a.c[i]*b.c[j]);return norm(a.v+b.v,c)}
function si(a){a=S(a);if(!a)throw Error("zero series inv");let c=[binv(a.c[0])];if(a.c.length===1)return {v:-a.v,c};for(let n=1;n<ORDER;n++){let r=0;for(let j=1;j<=n&&j<a.c.length;j++)r=mod(r+a.c[j]*c[n-j]);c[n]=mod(-r*c[0])}return norm(-a.v,c)}
function sd(a,b){return smu(a,si(b))}
function ssum(a){return a? a.v===0?a.c[0]:a.v>0?0:("NEG "+a.v+":"+a.c):0}
function D(x,d=0){return [S(x),S(d)]}
const add=(a,b)=>[sa(a[0],b[0]),sa(a[1],b[1])],sub=(a,b)=>[ss(a[0],b[0]),ss(a[1],b[1])],mul=(a,b)=>[smu(a[0],b[0]),sa(smu(a[0],b[1]),smu(a[1],b[0]))],div=(a,b)=>[sd(a[0],b[0]),sd(ss(smu(a[1],b[0]),smu(a[0],b[1])),smu(b[0],b[0]))];
function M(A,B){return [add(mul(A[0],B[0]),mul(A[1],B[2])),add(mul(A[0],B[1]),mul(A[1],B[3])),add(mul(A[2],B[0]),mul(A[3],B[2])),add(mul(A[2],B[1]),mul(A[3],B[3]))]}
const mat=a=>a.map(x=>D(x)),inv=A=>[A[3],mul(D(-1),A[1]),mul(D(-1),A[2]),A[0]],delta=(a,b)=>sub(mul(a[0],b[1]),mul(a[1],b[0]));
const Ndim=16;
function A(x,mask=0){let a=Array(Ndim).fill(null);a[mask]=S(x);return a}
function plus(a,b){let c=Array(Ndim).fill(null);for(let i=0;i<Ndim;i++)c[i]=sa(a[i],b[i]);return c}
function times(a,b){let c=Array(Ndim).fill(null);for(let i=0;i<Ndim;i++)if(a[i])for(let j=0;j<Ndim;j++)if(b[j]&&!(i&j))c[i|j]=sa(c[i|j],smu(a[i],b[j]));return c}
const sm=(a,s)=>a.map(x=>smu(x,s)),minus=(a,b)=>plus(a,sm(b,-1));
function invv(a){let ia=si(a[0]),c=A(ia),b=sm(minus(a,A(a[0])),sn(ia)),p=A(1);for(let k=1;k<=4;k++){p=times(p,b);c=plus(c,sm(p,ia))}return c}
function power(a,n){if(n<0)return power(invv(a),-n);let v=A(1);for(let i=0;i<n;i++)v=times(a,v);return v}
function verticalFull(x,z,u,v,r,p,q,P,Q,which){
 const x2=plus(A(x),A(1,1)),rr=plus(A(r),A(1,2)),a1=plus(A(p),A(2,4)),d1=plus(A(p),A(1,4)),b1=plus(A(p),A(1,4)),a2=plus(A(q),A(2,8)),d2=plus(A(q),A(1,8)),b2=plus(A(q),A(1,8));
 const phi=[[A(x),-1],[A(z),-1],[A(u),-1],[A(v),-1],[A(r),-2],[d1,2],[d2,2]];
 let F=A(1);for(let i=0;i<phi.length;i++)for(let j=i+1;j<phi.length;j++)F=times(F,power(minus(phi[i][0],phi[j][0]),-phi[i][1]*phi[j][1]));
 let g=[['c',A(x)],['c',x2],['c',A(z)],['c',A(u)],['c',A(v)],['c',A(r)],['xi',rr],['eta',a1],['b',b1],['eta',a2],['b',b2],['b',A(0)],['xi',A(P)]];
 let j={v:4,r:5,rad:1}[which],base=11;
 const sgn=-((-1)**(base-j-1)); // contour residue when c precedes b: c(t)b(s)=1/(t-s)
 g=g.filter((o,k)=>k!==j&&k!==base);
 const GD=fastWickDiff(g,Q);
 let H=times(F,GD),mask=which==='rad'?14:15;
 return sd(smu(H[mask],sgn),smu(16,smu(ss(x,z),ss(u,v))))
}

function verticalFused(x,z,u,v,r,q,P,Q,which,numFused){
  if(numFused===1 && which==='u')return null;
  if(numFused===2 && which==='v')return null;
 const x2=plus(A(x),A(1,1)),rr=plus(A(r),A(1,2));
 const a2=plus(A(q),A(2,8)),d2=plus(A(q),A(1,8)),b2=plus(A(q),A(1,8));
 const phi=[[A(x),-1],[A(z),-1],[A(u),1],[A(v),numFused===2?1:-1],[A(r),-2]];if(numFused===1)phi.push([d2,2]);
 let F=A(1);for(let i=0;i<phi.length;i++)for(let j=i+1;j<phi.length;j++)F=times(F,power(minus(phi[i][0],phi[j][0]),-phi[i][1]*phi[j][1]));
 let g=[['c',A(x)],['c',x2],['c',A(z)],['eta',A(u)],[numFused===2?'eta':'c',A(v)],['c',A(r)],['xi',rr]];
 if(numFused===1)g.push(['eta',a2],['b',b2]);g.push(['b',A(0)],['xi',A(P)]);
 let j={v:4,r:5,rad:1}[which],base=g.length-2;
 const sgn=-((-1)**(base-j-1));
 g=g.filter((o,k)=>k!==j&&k!==base);
 let GD=fastWickDiff(g,Q);
 let H=times(F,GD),mask=(which==='rad'?2:3)+(numFused===1?8:0);
 return sd(smu(H[mask],sgn),smu(16,smu(ss(x,z),ss(u,v))))
}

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
function applyM(Mm,p){return div(add(mul(Mm[0],D(p)),Mm[1]),add(mul(Mm[2],D(p)),Mm[3]))}
function middleMod(a,xx){let x=D(xx,1),R=sd(4*a*a+1,a*(4*a*a-1)),d=sd(1,a*(4*a*a-1)),x0=sd(16*a*a,(4*a*a+1)**2),s=mul(D(sd(d,ss(1,smu(2,x0)))),sub(D(1),mul(D(2),x)));
 const rads=[mul(D(R),x),mul(D(R),mul(x,sub(D(1),x))),mul(D(R),sub(D(1),x)),D(R)];
 const bs=[add(D(sd(R,2)),s),sub(mul(D(sd(R,2)),sub(mul(D(2),x),D(1))),s),add(D(sn(sd(R,2))),s),sub(D(sn(sd(R,2))),s)];
 let qm=[D(0),x,D(1),D(0)].map((z,j)=>[add(rads[j],mul(z,bs[j])),z,bs[j],D(1)]);qm[3]=M(mat([0,1,-1,0]),qm[3]);
 let pc=[];for(let k=0;k<4;k++){let y=k%2?sub(D(1),x):x,ps=[D(-1),D(2)];for(let j=0;j<k;j++){ps=ps.map(p=>sub(D(1),div(y,p)));y=sub(D(1),y)}pc.push(ps)}return {maps:qm,pc,x};}
function outer(a,i,parent,qc){
 const f1=mat([2,0,1,2*a]),f2=mat([1,2*a,-1,2*a]),f3=mat([1,-2*a,2,0]),S=[D(0),D(sn(qc)),D(1),D(0)];
 const G=M(M(parent.maps[0],S),inv(f2));
 let ms=[];ms[i]=M(G,f3);ms[(i+1)%5]=M(G,f1);
 for(let j=1;j<4;j++)ms[(i+1+j)%5]=parent.maps[j];
 let h=ms.map(m=>[m[1],m[3]]),A=h[0],B=h[1],C=h[3],Bc=delta(B,C),Ba=delta(B,A);
 let N=[mul(A[1],Bc),mul(mul(D(-1),A[0]),Bc),mul(C[1],Ba),mul(mul(D(-1),C[0]),Ba)];
 let mm=ms.map(m=>M(N,m)),t=div(mm[4][1],mm[4][3]),r=div(mm[2][1],mm[2][3]),as=div(sub(mul(mm[0][0],mm[0][3]),mul(mm[0][1],mm[0][2])),mul(mm[0][3],mm[0][3]));
 return {r,t,as,N,G,ms,pc:parent.pc,primitive:sd(smu(-1,smu(t[0],as[1])),smu(16,as[0]))}
}
function outerV(a,i,e,lambda,reverse=false){
 let Nn=M(mat([1,0,lambda,1]),e.N),pmap=M(Nn,e.G),normal=p=>div(p,add(D(1),mul(D(lambda),p))),r=normal(e.r),v=normal(e.t),as=e.as;
 let x=S(0),z=sd(1,sa(1,lambda)),u=si(lambda),rr=r[0],vv=v[0],total=null,items=0;
 for(let pp of e.pc)for(let c of [.5,2,-1]){
   let p=pp.map(z=>div(add(mul(Nn[0],z),Nn[1]),add(mul(Nn[2],z),Nn[3]))[0]),hh=applyM(pmap,c)[0];
   if(reverse)p=[hh,p[1],p[0]];else p.push(hh);
   let val=null;for(let [w,base] of [['r',r[1]],['v',v[1]],['rad',sd(as[1],as[0])]]){
    let a1=verticalFull(x,z,u,vv,rr,p[1],p[2],p[0],u,w),a2=verticalFused(x,z,u,vv,rr,p[2],p[1],vv,w,1),a3=verticalFused(x,z,u,vv,rr,0,p[2],rr,w,2);
    val=ss(val,smu(base,sa(sa(a1,a2),a3)));
   }total=sa(total,val);items++;
 }
 return sd(total,items)
}
function vf(p,q,x){let terms=[
[-1,3,2,0],[1,3,1,2],[1,3,1,1],[-1,3,0,2],[-1,2,3,0],[-2,2,2,2],[4,2,2,1],[2,2,2,0],[-2,2,1,2],[-3,2,1,1],[2,2,0,2],[1,1,3,2],[1,1,3,1],[-2,1,2,2],[-3,1,2,1],[2,1,1,3],[2,1,1,2],[-1,1,0,3],[-1,0,3,2],[2,0,2,2],[-1,0,1,3]];
 function pw(a,n){let z=S(1);while(n--)z=smu(z,a);return z}
 let N=terms.reduce((s,[c,i,j,k])=>sa(s,smu(c,smu(pw(p,i),smu(pw(q,j),pw(x,k))))),null);return sd(sn(N),smu(4,smu(p,smu(q,smu(x,smu(pw(ss(p,q),2),ss(x,1)))))))}
function wf(p,q,x){let sq=a=>smu(a,a);return sd(smu(sq(ss(p,x)),smu(sq(ss(q,x)),ss(sa(p,q),2))),smu(4,smu(p,smu(q,smu(sq(x),smu(sq(ss(p,q)),sq(ss(x,1))))))))}

function directMod(a,q,side){
 const f1=mat([2,0,1,2*a]),f2=mat([1,2*a,-1,2*a]),f3=mat([1,-2*a,2,0]),S2=[D(0),mul(D(-1),q),D(1),D(0)];
 const G=M(M(f2,S2),inv(f2)),z4=div(G[0],G[2]),T=[D(1),mul(D(-1),z4),D(1),D(0)];
 let maps=[M(M(T,G),f3),M(M(T,G),f1),M(T,f3),M(T,f1)],x=div(maps[1][1],maps[1][3]);
 let pc=[];for(let p of [.5,2,-1])for(let pp of [.5,2,-1])pc.push([applyM(T,p),applyM(M(T,G),pp)]);
 if(side==='R'){let C=[D(1),mul(D(-1),x),D(1),D(0)];maps=maps.map(z=>M(C,z));maps=maps.slice(1).concat(maps.slice(0,1));pc=pc.map(p=>p.map(z=>div(sub(z,x),z)));x=sub(D(1),x)}
 return {maps,pc,x}
}
function radius(m){return div(sub(mul(m[0],m[3]),mul(m[1],m[2])),mul(m[3],m[3]))}
function evalPar(a,par,lam=7,reverse=false){
 let [x,dx]=par.x,V=null,W=null;
 for(let [p,q] of par.pc){V=sa(V,vf(p[0],q[0],x));W=sa(W,wf(p[0],q[0],x))}
 V=sd(V,par.pc.length);W=sd(W,par.pc.length);
 let aa=radius(par.maps[0]),target0=sn(sd(sa(smu(W,dx),smu(sa(V,sd(1,4)),sd(aa[1],aa[0]))),4));
 let C=[D(1),mul(D(-1),par.x),D(1),D(0)], bb=radius(M(C,par.maps[1])),target3=sn(sd(sd(bb[1],bb[0]),32));
 let vals=[];for(let i=0;i<5;i++){let e=outer(a,i,par,qFormal),cv=ss(e.primitive,outerV(a,i,e,sd(1,lam),reverse));vals.push(ssum(cv))}
 return {a,x:ssum(x),vals,t0:ssum(target0),t3:ssum(target3),d0:mod(vals[0]-ssum(target0)),d3:mod(vals[3]-ssum(target3))}
}
function check(a,par,p2,lam=7,reverse=false){let l=evalPar(a,par,lam,reverse),r=evalPar(a,p2,lam,reverse); console.log(l,r,"i1-i2 with opposite x parameter",mod(l.vals[1]+r.vals[2]));}

function fullvals(a,par,qc,lam=7,rev=false){let out=[];for(let i=0;i<5;i++){let e=outer(a,i,par,qc);out.push(ss(e.primitive,outerV(a,i,e,sd(1,lam),rev)))}return out}
function joint(a,h,lam=7,rev=false){let q=smu(qFormal,h),L=directMod(a,D(q,sn(q)),'L'),R=directMod(a,D(q,sn(q)),'R');
 let l=fullvals(a,L,qFormal,lam,rev),r=fullvals(a,R,qFormal,lam,rev),dif=r.reduce(sa,null);dif=ss(dif,l.reduce(sa,null));let lc=l.map(ssum),rc=r.map(ssum),c=ssum(sd(1,32));if(JSON.stringify(lc)!==JSON.stringify([c,0,c,0,0])||JSON.stringify(rc)!==JSON.stringify([0,c,0,c,0])||ssum(dif)!==0||dif.v<1)throw Error("joint residue mismatch");console.log({ORDER,a,h,l:lc,r:rc,joint:ssum(dif),val:dif?.v})}
ORDER=24;
for(let a of [3,5])for(let h of [1,2,5,11])joint(a,h);
