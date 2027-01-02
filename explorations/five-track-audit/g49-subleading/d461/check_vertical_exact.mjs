// Exact finite-field independent algebra check. Prime 1000003; all residues are
// exactly represented by JS Number (products <2^53). No numerical integrals.
import assert from 'node:assert/strict';
const PP=1000003,mod=x=>((x%PP)+PP)%PP,mi=x=>{let n=PP-2,a=mod(x),r=1;if(a===0)throw "zero";while(n){if(n&1)r=mod(r*a);a=mod(a*a);n=Math.floor(n/2)}return r};const Fr=(a,b)=>mod(a*mi(b));
const Ndim=16;
function A(x,mask=0){let a=new Float64Array(Ndim);a[mask]=mod(x);return a}
function plus(a,b){let c=new Float64Array(Ndim);for(let i=0;i<Ndim;i++)c[i]=mod(a[i]+b[i]);return c}
function times(a,b){let c=new Float64Array(Ndim);for(let i=0;i<Ndim;i++)if(a[i])for(let j=0;j<Ndim;j++)if(b[j]&&!(i&j))c[i|j]=mod(c[i|j]+a[i]*b[j]);return c}
const sm=(a,s)=>a.map(x=>mod(x*s)),minus=(a,b)=>plus(a,sm(b,-1));
function invv(a){let c=A(mi(a[0])),b=sm(minus(a,A(a[0])),-mi(a[0])),p=A(1);for(let k=1;k<=4;k++){p=times(p,b);c=plus(c,sm(p,mi(a[0])))}return c}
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
 return mod(mod(H[mask]*sgn)*mi(mod(16*mod(x-z)*mod(u-v))))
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
 return mod(mod(H[mask]*sgn)*mi(mod(16*mod(x-z)*mod(u-v))))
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

const X=[0,1,2,3,Fr(3,2)],ps=[Fr(6,5),Fr(9,5),Fr(5,2)];
let [x,z,u,v,r]=X,P=Fr(7,4);assert.equal(verticalFused(...X,0,P,r,'r',2),mod(-Fr(4,15)));assert.equal(verticalFused(...X,0,P,r,'rad',2),mod(-Fr(1,5)));
function route(X,ps,w){let [x,z,u,v,r]=X;return mod(verticalFull(x,z,u,v,r,ps[1],ps[2],ps[0],u,w)+verticalFused(x,z,u,v,r,ps[2],ps[1],v,w,1)+verticalFused(x,z,u,v,r,0,ps[2],r,w,2))}
let l=Fr(1,13),T=x=>Fr(x,mod(1+l*x)),dT=x=>Fr(1,mod(mod(1+l*x)**2));
for(let [w,k] of [['r',4],['v',3],['rad',0]]){let a=route(X,ps,w);for(let p of [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]])assert.equal(a,route(X,p.map(i=>ps[i]),w));let b=route(X.map(T),ps.map(T),w);if(w!=='rad')b=mod(b*dT(X[k]));assert.equal(a,b);console.log(w,a)}
console.log('exact modular fixture and all 6 assignments/projective covariance passed');
