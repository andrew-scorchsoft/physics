
function baseFixture(){

const mod=1000000009n, m=x=>((x%mod)+mod)%mod;
function pow(a,n){let s=1n;a=m(a);for(;n;n>>=1n){if(n&1n)s=m(s*a);a=m(a*a)}return s}
let ii;for(let g=2n;g<100n;g++){let a=pow(g,(mod-1n)/4n);if(m(a*a)===mod-1n){ii=a;break}}
const neg=x=>m(-x),iv=x=>{if(!x)throw Error("zero denominator");return pow(x,mod-2n)};
const dim=32,N=(v,k=0)=>{let a=Array(dim).fill(0n);a[k]=m(BigInt(v));return a};
const add=(a,b)=>a.map((v,i)=>m(v+b[i])),sub=(a,b)=>a.map((v,i)=>m(v-b[i])),sc=(a,v)=>a.map(x=>m(x*BigInt(v)));
function mul(a,b){let c=N(0);for(let i=0;i<dim;i++)if(a[i])for(let j=0;j<dim;j++)if(b[j]&&!(i&j))c[i|j]=m(c[i|j]+a[i]*b[j]);return c}
function inv(a){let c=iv(a[0]),b=sc(sub(a,N(a[0])),neg(c)),p=N(1),s=N(c);for(let k=1;k<=5;k++){p=mul(p,b);s=add(s,sc(p,c))}return s}
function ipow(a,n){if(n<0)return ipow(inv(a),-n);let b=N(1);while(n--)b=mul(b,a);return b}
function det(a){if(!a.length)return N(1);let s=N(0);for(let j=0;j<a.length;j++)s=add(s,sc(mul(a[0][j],det(a.slice(1).map(r=>r.filter((_,k)=>k!==j)))),j%2?-1:1));return s}
function v(x,n,k){return add(N(x),N(n,k))}
function sample(z1,w1,z2,w2,p,q,P,Q){
let x=N(0),xp=v(0,1,1),u=N(1),Z1=N(z1),W1=N(w1),Z2=N(z2),W2=N(w2),w1p=v(w1,1,2),w2p=v(w2,1,4),
 ap=v(p,2,8),dp=v(p,1,8),bp=v(p,1,8),aq=v(q,2,16),dq=v(q,1,16),bq=v(q,1,16);
 // Twice all phi charges, with matter spin-pair factors included in three exponents.
 let ph=[[u,-2],[Z1,-1],[Z2,-1],[W1,-4],[W2,-4],[dp,4],[dq,4]],F=N(1);
 for(let i=0;i<ph.length;i++)for(let j=i+1;j<ph.length;j++){let no=-ph[i][1]*ph[j][1]/4;
 if(i===0&&(j===1||j===2))no-=.5;if(i===1&&j===2)no-=.75;
 if(!Number.isInteger(no))throw Error("fractional remaining exponent");F=mul(F,ipow(sub(ph[i][0],ph[j][0]),no))}
 // Two translation antighosts remove c_z2,c_w2. Factor -2i for real pair is nonzero, not included.
 const cs=[x,xp,u,Z1,W1],bs=[bp,bq],es=[x,ap,aq],xis=[w1p,w2p,N(P)];
 let bc=N(1);for(let i=0;i<cs.length;i++){for(let j=i+1;j<cs.length;j++)bc=mul(bc,sub(cs[i],cs[j]));for(let j=0;j<bs.length;j++)bc=mul(bc,inv(sub(cs[i],bs[j])))}
 bc=mul(bc,sub(bs[0],bs[1]));
 const eta=det(es.map(e=>xis.map((z,j)=>j===2?sub(inv(sub(e,z)),inv(sub(e,N(Q)))):inv(sub(e,z)))));
 return mul(F,mul(bc,eta))[31]*iv(16n)%mod
}
let a=sample(2n*ii,-2n*ii,2n+ii,2n-ii,-1n,3n,-2n,4n);
let b=sample(2n*ii,-2n*ii,2n+ii,2n-ii,-1n,3n,-3n,4n);
return {prime:String(mod),i:String(ii),v1:String(m(a)),v2:String(m(b))};

}
function relativeFixture(){

const mod=1000000009n, m=x=>((x%mod)+mod)%mod;
function pow(a,n){let s=1n;a=m(a);for(;n;n>>=1n){if(n&1n)s=m(s*a);a=m(a*a)}return s}
let ii;for(let g=2n;g<100n;g++){let a=pow(g,(mod-1n)/4n);if(m(a*a)===mod-1n){ii=a;break}}
const neg=x=>m(-x),iv=x=>{if(!x)throw Error("zero denominator");return pow(x,mod-2n)};
const dim=64,N=(v,k=0)=>{let a=Array(dim).fill(0n);a[k]=m(BigInt(v));return a};
const add=(a,b)=>a.map((v,i)=>m(v+b[i])),sub=(a,b)=>a.map((v,i)=>m(v-b[i])),sc=(a,v)=>a.map(x=>m(x*BigInt(v)));
function mul(a,b){let c=N(0);for(let i=0;i<dim;i++)if(a[i])for(let j=0;j<dim;j++)if(b[j]&&!(i&j))c[i|j]=m(c[i|j]+a[i]*b[j]);return c}
function inv(a){let c=iv(a[0]),b=sc(sub(a,N(a[0])),neg(c)),p=N(1),s=N(c);for(let k=1;k<=6;k++){p=mul(p,b);s=add(s,sc(p,c))}return s}
function ipow(a,n){if(n<0)return ipow(inv(a),-n);let b=N(1);while(n--)b=mul(b,a);return b}
function det(a){if(!a.length)return N(1);let s=N(0);for(let j=0;j<a.length;j++)s=add(s,sc(mul(a[0][j],det(a.slice(1).map(r=>r.filter((_,k)=>k!==j)))),j%2?-1:1));return s}
function v(x,n,k){return add(N(x),N(n,k))}

function sample2(){
 let x=N(0),xp=v(0,1,1),u=N(1),W=N(2),Wbar=N(4),Z1=N(2n*ii),W1=N(-2n*ii),Z2=N(2n+ii),W2=N(2n-ii),w1p=v(-2n*ii,1,2),w2p=v(2n-ii,1,4);
 const pcos=[-1,3,5],ups=[8,16,32],aps=pcos.map((p,i)=>v(p,2,ups[i])),dps=pcos.map((p,i)=>v(p,1,ups[i])),bps=dps;
 // [U, j1, j2, Ybar1,Ybar2, mixed W,Wbar, PCOs].
 const ph=[[u,-2],[Z1,-1],[Z2,-1],[W1,-4],[W2,-4],[W,-2],[Wbar,-2],...dps.map(d=>[d,4])];
 let F=N(1);
 for(let i=0;i<ph.length;i++)for(let j=i+1;j<ph.length;j++){
   let no=-ph[i][1]*ph[j][1]/4;
   if(i===0&&(j===1||j===2))no-=.5;
   if(i===1&&j===2)no-=.75;
   if((i===1||i===2)&&(j===5||j===6))no+=(i===1&&j===5)||(i===2&&j===6)?.5:-.5;
   if(i===5&&j===6)no-=1;
   if(!Number.isInteger(no))throw Error("fractional exponent "+i+","+j);
   F=mul(F,ipow(sub(ph[i][0],ph[j][0]),no))
 }
 // Remove c_z2,c_w2,c_Wbar by three base Schiffer translations.
 const cs=[x,xp,u,W,Z1,W1],bs=bps,es=[x,...aps],xis=[w1p,w2p,N(-2),N(-3)];
 let B=N(1);
 for(let i=0;i<cs.length;i++){for(let j=i+1;j<cs.length;j++)B=mul(B,sub(cs[i],cs[j]));for(let j=0;j<bs.length;j++)B=mul(B,inv(sub(cs[i],bs[j])))}
 for(let i=0;i<bs.length;i++)for(let j=i+1;j<bs.length;j++)B=mul(B,sub(bs[i],bs[j]));
 const E=det(es.map(e=>xis.map((z,j)=>j>=2?sub(inv(sub(e,z)),inv(sub(e,N(j===2?6:7)))):inv(sub(e,z)))));
 return m(mul(F,mul(B,E))[63]*iv(64n));
}
return {prime:String(mod),i:String(ii),v:String(sample2())};

}
const mod=1000000009n, m=x=>((x%mod)+mod)%mod;
function pow(a,n){let s=1n;a=m(a);for(;n;n>>=1n){if(n&1n)s=m(s*a);a=m(a*a)}return s}
const iv=x=>{if(!x)throw Error("zero denominator");return pow(x,mod-2n)};
const ii=569522298n;
if(m(ii*ii)!==mod-1n)throw Error("bad i");
function Z(n,k=n){return Array.from({length:n},()=>Array(k).fill(0n))}
function eye(n){let a=Z(n);for(let i=0;i<n;i++)a[i][i]=1n;return a}
function plus(a,b){return a.map((r,i)=>r.map((x,j)=>m(x+b[i][j])))}
function scale(a,n){return a.map(r=>r.map(x=>m(x*BigInt(n))))}
function mm(a,b){return a.map(r=>b[0].map((_,j)=>m(r.reduce((s,x,k)=>s+x*b[k][j],0n))))}
const zero=a=>a.every(r=>r.every(x=>x===0n));
const tr=a=>m(a.reduce((s,r,i)=>s+r[i],0n));
function eq(a,b,label){if(!zero(plus(a,scale(b,-1))))throw Error(label)}
function anti(a,b){return plus(mm(a,b),mm(b,a))}
const Y=0,U=i=>1+i,B=11,C=12,US=i=>13+i,D=23,half=iv(2n);
function checkNS(k){
 const n=24,h=m(2n*k.reduce((s,x)=>s+x*x,0n)),Q=Z(n),b=Z(n);
 for(let i=0;i<10;i++){Q[U(i)][Y]=k[i];Q[US(i)][U(i)]=m(-h);Q[C][U(i)]=m(-k[i]);Q[US(i)][B]=m(-k[i]);Q[D][US(i)]=k[i];b[U(i)][US(i)]=m(-1n)}
 Q[B][Y]=m(-h);Q[C][B]=m(-half);Q[D][C]=m(-h);b[Y][B]=m(-1n);b[C][D]=m(-1n);
 eq(mm(Q,Q),Z(n),"Q²");eq(anti(Q,b),scale(eye(n),h),"{Q,b}");
 for(let a=0;a<10;a++){
  let H=Z(n),A=Z(n);
  H[Y][U(a)]=m(-1n);H[B][US(a)]=1n;H[U(a)][C]=1n;H[US(a)][D]=m(-1n);
  A[Y][Y]=m(-k[a]);A[C][C]=m(-k[a]);A[D][D]=m(-k[a]);A[B][B]=m(-k[a]);A[U(a)][B]=m(-half);
  for(let i=0;i<10;i++){
   A[U(a)][U(i)]=m(A[U(a)][U(i)]-k[i]);A[U(i)][U(a)]=m(A[U(i)][U(a)]-k[i]);
   A[US(a)][US(i)]=m(A[US(a)][US(i)]-k[i]);A[US(i)][US(a)]=m(A[US(i)][US(a)]-k[i]);
  }
  A[C][US(a)]=m(-half);
  eq(anti(Q,H),A,"explicit contact");eq(mm(Q,A),mm(A,Q),"closed contact");
  eq(anti(H,b),Z(n),"H,b graded commute");
 }
}
for(let s=0;s<12;s++)checkNS(Array.from({length:10},(_,i)=>BigInt((i*7+s*3)%11-5)));
function eps3(a,b,c){if(new Set([a,b,c]).size!==3)return 0n;return [a,b,c].reduce((n,x,i,ar)=>n+ar.slice(i+1).filter(y=>x>y).length,0)%2?-1n:1n}
let sigma=[],bar=[];
for(let a=0;a<3;a++){
 let E=Z(4),F=Z(4);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)E[i][j]=F[i][j]=m(eps3(a,i,j));
 E[3][a]=1n;E[a][3]=m(-1n);F[3][a]=m(-1n);F[a][3]=1n;
 sigma[a]=E;bar[a]=scale(E,-1);sigma[a+3]=scale(F,ii);bar[a+3]=scale(F,ii);
}
for(let a=0;a<6;a++)for(let b=0;b<6;b++)eq(plus(mm(sigma[a],bar[b]),mm(sigma[b],bar[a])),scale(eye(4),a===b?2:0),"SWY Clifford");
function lin(mats,v){return mats.reduce((s,A,i)=>plus(s,scale(A,v[i])),Z(4))}
let nonzero=0;
for(let s=0;s<16;s++){
 let g=Array.from({length:2},(_,i)=>Array.from({length:4},(_,j)=>BigInt((s*7+i*5+j*j*(i+1))%13-6)));
 let Om=g[0].map((x,i)=>g[1].map((y,j)=>m(x*y-g[1][i]*g[0][j])));
 let v=sigma.map(A=>m(A.reduce((r,row,i)=>r+row.reduce((r0,x,j)=>r0+x*Om[i][j],0n),0n)));
 if(m(v.reduce((r,x)=>r+x*x,0n)))throw Error("null γ wedge");
 let k=Array.from({length:6},(_,i)=>BigInt(i*i+s-5)),phi=m(v.reduce((r,x,i)=>r+x*k[i],0n));
 let L=mm(lin(sigma,v),lin(bar,k)),A=plus(scale(eye(4),phi),scale(L,-half));
 eq(mm(L,L),scale(L,2n*phi),"mixed R defective Clifford block");
 eq(mm(A,A),scale(A,phi),"mixed R rank-two square");if(tr(A)!==m(2n*phi))throw Error("mixed R trace");
 if(phi)nonzero++;
}
if(!nonzero)throw Error("no nonzero phi rank test");

for(let test=0;test<12;test++){
 let t=Array.from({length:4},(_,j)=>BigInt((test*3+j*j)%11-5));
 let s=[BigInt(test+1),BigInt(2*test-1)],Ms=[m(2n*s[0]+3n*s[1]),m(5n*s[0]-s[1])];
 let left=s.map((x,i)=>m(x+Ms[i])),right=s.map((x,i)=>m(x-Ms[i]));
 for(let r of [s,Ms,left,right]){
  let g=r.map(x=>t.map(y=>m(x*y))),Om=g[0].map((x,i)=>g[1].map((y,j)=>m(x*y-g[1][i]*g[0][j])));
  if(!zero(Om))throw Error("rank-one cone wedge");
 }
 for(let A of sigma){
  let tt=m(t.reduce((z,x,i)=>z+x*t.reduce((z0,y,j)=>z0+y*A[i][j],0n),0n));
  if(tt)throw Error("rank-one χ tensor");
 }
}
const first=baseFixture(),second=relativeFixture();
if(first.v1!=="664502138"||first.v2!=="534980187"||second.v!=="561282939")throw Error("local vertical residue mismatch");
console.log("PASS literal NS Q/H packet, SWY A.5 Clifford, null commuting ghost wedge, rank-one cone/Spin4 factor, mixed R rank-two defect, modular local vertical components",first,second,"nonzero φ fixtures",nonzero);
