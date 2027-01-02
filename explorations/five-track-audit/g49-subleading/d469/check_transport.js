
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

function applyM(Mm,p){return div(add(mul(Mm[0],D(p)),Mm[1]),add(mul(Mm[2],D(p)),Mm[3]))}
function cyclicPair(x,k){let y=k%2?1-x:x,ps=[-1,2];for(let j=0;j<k;j++){ps=ps.map(p=>1-y/p);y=1-y}return ps}
function gaussLegendre(n,f,a,b){let sum=0;for(let i=1;i<=n;i++){let z=Math.cos(Math.PI*(i-.25)/(n+.5));for(let it=0;it<12;it++){let p=1,pp=0;for(let j=1;j<=n;j++){let p0=pp;pp=p;p=((2*j-1)*z*pp-(j-1)*p0)/j}let dp=n*(z*p-pp)/(z*z-1),dz=p/dp;z-=dz;if(Math.abs(dz)<1e-15)break}let p=1,pp=0;for(let j=1;j<=n;j++){let p0=pp;pp=p;p=((2*j-1)*z*pp-(j-1)*p0)/j}let dp=n*(z*p-pp)/(z*z-1),w=2/((1-z*z)*dp*dp);sum+=w*f((a+b)/2+(b-a)*z/2)}return sum*(b-a)/2}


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

function WFour(p,q,x){return (p-x)**2*(q-x)**2*(p+q-2)/(4*p*q*x*x*(p-q)**2*(x-1)**2)}
function Wavg(par){let x=par.x;return par.pc.reduce((s,[p,q])=>s+WFour(p[0],q[0],x[0]),0)/par.pc.length*x[1]}
function full(a,n){let x0=16*a*a/(4*a*a+1)**2;let v=(par)=>weighted(par)[1],w=(par)=>Wavg(par);
 let I=-gaussLegendre(n,x=>v(middleQuart(a,x)),x0,1-x0)-gaussLegendre(n,q=>v(directQuart(a,D(q,1),'L'))-v(directQuart(a,D(q,1),'R')),0,1);
 let W=gaussLegendre(n,x=>w(middleQuart(a,x)),x0,1-x0)+gaussLegendre(n,q=>w(directQuart(a,D(q,1),'L'))-w(directQuart(a,D(q,1),'R')),0,1);
 return {a,n,I,W,primitive:(I-W)/4}}
for(let a of [3,5,8])for(let n of [40,80,120])console.log(full(a,n))
