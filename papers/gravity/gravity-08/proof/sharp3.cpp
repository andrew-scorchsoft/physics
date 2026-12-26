// Validated check of the completion-argument sheets. Interval-coefficient Taylor models in (a,b), Taylor steps in t.
// Rounding: FE_UPWARD throughout, intervals stored as (-lo,hi). Compile: g++ -O2 -frounding-math -std=c++17
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
struct I{double n,h; I(double x=0):n(-x),h(x){} I(double l,double u,int):n(-l),h(u){} double lo()const{return -n;} };
static inline I operator+(I a,I b){I r;r.n=a.n+b.n;r.h=a.h+b.h;return r;}
static inline I operator-(I a){I r;r.n=a.h;r.h=a.n;return r;}
static inline I operator-(I a,I b){I r;r.n=a.n+b.h;r.h=a.h+b.n;return r;}
static inline I operator*(I a,I b){ // products with upward rounding: hi=max(xy), -lo=max(-(xy))=max((-x)y)
  double al=-a.n,ah=a.h,bl=-b.n,bh=b.h; I r;
  r.h=max(max(al*bl,al*bh),max(ah*bl,ah*bh)); r.n=max(max(a.n*bl,a.n*bh),max((-ah)*bl,(-ah)*bh)); 
  if(!(r.h==r.h)||!(r.n==r.n)){r.h=r.n=INFINITY;} return r;}
static inline bool bad(I a){return !(isfinite(a.n)&&isfinite(a.h));}
static bool BADF=false; // set whenever a division could be undefined; the box then fails
static I inv(I a){ if(!(a.lo()>0||a.h<0)) {BADF=true; return I(-INFINITY,INFINITY,0);} I r; double l=a.lo(); 
  r.h=max(1.0/l,1.0/a.h); r.n=max((-1.0)/l,(-1.0)/a.h); return r;}
static I operator/(I a,I b){return a*inv(b);}
static I isqrt(I a){ double l=a.lo(); if(l<0)l=0; double s=sqrt(l); s=nextafter(nextafter(s,-1),-1); if(s<0)s=0; return I(s,sqrt(a.h),0);} // sqrt up-rounded
static I hull(I a,I b){I r;r.n=max(a.n,b.n);r.h=max(a.h,b.h);return r;}
static I meet(I a,I b){I r;r.n=min(a.n,b.n);r.h=min(a.h,b.h);return r;}
#ifndef DEG
#define DEG 5
#endif
// monomials: a^i b^j with i+j<=DEG, and r*(1,a,b) for the two remainder variables r (component X and component lambda_X)
const int NA=(DEG+1)*(DEG+2)/2, NC=NA+6; int EX[NC][4],ID[NC][NC],EV[NC],LA,LB;
static void tables(){int q=0;for(int d=0;d<=DEG;d++)for(int i=d;i>=0;i--){int e[4]={i,d-i,0,0};if(d==1){if(i==1)LA=q;else LB=q;}for(int v=0;v<4;v++)EX[q][v]=e[v];q++;}
 for(int v=2;v<4;v++)for(int m=0;m<3;m++){for(int w=0;w<4;w++)EX[q][w]=0;EX[q][v]=1;if(m)EX[q][m-1]=1;q++;} if(q!=NC)abort();
 for(int i=0;i<NC;i++){EV[i]=1;for(int v=0;v<4;v++)if(EX[i][v]%2)EV[i]=0;for(int j=0;j<NC;j++){ID[i][j]=-1;for(int l=0;l<NC;l++){bool e=true;for(int v=0;v<4;v++)if(EX[l][v]!=EX[i][v]+EX[j][v])e=false;if(e)ID[i][j]=l;}}}}
struct T{ I c[NC]; T(double x=0){c[0]=I(x);} T(I x){c[0]=x;} };
static T operator+(const T&a,const T&b){T r;for(int i=0;i<NC;i++)r.c[i]=a.c[i]+b.c[i];return r;}
static T operator-(const T&a,const T&b){T r;for(int i=0;i<NC;i++)r.c[i]=a.c[i]-b.c[i];return r;}
static T operator-(const T&a){T r;for(int i=0;i<NC;i++)r.c[i]=-a.c[i];return r;}
static inline double mg(I a){return max(fabs(a.n),fabs(a.h));}
static T operator*(const T&a,const T&b){T r; double e=0,mb[NC]; for(int j=0;j<NC;j++)mb[j]=mg(b.c[j]);
  for(int i=0;i<NC;i++){ if(a.c[i].n==0&&a.c[i].h==0) continue; double ma=mg(a.c[i]); const int*q=ID[i]; for(int j=0;j<NC;j++){ if(q[j]>=0) r.c[q[j]]=r.c[q[j]]+a.c[i]*b.c[j]; else e+=ma*mb[j]; } }
  r.c[0]=r.c[0]+I(-e,e,0); return r;}
static I rng(const T&a){ // even powers give [0,1]
  I s=a.c[0]; for(int i=1;i<NC;i++){ if(EV[i]) s=s+a.c[i]*I(0,1,0); else s=s+a.c[i]*I(-1,1,0);} return s;}
static T inv(const T&a){ // 1/(c(1+r))
  double c=0.5*(a.c[0].h-a.c[0].n); if(!(c!=0)||!isfinite(c)){BADF=true;return T(I(-INFINITY,INFINITY,0));} I ic=I(1.0)/I(c); T r=a*T(ic); r.c[0]=r.c[0]-I(1.0); double m=mg(rng(r)); if(!(m<0.9)){BADF=true;return T(I(-INFINITY,INFINITY,0));}
  T s(1.0); for(int i=0;i<DEG+2;i++) s=T(1.0)-r*s; // s=sum_{0}^{DEG+2}(-r)^i
  double e=1; for(int i=0;i<DEG+3;i++) e*=m; e=e/(-(m-1)); s.c[0]=s.c[0]+I(-e,e,0); return s*T(ic);}
static I rng(I a){return a;}
static bool isbad(const T&a){return bad(rng(a));}
const int N=12;
template<class S> struct Ser{ S c[N+1]; };
template<class S> static S conv(const Ser<S>&a,const Ser<S>&b,int n){S r=a.c[0]*b.c[n];for(int i=1;i<=n;i++)r=r+a.c[i]*b.c[n-i];return r;}
// Taylor recursion in backward time t. u=[V,Y,Z,X,l0..l3]; z=zeta; k=1/s. Also P=w g l2 - X(g-X) l3
template<class S> static void taylor(const S*u0,const S&z,const S&k,int n,Ser<S>*u,Ser<S>&P){
  static thread_local Ser<S> E,g,w,wg,A,gX,Q,zw,H,B,wE,gE,XE,gam,wgam,q1; // see below
  S one(1.0),two(2.0),three(3.0),four(4.0);
  for(int i=0;i<8;i++)u[i].c[0]=u0[i];
  // A=V+zY ; g=A E ; gam=dg/dV=(1+2g)E ; B=(4V+2zY) ; H=g^2+B E ; Q=X(g-X); zw=z w E
  static thread_local Ser<S> EE,BE,XX,Mx,VVp,d0,d1,d2,d3,t1,t2,t3,Xgam,X2;
  for(int m=0;m<=n;m++){
    if(m==0) E.c[0]=inv(one-two*u[0].c[0]); else { S r=u[0].c[1]*E.c[m-1]; for(int j=2;j<=m;j++) r=r+u[0].c[j]*E.c[m-j]; E.c[m]=two*E.c[0]*r; }
    A.c[m]=u[0].c[m]+z*u[1].c[m]; B.c[m]=four*u[0].c[m]+two*z*u[1].c[m]; w.c[m]=u[1].c[m]+u[2].c[m];
    g.c[m]=conv(A,E,m); wg.c[m]=conv(w,g,m); wE.c[m]=z*conv(w,E,m); BE.c[m]=conv(B,E,m);
    gX.c[m]=g.c[m]-u[3].c[m]; Q.c[m]=conv(u[3],gX,m);
    P.c[m]=conv(wg,u[6],m)-conv(Q,u[7],m);
    if(m==n) break;
    gE.c[m]=conv(g,E,m); gam.c[m]=E.c[m]+two*gE.c[m];
    S g2=conv(g,g,m);
    // partial derivative matrix entries (series coefficient m)
    t1.c[m]=(m==0?three:S(0.0))-g.c[m]-wE.c[m]; // 3-g-zwE
    static thread_local Ser<S> F0y,F0v,F1v,F1y,F1z,F2z,F3v,F3y,F3z,F3x;
    wgam.c[m]=conv(w,gam,m);
    F1v.c[m]=-wgam.c[m]; 
    S gw=g.c[m]+wE.c[m];
    F1y.c[m]=(m==0?two:S(0.0))-gw; F1z.c[m]=-g.c[m];
    F2z.c[m]=(m==0?two:S(0.0))-k*g.c[m];
    XE.c[m]=conv(u[3],E,m); Xgam.c[m]=conv(u[3],gam,m); EE.c[m]=conv(E,E,m);
    S wEE=conv(wE,E,m);
    q1.c[m]=gam.c[m]+two*wEE; // gV+2 z w E^2
    F3v.c[m]=-(two*conv(g,gam,m)+four*E.c[m]+two*conv(BE,E,m))-conv(u[3],q1,m)+k*Xgam.c[m];
    F3y.c[m]=z*(-(two*gE.c[m]+two*E.c[m])+(k-two)*XE.c[m]);
    F3z.c[m]=-(z*XE.c[m]);
    F3x.c[m]=t1.c[m]+k*(g.c[m]-two*u[3].c[m]);
    S gwk=k*gw;
    static thread_local Ser<S> F2v,F2y; F2v.c[m]=k*F1v.c[m]; F2y.c[m]=-gwk;
    I rn=I(1.0)/I((double)(m+1)); S r(rn);
    u[0].c[m+1]=r*(u[0].c[m]-z*u[2].c[m]);
    u[1].c[m+1]=r*(wg.c[m]-two*u[1].c[m]);
    u[2].c[m+1]=r*(k*wg.c[m]-two*u[2].c[m]);
    u[3].c[m+1]=r*(g2+BE.c[m]-conv(u[3],t1,m)-k*Q.c[m]);
    u[4].c[m+1]=r*(conv(u[5],F1v,m)+conv(u[6],F2v,m)+conv(u[7],F3v,m)-u[4].c[m]);
    u[5].c[m+1]=r*(conv(u[5],F1y,m)+conv(u[6],F2y,m)+conv(u[7],F3y,m));
    u[6].c[m+1]=r*(z*u[4].c[m]+conv(u[5],F1z,m)+conv(u[6],F2z,m)+conv(u[7],F3z,m));
    u[7].c[m+1]=r*conv(u[7],F3x,m);
  }
}
double DA=0,DB=1; bool DBG=getenv("DBG")!=0, STRICT1=false; int DEP=0; I K,SV; double t_total=0; long nstep=0; double maxT=0,minPt=1e9;
enum Res{OK,FAIL};
// box W around the extremal star at z in [WB0,WB1]: a trajectory whose whole box enters W is settled by the centre lemma + central.cpp
bool USEW=false; double WB[8]; long nW=0; double Wr[8]={1e9,-1e9,1e9,-1e9,1e9,-1e9,1e9,-1e9};
// u0: terminal data as TMs; z TM; p1zero: P_1 known >=0 analytically
// Regularised form near X=g, zeta->0: X=g+eta*Xi, zeta=sig*eta.  Xi'=-sig w gam+Xi(3-g-zwE-k g-k eta Xi) (forward)
bool F2=false; T sigT,etaT; I sigI,etaI;
template<class S> static void taylor2(const S*u0,const S&z,const S&k,const S&sig,const S&eta,int n,Ser<S>*u,Ser<S>&P){
  S two(2.0),three(3.0),four(4.0); static thread_local Ser<S> E,A,g,w,wg,wE,gam,X,XXi,TT,F1v,gw,F1z,F2z,Fv,Fy,Fz,Fx,Eg,EE,wEE,F2v,F2y,F1y,q;
  for(int i=0;i<8;i++)u[i].c[0]=u0[i];
  for(int m=0;m<=n;m++){
    if(m==0) E.c[0]=inv(S(1.0)-two*u[0].c[0]); else { S r=u[0].c[1]*E.c[m-1]; for(int j=2;j<=m;j++) r=r+u[0].c[j]*E.c[m-j]; E.c[m]=two*E.c[0]*r; }
    A.c[m]=u[0].c[m]+z*u[1].c[m]; w.c[m]=u[1].c[m]+u[2].c[m]; g.c[m]=conv(A,E,m); wg.c[m]=conv(w,g,m); wE.c[m]=z*conv(w,E,m);
    X.c[m]=g.c[m]+eta*u[3].c[m]; XXi.c[m]=conv(X,u[3],m); P.c[m]=conv(wg,u[6],m)+conv(XXi,u[7],m);
    if(m==n)break;
    gam.c[m]=E.c[m]+two*conv(g,E,m); EE.c[m]=conv(E,E,m); Eg.c[m]=conv(E,gam,m); wEE.c[m]=conv(wE,E,m);
    S th=(m==0?three:S(0.0)); TT.c[m]=th-g.c[m]-wE.c[m]-k*X.c[m];
    F1v.c[m]=-conv(w,gam,m); F2v.c[m]=k*F1v.c[m]; S gg=g.c[m]+wE.c[m]; F1y.c[m]=(m==0?two:S(0.0))-gg; F2y.c[m]=-(k*gg); F1z.c[m]=-g.c[m]; F2z.c[m]=(m==0?two:S(0.0))-k*g.c[m];
    q.c[m]=(S(1.0)+k)*gam.c[m]+two*wEE.c[m];
    Fv.c[m]=-(sig*four*conv(w,Eg,m))-conv(u[3],q,m);
    S xe=z*conv(u[3],E,m);
    Fy.c[m]=-(sig*gam.c[m])-sig*two*wEE.c[m]-(two+k)*xe;
    Fz.c[m]=-(sig*gam.c[m])-xe;
    Fx.c[m]=TT.c[m]-k*eta*u[3].c[m];
    S r(I(1.0)/I((double)(m+1)));
    u[0].c[m+1]=r*(u[0].c[m]-z*u[2].c[m]); u[1].c[m+1]=r*(wg.c[m]-two*u[1].c[m]); u[2].c[m+1]=r*(k*wg.c[m]-two*u[2].c[m]);
    u[3].c[m+1]=r*(sig*conv(w,gam,m)-conv(u[3],TT,m));
    u[4].c[m+1]=r*(conv(u[5],F1v,m)+conv(u[6],F2v,m)+conv(u[7],Fv,m)-u[4].c[m]);
    u[5].c[m+1]=r*(conv(u[5],F1y,m)+conv(u[6],F2y,m)+conv(u[7],Fy,m));
    u[6].c[m+1]=r*(z*u[4].c[m]+conv(u[5],F1z,m)+conv(u[6],F2z,m)+conv(u[7],Fz,m));
    u[7].c[m+1]=r*conv(u[7],Fx,m);
  }
}
static void tay(const T*u,const T&z,const T&k,int n,Ser<T>*us,Ser<T>&P){ if(F2)taylor2<T>(u,z,k,sigT,etaT,n,us,P); else taylor<T>(u,z,k,n,us,P);}
static void tay(const I*u,const I&z,const I&k,int n,Ser<I>*us,Ser<I>&P){ if(F2)taylor2<I>(u,z,k,sigI,etaI,n,us,P); else taylor<I>(u,z,k,n,us,P);}
// put the remainder of component i in the fresh variable w; other components drop their w-terms into remainders
static void refresh(T*u,int i,int w){ for(int j=0;j<8;j++){double q=0;for(int l=1;l<NC;l++)if(EX[l][w]){q+=mg(u[j].c[l]);u[j].c[l]=I(0.0);} I r=u[j].c[0];
  if(j!=i)u[j].c[0]=r+I(-q,q,0); else {double m=.5*(r.h-r.n);I d=r-I(m);u[j].c[0]=I(m);u[j].c[NA+3*(w-2)]=I(mg(d)+q);} } }
static int integrate(const T*u0in,const T&z,double&tend,int&why){
  T u[8]; for(int i=0;i<8;i++)u[i]=u0in[i]; I zr=rng(z); if(zr.lo()<0) zr=I(0,zr.h,0); double t=0; T kT(K); double s3=max(3*SV.h,0.0);
  Ser<T> us[8],P; Ser<I> ub[8],Pb;
  for(int st=0;st<4000;st++){
    BADF=false;
    I r[8]; for(int i=0;i<8;i++){r[i]=rng(u[i]); if(bad(r[i])){why=1;return FAIL;}}
    // exit tests (whole box unreachable)
    I V=r[0]; I gg=(r[0]+zr*r[1])/(I(1.0)-I(2.0)*V); I d=rng(I(0.0)); d=rng(T(3.0)*u[0]-z*u[2]);
    I XR=F2? gg+etaI*r[3] : r[3], XG=F2? etaI*r[3] : r[3]-gg;
    if(st>0){
      if(d.h<0){tend=t;return OK;}
      if(9*V.lo()>4.0000001){tend=t;return OK;}
      if(XR.lo()>s3 && XG.lo()>0){tend=t;return OK;}
      if(V.h<0.5){I sf=isqrt(I(1.0)-I(2.0)*V); I bb=zr*r[1]*(I(1.0)-sf)-V*(I(3.0)*sf-I(1.0)); if(bb.lo()>0){tend=t;return OK;}}
    }
    if(USEW&&st>0&&!F2){ T zz=z*u[2]; I zi=rng(zz); if(zi.lo()>=WB[0]&&zi.h<=WB[1]){ T iz=inv(zz); I a=rng(z*u[1]*iz),b=rng(u[0]*iz),c=r[3];
       if(a.lo()>=WB[2]&&a.h<=WB[3]&&b.lo()>=WB[4]&&b.h<=WB[5]&&c.lo()>=WB[6]&&c.h<=WB[7]){ nW++; I q[4]={zi,a,b,c}; for(int i=0;i<4;i++){Wr[2*i]=min(Wr[2*i],q[i].lo());Wr[2*i+1]=max(Wr[2*i+1],q[i].h);} tend=t; return OK; } } }
    if(V.h>0.4995){why=2;return FAIL;}
    // step size and a-priori enclosure
    tay(u,z,kT,N-1,us,P); if(BADF){why=9;return FAIL;}
    double h=0.05; double Xm=mg(XR); h=min(h,0.25/(1+0.6*Xm*K.h)); if(V.h>0.4)h=min(h,.03); if(V.h>0.46)h=min(h,.012);
    h*=pow(2.0,st==0?-DEP/4.0:-min(DEP,10)/12.0); h=ldexp(floor(ldexp(h,14)),-14); I B[8]; bool got=false;
    for(int tr=0;tr<9&&!got;tr++,h*=.5){ I H(0,h,0);
      Ser<I> f[8]; I x[8]; tay(r,zr,K,1,ub,Pb); for(int i=0;i<8;i++){x[i]=hull(r[i],r[i]+H*ub[i].c[1]*I(1.0)); double w=0.05*(x[i].h+x[i].n)+1e-9; x[i]=x[i]+I(-w,w,0);}
      for(int it=0;it<14;it++){ if(x[0].h>=0.4999)break; BADF=false; tay(x,zr,K,1,ub,Pb); if(BADF)break; bool in=true; I y[8]; for(int i=0;i<8;i++){y[i]=r[i]+H*ub[i].c[1]; if(bad(y[i])){in=false;break;} if(!(y[i].h<=x[i].h&&y[i].n<=x[i].n)) in=false;}
        if(in){for(int i=0;i<8;i++)B[i]=y[i];got=true;break;}
        bool bd=false; for(int i=0;i<8;i++){ if(bad(y[i])){bd=true;break;} x[i]=hull(r[i],y[i]); double w=0.3*(x[i].h+x[i].n)+1e-9; x[i]=x[i]+I(-w,w,0);} if(bd)break; }
      if(got)break; }
    if(BADF&&!got)got=false;
    if(!got){why=3;return FAIL;}
    BADF=false; tay(B,zr,K,N,ub,Pb); if(BADF){why=9;return FAIL;} // N-th coefficient on enclosure
    I H(0,h,0),hI(h);
    // P positivity on (0,h]
    I hp(1.0); I rest(0.0); int j0=(st==0)?2:1; I Hp(1.0);
    for(int j=j0;j<=N-1;j++){ rest=rest+rng(P.c[j])*Hp; Hp=Hp*H; } rest=rest+Pb.c[N]*Hp; // P = P0 + t*rest  (or t P1 + t^2 rest)
    if(st==0){ I p1=rng(P.c[1]); bool ok= !STRICT1 && rest.lo()>0; // P1>=0 analytically (checked separately)
      if(!ok) ok = p1.lo()>0 && (p1+H*rest).lo()>0; if(!ok){why=4;DA=mg(u[3].c[LA]);DB=mg(u[3].c[LB]);return FAIL;} }
    else { I p0=rng(P.c[0]); if(DBG&&st%12==0)printf("t %.6f V %.10f Y %.10f Z %.10f X %.10f P %.3e (width %.1e) wV %.1e wX %.1e c0V %.1e c0X %.1e\n",t,V.h,r[1].h,r[2].h,r[3].h,p0.h,p0.h+p0.n,V.h+V.n,r[3].h+r[3].n,u[0].c[0].h+u[0].c[0].n,u[3].c[0].h+u[3].c[0].n); if(!((p0+H*rest).lo()>0)){why=5;tend=t;DA=mg(u[3].c[LA]);DB=mg(u[3].c[LB]);return FAIL;} }
    // advance
    for(int i=0;i<8;i++){ T s=us[i].c[N-1]; for(int j=N-2;j>=0;j--) s=s*T(hI)+us[i].c[j]; I hn(1.0); for(int j=0;j<N;j++)hn=hn*hI; s.c[0]=s.c[0]+ub[i].c[N]*hn; u[i]=s; }
    refresh(u,3,2); refresh(u,7,3); t+=h; nstep++; if(t>12){why=6;return FAIL;}
  }
  why=7;return FAIL;
}
static T var(int w,double c,double r){T x;x.c[0]=I(c);x.c[w==0?LA:LB]=I(r);return x;} // c,r exact doubles
// barrier definition

int nM; double Mq[8],J0; I Mc[8];  // piecewise linear in M (nM vertices)
int nP; double pc[10];     // c(J) polynomial for J<0
double Zs;                 // small-zeta split
static void terminal(const T&C,const T&z,const T&th,const T&al,const T&be,T*u){
  T E=inv(T(1.0)-T(2.0)*C), g=C*E, X=th*g; u[0]=C;u[1]=T(0.0);u[2]=T(1.0);u[3]=X;
  T G0=al-be*th*E*E, G2=be*g*th*(T(1.0)-th), G3=be;
  T kT(K); T F0=z-C, F2=T(2.0)-kT*g, F3=-(g*g+T(4.0)*C*E)+X*(T(3.0)-g-z*E)+kT*X*(g-X);
  u[4]=G0; u[6]=G2; u[7]=G3; u[5]=(G0*F0+G2*F2+G3*F3)*inv(g);
}
double BMIN=0; static void term2(const T&C,const T&z,const T&Xi,const T&GV,const T&GZ,const T&GX,T*u);
struct Box{double a,ra,b,rb,c,rc;int mode,sub,dep;double m;}; ; // b = q.b + m*ra*A + rb*B
// modes: 1 sheet I (a=C,b=z). 2 M piece sub (a=M,b=z). 3 J sheet (a=J,b=rho). 4/5 small z: (a=C,b=theta,c=z interval) alpha/beta only
static int check(const Box&q,double&te,int&why){ BADF=false; F2=false;
  T a=var(0,q.a,q.ra),b=var(1,q.b,q.rb); b.c[LA]=I(q.m)*I(q.ra); if(q.mode==3){ if(rng(b).h<BMIN||rng(b).lo()>1){te=0;return OK;} } T u[8],C,z,th,al(0.0),be(0.0); why=0;
  if(q.mode==1){C=a;z=b;th=T(0.0);be=T(1.0);}
  else if(q.mode==2){int i=q.sub; I kap=(Mc[i]-Mc[i+1])/(I(Mq[i+1])-I(Mq[i])); z=b; C=T(Mc[i])-T(kap)*(a-T(Mq[i])); T NN=z*(T(1.0)-a)+a*T(J0); th=a*T(J0)*inv(NN); T g=C*inv(T(1.0)-T(2.0)*C); al=z; be=T(kap)*NN*NN*inv(g*T(J0));}
  else if(q.mode==3){ T J=a+T(I(J0)*I(Mq[nM-1])/(I(1.0)-I(Mq[nM-1]))); C=T(pc[nP-1]); for(int i=nP-2;i>=0;i--)C=C*a+T(pc[i]); /* a=w=J-Jv */ T dc=T((double)(nP-1))*T(pc[nP-1]); for(int i=nP-2;i>=1;i--)dc=dc*a+T((double)i)*T(pc[i]);
    T g=C*inv(T(1.0)-T(2.0)*C); T r=T(1.0)-g*T(K)*T(I(1.0)/I(3.0)); T q1=T(1.0)-b*r; z=-J*b*r; th=inv(q1); al=b; be=dc*J*q1*q1*inv(g*r); if(rng(dc).h>=0||rng(r).lo()<=0){why=8;return FAIL;} }
  else if(q.mode>=6){ // regularised: 6: (a=j=1/J,b=z), 7: (a=J>0,b=eta), 8: (a=w=J-Jv<0 side,b=eta)
    if(q.b+q.rb<0||q.b-q.rb>1.0){te=0;return OK;} F2=true; T J,kJ,Xi,dg,dZ,dX; T one(1.0),j0(J0);
    auto cM=[&](const T&M,int i,T&kap){ I kp=(Mc[i]-Mc[i+1])/(I(Mq[i+1])-I(Mq[i])); kap=T(kp); return T(Mc[i])-T(kp)*(M-T(Mq[i])); };
    if(q.mode==6){ T iv=inv(one+j0*a); T kap; C=cM(iv,q.sub,kap); T g=C*inv(one-T(2.0)*C); sigT=one; etaT=b; z=b; T D=inv(one+b*a); Xi=-g*a*D; T X=g*D, iX=inv(X); T kj=kap*j0*iv*iv; dX=kj*g*iX*iX; dg=-kj*Xi*iX*iX; dZ=-kj*Xi*iX; }
    else { T s; if(q.mode==7){ J=a; T iv=inv(J+j0); T kap; C=cM(J*iv,q.sub,kap); kJ=kap*j0*iv*iv; s=J; }
      else { J=a+T(I(J0)*I(Mq[nM-1])/(I(1.0)-I(Mq[nM-1]))); C=T(pc[nP-1]); for(int i=nP-2;i>=0;i--)C=C*a+T(pc[i]); T dc=T((double)(nP-1))*T(pc[nP-1]); for(int i=nP-2;i>=1;i--)dc=dc*a+T((double)i)*T(pc[i]); kJ=-dc; s=-J; if(rng(dc).h>=0){why=8;return FAIL;} }
      T g=C*inv(one-T(2.0)*C); sigT=s; etaT=b; z=s*b; T D=inv(q.mode==7? one+b : one-b); Xi= q.mode==7? -g*D : g*D; T X=g*D, iXi=inv(Xi); /* J=-sgn*s*Z*X/Xi */ T kk= q.mode==7? kJ*s : kJ*s; dX=kk*g*iXi*iXi; dg=-kk*iXi; dZ=-kk*X*iXi; }
    sigI=rng(sigT); etaI=rng(etaT); T E=inv(one-T(2.0)*C),g=C*E; T GV=one+dg*E*E; T kT(K); T gam=(one+T(2.0)*g)*E;
    u[0]=C;u[1]=T(0.0);u[2]=one;u[3]=Xi;u[4]=GV;u[6]=dZ;u[7]=dX; T FX=-sigT*gam+Xi*(T(3.0)-g-z*E-kT*g-kT*etaT*Xi);
    u[5]=(GV*(z-C)+dZ*(T(2.0)-kT*g)+dX*FX)*inv(g); if(BADF){why=10;return FAIL;} STRICT1=true; if(q.mode==7)STRICT1=false; DEP=q.dep; int R=integrate(u,z,te,why); return R; }
  else {th=a;z=b; I ci=I(q.c)+I(-q.rc,q.rc,0); C=T(ci); if(q.mode==4)al=T(1.0); else be=T(1.0);}
  // whole box outside z<=3C ?
  if(rng(z-T(3.0)*C).lo()>0){te=0;return OK;}
  if(q.mode!=3){ T g=C*inv(T(1.0)-T(2.0)*C); if(rng(th*g).lo()>3*SV.h && rng(th).lo()>1){te=0;return OK;} }
  terminal(C,z,th,al,be,u); if(BADF){why=10;return FAIL;} if(DBG&&q.dep==0){} STRICT1=(q.mode==3); DEP=q.dep; return integrate(u,z,te,why);
}
int main(int argc,char**argv){
  fesetround(FE_UPWARD); tables();
  // args: scase mode sub a0 a1 b0 b1 na nb maxdepth seconds [c0 c1]
  int sc=argv[1][0]=='@'?7:atoi(argv[1]); K=I(sc==5?1.0:3.0); SV=I(1.0)/K;
  if(sc==7){ FILE*f=fopen(argv[1]+1,"r"); double q[8],x; for(int i=0;i<8;i++) if(fscanf(f,"%lf",&q[i])!=1) return 1; double e=4e-16; SV=I(q[0])*I(-(e-1),1+e,0); K=I(1.0)/SV; J0=q[2]; nM=3; Mq[0]=0;Mq[1]=q[3];Mq[2]=q[4]; Mc[0]=I(q[1]);Mc[1]=I(q[5]);Mc[2]=I(q[6]); nP=(int)q[7]; for(int i=0;i<nP;i++){if(fscanf(f,"%lf",&x)!=1)return 1; pc[i]=x;} fclose(f); if(pc[0]!=q[6])return 1; }
  else  if(sc==5){J0=1;nM=3;double m[]={0,1,2.25};I c[]={I(.3540424888,.3540424904,0),I(.32784),I(.3095)};for(int i=0;i<3;i++){Mq[i]=m[i];Mc[i]=c[i];} nP=6;double p[]={0.3095,-0.0036,-0.1053,0.1749,-0.1767,0.0491};for(int i=0;i<6;i++)pc[i]=p[i];
    USEW=true; double w[]={.0120,.0139,.660,.673,.32,.35,2.93,3.02};for(int i=0;i<8;i++)WB[i]=w[i];}
  else {J0=.6;nM=3;double m[]={0,.5,1.6};I c[]={I(.2707336512,.2707336515,0),I(.2595),I(.2269)};for(int i=0;i<3;i++){Mq[i]=m[i];Mc[i]=c[i];} nP=5;double p[]={0.2269,-0.0336,0.0274,-0.0342,-0.0066};for(int i=0;i<5;i++)pc[i]=p[i];
    USEW=true; double w[]={.0120,.0139,.257,.269,.32,.35,.98,1.006};for(int i=0;i<8;i++)WB[i]=w[i];}
  Box b0;int mode=atoi(argv[2]);int sub=atoi(argv[3]);double a0=atof(argv[4]),a1=atof(argv[5]),bb0=atof(argv[6]),bb1=atof(argv[7]);int na=atoi(argv[8]),nb=atoi(argv[9]),md=atoi(argv[10]);double sec=atof(argv[11]);double c0=argc>13?atof(argv[12]):0,c1=argc>13?atof(argv[13]):0;
  double slope=argc>14?atof(argv[14]):0; if(argc>15)BMIN=atof(argv[15]); vector<Box> S; for(int i=0;i<na;i++)for(int j=0;j<nb;j++){ double l=a0+(a1-a0)*i/na,h=a0+(a1-a0)*(i+1)/na,l2=bb0+(bb1-bb0)*j/nb,h2=bb0+(bb1-bb0)*(j+1)/nb; double m=.5*(l+h),r=max(h-m,m-l)*(1+1e-12)+1e-15,m2=.5*(l2+h2),r2=max(h2-m2,m2-l2)*(1+1e-12)+1e-15; S.push_back({m,r,m2,r2,.5*(c0+c1),.5*(c1-c0)*(1+1e-12),mode,sub,0,slope});}
  long ok=0,fail=0,n=0;double T0=clock(),tm=0;int whyc[12]={0}; int shown=0;
  while(S.size()){ Box q=S.back();S.pop_back();n++;double te=0;int why=0; int r=check(q,te,why);
    if(r==OK){ok++;tm=max(tm,te);}
    else{ whyc[why]++; if(q.dep>=md){fail++; if(shown++<8)printf("  FAIL a=%.6f+-%.1e b=%.6f+-%.1e c=%.4f why=%d t=%.3f\n",q.a,q.ra,q.b,q.rb,q.c,why,te);}
      else{ Box p=q;p.dep++; if(q.m!=0)p.rb=p.rb*(1+1e-12)+4e-15; Box q0=q; (void)q0; // split the widest scaled direction alternately
        if((q.mode==4||q.mode==5)&&(q.dep%3==2)){p.rc=q.rc/2*(1+1e-12)+4e-15;p.c=q.c-q.rc/2;S.push_back(p);p.c=q.c+q.rc/2;S.push_back(p);}
        else if((q.mode==3||q.mode>=6)? DB>=DA : q.dep%2==0){p.rb=q.rb/2*(1+1e-12)+4e-15;p.b=q.b-q.rb/2;S.push_back(p);p.b=q.b+q.rb/2;S.push_back(p);}
        else{p.ra=q.ra/2*(1+1e-12)+4e-15;p.a=q.a-q.ra/2;p.b=q.b-q.m*(q.ra/2);S.push_back(p);p.a=q.a+q.ra/2;p.b=q.b+q.m*(q.ra/2);p.rb=q.rb*(1+1e-12)+4e-15;S.push_back(p);} } }
    if((clock()-T0)/CLOCKS_PER_SEC>sec){printf("TIMEOUT left %zu at a=%.9f+-%.1e b=%.9f+-%.1e dep %d ",S.size(),q.a,q.ra,q.b,q.rb,q.dep);break;} }
  if(nW)printf("[W hits %ld: z %.5f %.5f u %.5f %.5f v/z %.5f %.5f X %.5f %.5f] ",nW,Wr[0],Wr[1],Wr[2],Wr[3],Wr[4],Wr[5],Wr[6],Wr[7]);
  printf("s=%s mode %d sub %d [%.10g,%.10g]x[%.10g,%.10g] c[%g,%g]: %s ok=%ld fail=%ld boxes=%ld tmax=%.3f why:%d %d %d %d %d %d %d %d time %.1f\n",sc==7?argv[1]:sc==5?"1(sharp)":"1/3(sharp)",mode,sub,a0,a1,bb0,bb1,c0,c1,(fail==0&&S.empty())?"CERTIFIED":"NOT DONE",ok,fail,n,tm,whyc[1],whyc[2],whyc[3],whyc[4],whyc[5],whyc[6],whyc[7],whyc[8],(clock()-T0)/CLOCKS_PER_SEC);
}
