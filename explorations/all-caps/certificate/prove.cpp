// Rigorous check of the sign conditions for linear stars p=s(eps-eps0), all s=cap in [0,1], phi=theta/s in [0,1]. See NOTES at the end of the file.
// Compile: g++ -O3 -march=native -frounding-math -std=c++17 prove.cpp -o prove
#include "tm.h"
#include <vector>
#include <ctime>
#include <cstring>
using namespace std;
#ifndef DEGP
#define DEGP 5
#endif
#ifndef DEGC
#define DEGC 4
#endif
const int N=12, NS=4;
typedef TM<2,DEGP,NS> T2; typedef TM<3,DEGC,0> T3;
// ---------- power series in time with T2 coefficients, plus remainder: f(t)=sum_{k<N} c[k] t^k + t^N*rem, t in [0,h] ----------
struct Ser{ T2 c[N]; I rg[N]; I rem, pr; }; // rg=ranges of c, pr=range of the polynomial part on [0,h]
static double Hs; static I PW[2*N]; // PW[k]=[0,h]^k
static void setH(double h){ Hs=h; PW[0]=I(1.0); double p=1; for(int k=1;k<2*N;k++){p*=h;PW[k]=iv(0,p);} }
static void ranges(Ser&a){ for(int k=0;k<N;k++)a.rg[k]=rng(a.c[k]); a.pr=I(0.0); for(int k=N-1;k>=0;k--)a.pr=a.pr*iv(0,Hs)+a.rg[k]; }
static I full(const Ser&a){return a.pr+PW[N]*a.rem;}
static T2 conv(const Ser&a,const Ser&b,int n){T2 r=a.c[0]*b.c[n];for(int i=1;i<=n;i++)r=r+a.c[i]*b.c[n-i];return r;}
static I overflow(const Ser&a,const Ser&b){ I s(0.0); for(int i=1;i<N;i++)for(int j=N-i;j<N;j++) s=s+a.rg[i]*b.rg[j]*PW[i+j-N]; return s;}
static void mulrem(Ser&r,const Ser&a,const Ser&b,I ov){ r.rem=ov+a.pr*b.rem+a.rem*full(b); }
// ---------- the vector field ----------
// state u: 0 V, 1 Y, 2 Xi=X/s, 3 C.  v=th r2 V, y=th^2 r2 Y, z=th r2 Z, Z=1-phi+phi Y, th=s phi, chi=th r2 C
struct Par{ T2 s,f,th,f1; I si,fi,thi,f1i; T3 s3,f3; };
struct Work{ Ser R,Z,A1,w1,RV,d,E,H1,g1,Rw,p1,BE,yy,gg,br,XB,XC,RC,su,sE,om,tC,Ft[4],u[4]; };
static void order(Work&W,const Par&P,int k){ // all intermediates at order k from states 0..k
  Ser*u=W.u; T2 thY=P.th*u[1].c[k]; I two(2.0);
  W.Z.c[k]=P.f*u[1].c[k]; if(k==0)W.Z.c[0]=W.Z.c[0]+P.f1;
  W.A1.c[k]=u[0].c[k]+thY; W.w1.c[k]=W.Z.c[k]+thY;
  W.RV.c[k]=conv(W.R,u[0],k); W.d.c[k]=(P.th*W.RV.c[k])*I(-2.0); if(k==0)W.d.c[0]=W.d.c[0]+T2(1.0);
  if(k==0) W.E.c[0]=inv(W.d.c[0]); else { T2 r=W.d.c[1]*W.E.c[k-1]; for(int j=2;j<=k;j++) r=r+W.d.c[j]*W.E.c[k-j]; W.E.c[k]=-(W.E.c[0]*r); }
  W.H1.c[k]=conv(W.R,W.A1,k); W.g1.c[k]=conv(W.H1,W.E,k); W.Rw.c[k]=conv(W.R,W.w1,k); W.p1.c[k]=conv(W.Rw,W.E,k); W.BE.c[k]=conv(W.RV,W.E,k);
  W.yy.c[k]=conv(W.w1,W.g1,k); W.gg.c[k]=conv(W.g1,W.g1,k);
  W.br.c[k]=P.f*W.g1.c[k]-P.th*(W.g1.c[k]+W.p1.c[k])-u[2].c[k]; if(k==0)W.br.c[0]=W.br.c[0]+T2(3.0);
  W.XB.c[k]=conv(u[2],W.br,k); W.XC.c[k]=conv(u[2],u[3],k); W.RC.c[k]=conv(W.R,u[3],k);
  W.su.c[k]=u[0].c[k]+W.w1.c[k]+thY; W.sE.c[k]=conv(W.su,W.E,k); W.om.c[k]=-(P.th*W.RC.c[k]); if(k==0)W.om.c[0]=W.om.c[0]+T2(1.0);
  W.tC.c[k]=conv(W.sE,W.om,k);
  W.Ft[0].c[k]=W.Z.c[k]-u[0].c[k]*I(3.0);
  W.Ft[1].c[k]=-W.yy.c[k];
  W.Ft[2].c[k]=W.XB.c[k]-P.f*((P.th*W.gg.c[k])+(W.g1.c[k]+W.BE.c[k])*two);
  W.Ft[3].c[k]=W.tC.c[k]-W.XC.c[k]-u[3].c[k]*two; }
struct Ov{ I RV,Ed,H1,g1,Rw,p1,BE,yy,gg,XB,XC,RC,sE,tC; };
static void prep(Work&W,Ov&o){ Ser*l[]={&W.R,&W.Z,&W.A1,&W.w1,&W.RV,&W.d,&W.E,&W.H1,&W.g1,&W.Rw,&W.p1,&W.BE,&W.yy,&W.gg,&W.br,&W.XB,&W.XC,&W.RC,&W.su,&W.sE,&W.om,&W.tC,&W.u[0],&W.u[1],&W.u[2],&W.u[3],&W.Ft[0],&W.Ft[1],&W.Ft[2],&W.Ft[3]}; for(Ser*s:l)ranges(*s);
  o.RV=overflow(W.R,W.u[0]);o.Ed=overflow(W.E,W.d);o.H1=overflow(W.R,W.A1);o.g1=overflow(W.H1,W.E);o.Rw=overflow(W.R,W.w1);o.p1=overflow(W.Rw,W.E);o.BE=overflow(W.RV,W.E);o.yy=overflow(W.w1,W.g1);o.gg=overflow(W.g1,W.g1);o.XB=overflow(W.u[2],W.br);o.XC=overflow(W.u[2],W.u[3]);o.RC=overflow(W.R,W.u[3]);o.sE=overflow(W.su,W.E);o.tC=overflow(W.sE,W.om); }
static void remainders(Work&W,const Par&P,const Ov&o){ // remainder of every intermediate and of the field, given u[i].rem and R.rem
  Ser*u=W.u; I thY=P.thi*u[1].rem; W.Z.rem=P.fi*u[1].rem; W.A1.rem=u[0].rem+thY; W.w1.rem=W.Z.rem+thY;
  mulrem(W.RV,W.R,u[0],o.RV); W.d.rem=P.thi*W.RV.rem*I(-2.0);
  { I r=o.Ed+W.E.pr*W.d.rem; W.E.rem=-(r*inv(full(W.d))); } // E_poly*d=1+t^N r  =>  1/d=E_poly - t^N r/d
  mulrem(W.H1,W.R,W.A1,o.H1); mulrem(W.g1,W.H1,W.E,o.g1); mulrem(W.Rw,W.R,W.w1,o.Rw); mulrem(W.p1,W.Rw,W.E,o.p1); mulrem(W.BE,W.RV,W.E,o.BE);
  mulrem(W.yy,W.w1,W.g1,o.yy); mulrem(W.gg,W.g1,W.g1,o.gg); W.br.rem=P.fi*W.g1.rem-P.thi*(W.g1.rem+W.p1.rem)-u[2].rem;
  mulrem(W.XB,u[2],W.br,o.XB); mulrem(W.XC,u[2],u[3],o.XC); mulrem(W.RC,W.R,u[3],o.RC); W.su.rem=u[0].rem+W.w1.rem+thY; mulrem(W.sE,W.su,W.E,o.sE);
  W.om.rem=-(P.thi*W.RC.rem); mulrem(W.tC,W.sE,W.om,o.tC);
  W.Ft[0].rem=W.Z.rem-u[0].rem*I(3.0); W.Ft[1].rem=-W.yy.rem; W.Ft[2].rem=W.XB.rem-P.fi*(P.thi*W.gg.rem+(W.g1.rem+W.BE.rem)*I(2.0)); W.Ft[3].rem=W.tC.rem-W.XC.rem-u[3].rem*I(2.0); }
// find rem boxes with Picard(rem) inside rem.  sing: centre step 2u w'=F ; else w'=F
static bool enclose(Work&W,const Par&P,bool sing,T2*top){ static thread_local Ov o; prep(W,o); I r[4],lead[4]; I in=I(1.0)/I((double)N), in1=I(1.0)/I((double)(N+1));
  for(int i=0;i<4;i++){ if(!sing){top[i]=W.Ft[i].c[N-1]*in; lead[i]=rng(top[i]);} else lead[i]=I(0.0); r[i]=lead[i]; if(bad(r[i])||mg(r[i])>1e14)return false; }
  for(int it=0;it<25;it++){ for(int i=0;i<4;i++)W.u[i].rem=r[i]; remainders(W,P,o); if(BADF)return false; I y[4]; bool ok=true;
    for(int i=0;i<4;i++){ y[i]= sing? W.Ft[i].rem*(I(1.0)/I(2.0*N)) : lead[i]+iv(0,Hs)*W.Ft[i].rem*in1; if(bad(y[i])||mg(y[i])>1e15)return false; if(!(y[i].h<=r[i].h&&y[i].n<=r[i].n))ok=false; }
    if(ok){ for(int i=0;i<4;i++)W.u[i].rem=y[i]; if(!sing) remainders(W,P,o); return true; } // y again lies in the invariant set
    for(int i=0;i<4;i++){ I q=hull(r[i],y[i]); double w=(it<3?0.1:0.5)*(q.h+q.n)+1e-13; r[i]=q+iv(-w,w);} }
  return false; }
// ---------- conditions ----------
static T3 lift(const T2&a){ T3 r; double o=0; for(int i=0;i<a.NC;i++){ if(a.tb.dg[i]<=DEGC){ int e[3]={a.tb.ex[i][0],a.tb.ex[i][1],0}; for(int l=T3::tb.start[a.tb.dg[i]];l<T3::tb.start[a.tb.dg[i]+1];l++) if(T3::tb.ex[l][0]==e[0]&&T3::tb.ex[l][1]==e[1]) {r.c[l]=a.c[i];break;} } else o+=mg(a.c[i]); } for(int k=0;k<NS;k++)o+=mg(a.e[k]); r.c[0]=r.c[0]+iv(-o,o); return r; }
static T3 at(const Ser&a,const T3*L,double t0,double t1){ double m=.5*(t0+t1),d=max(t1-m,m-t0); T3 t(m); t.c[T3::tb.lin[2]]=I(d); T3 r=L[N-1]; for(int k=N-2;k>=0;k--) r=r*t+L[k]; I tt=iv(t0,t1),p(1.0); for(int k=0;k<N;k++)p=p*tt; r.c[0]=r.c[0]+p*a.rem; return r; }
static int NEG=0; static double CT=0; // NEG: negative controls (2,3). CT: also prove T >= CT*(b+n^2)*(1+K^2) where P>=0
static bool DQ=false; static double QA,QB;
static double Tm,Fm,Um,Lm; // record minima
struct Cond{ I lam,sig; bool ok; int why; double x; };
static Cond conditions(const Par&P,const T3*u,const T3&R){ Cond c; c.ok=false; c.why=0; const T3 one(1.0),two(2.0); const T3&s=P.s3,&f=P.f3; T3 th=s*f; const T3&V=u[0],&Y=u[1],&Xi=u[2],&C=u[3];
  T3 thY=th*Y, Z=one-f+f*Y, w1=Z+thY, A1=V+thY, thR=th*R; T3 d=one-two*thR*V, E=inv(d), q=tsqrt(d); if(BADF){c.why=1;return c;} T3 iq=q*E;
  T3 A1E=A1*E, g1=R*A1E, G=f*g1, g=s*G, w1E=w1*E, wE=thR*w1E;
  T3 nu=A1*iq, n=thR*nu, a=q+n, U=Z-V; if(!(rng(U).lo()>0)){c.why=2;return c;} // z>v
  T3 iA=inv(A1), ia=inv(a), iU=inv(U); if(BADF){c.why=3;return c;} if(!(rng(A1).lo()>0&&rng(a).lo()>0&&rng(q).lo()>0)){c.why=3;return c;} T3 inu=q*iA; // 1/nu
  T3 D=Xi-G, thYi=thY*inu, N1=(two*thYi+n-two*a)*iq, wn=w1E*inu, NK=D*N1+a*Xi*wn; // 1/(q^2)=E is inside w1E
  T3 A=one+two*thR*thY, n2=n*n, N2=NK*NK, DN=D*NK, D2=D*D; T3 F=A*N2+(one-two*n2)*DN+two*D2; I rF=rng(F); if(!(rF.lo()>0)){c.why=4;return c;}  // R>0
  T3 rn=R*nu*nu; // y=th^2 R Y, n^2=th^2 R * rn
  T3 be=two*Y+rn, a2=a*a, Pp=two*Y-rn; I rP=rng(Pp);
  if(rP.h>=0){ T3 b=thR*th*be; T3 T=two*be*D2+two*rn*(one-b)*DN-N2*(a2*be-T3(4.0)*a2*rn+two*rn*n2); I rT0=rng(T); if(CT!=0) T=T-T3(CT)*(be+rn)*(N2+D2); I rT=rng(T); if(!(rT.lo()>0)){c.why=5;return c;} Tm=min(Tm,rT.lo()); if(DQ)printf("QT %.17g %.17g %.17g %.17g\n",QA,QB,rT0.lo(),rT0.h); }
  T3 om=one-thR*C; if(!(rng(om).lo()>0)){c.why=6;return c;}
  T3 Ra=ia*(T3(4.0)*D2-two*a2*N2-T3(4.0)*n2*DN)-n*F*ia*ia+two*n*N2;
  T3 iqU=iq*iU, sig=iq*(nu*Ra*om*iqU+f*rn*F*C*ia*iU*iU);
  T3 iaq=ia*iq, lam=two*(T3(3.0)-g-wE-Xi)+two*A*iaq*(N1+a*wn)+(one-two*n2)*iaq-one-D;
  c.lam=rng(lam); c.sig=rng(sig); if(DQ)printf("Q %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n",QA,QB,rP.lo(),rP.h,rF.lo(),rF.h,c.lam.lo(),c.lam.h,c.sig.lo(),c.sig.h,rng(U).lo(),rng(U).h);
  if(NEG==2) c.sig=c.sig-I(8.0); if(NEG==3&&!(c.sig.lo()>0)){c.why=14;return c;} if(BADF||bad(c.lam)||bad(c.sig)){c.why=7;return c;} Fm=min(Fm,rF.lo()); Um=min(Um,rng(U).lo()); c.ok=true; return c; }
// ---------- one cell ----------
static bool DUMP=false; static double PS,PF; // local coordinates of a test point
static I evalpt(const T2&a){ I x[2]={I(PS),I(PF)}, s(0.0); for(int i=0;i<a.NC;i++){ I p=a.c[i]; for(int v=0;v<2;v++)for(int e=0;e<a.tb.ex[i][v];e++)p=p*x[v]; s=s+p;} double o=0; for(int k=0;k<NS;k++)o+=mg(a.e[k]); return s+iv(-o,o); }
static void refresh(T2*u){ for(int i=0;i<4;i++){ double q=0; for(int j=0;j<T2::NC;j++){ double m=.5*(u[i].c[j].h-u[i].c[j].n); I d=u[i].c[j]-I(m); q+=mg(d); u[i].c[j]=I(m);} for(int k=0;k<NS;k++){q+=mg(u[i].e[k]);u[i].e[k]=I(0.0);} u[i].e[i]=I(q);} }
struct Out{bool ok;int why;double x;char ev;int steps;double r2,eta;};
static double U0=0.25, H0=0.0625; static int SUB=1;
static Out run(double sc,double sr,double fc,double fr){ Out out{false,0,0,'?',0,0,0}; BADF=false; Tm=Fm=Um=Lm=1e300; static Work W; Par P;
  P.s=T2(sc);P.s.c[T2::tb.lin[0]]=I(sr);P.f=T2(fc);P.f.c[T2::tb.lin[1]]=I(fr);P.th=P.s*P.f;P.f1=T2(1.0)-P.f; P.si=iv(max(0.,-(sr-sc)),sc+sr);P.fi=iv(max(0.,-(fr-fc)),fc+fr);P.thi=P.si*P.fi;P.f1i=I(1.0)-P.fi;
  P.s3=T3(sc);P.s3.c[T3::tb.lin[0]]=I(sr);P.f3=T3(fc);P.f3.c[T3::tb.lin[1]]=I(fr);
  // centre: time variable is r2 itself
  setH(U0); for(int k=0;k<N;k++)W.R.c[k]=T2(k==1?1.0:0.0); W.R.rem=I(0.0);
  W.u[0].c[0]=T2(I(1.0)/I(3.0));W.u[1].c[0]=T2(1.0);W.u[2].c[0]=T2(3.0);W.u[3].c[0]=(T2(I(4.0)/I(3.0))+P.th*I(2.0))*(I(1.0)/I(5.0)); order(W,P,0);
  for(int k=1;k<N;k++){ for(int i=0;i<4;i++)W.u[i].c[k]=T2(0.0); static const int seq[4]={1,0,2,3}, ci[4]={3,0,3,5}; for(int j=0;j<4;j++){int i=seq[j]; order(W,P,k); W.u[i].c[k]=W.Ft[i].c[k]*(I(1.0)/I((double)(2*k+ci[i])));} order(W,P,k); }
  T2 top[4]; if(BADF||!enclose(W,P,true,top)){out.why=20;return out;}
  double ell; { static T3 L[4][N]; for(int i=0;i<4;i++)for(int k=0;k<N;k++)L[i][k]=lift(W.u[i].c[k]);
    const int M=10; double de=0.125; I ub[M+1]; ub[0]=I(U0); I q=iexp(I(-2*de)); for(int j=1;j<=M;j++)ub[j]=ub[j-1]*q;
    for(int j=M;j>=0;j--){ double t0=j==M?0:ub[j+1].lo(), t1=min(ub[j].h,U0); T3 u[4]; for(int i=0;i<4;i++)u[i]=at(W.u[i],L[i],t0,t1); double m=.5*(t0+t1),d=max(t1-m,m-t0); T3 R(m);R.c[T3::tb.lin[2]]=I(d);
      QA=t0;QB=t1;DQ=DUMP; Cond c=conditions(P,u,R); DQ=false; if(!c.ok){out.why=c.why;out.x=-9-j;return out;}
      if(!(rng(u[1]).lo()>0&&rng(u[2]).lo()>0)){out.why=13;return out;} // no event inside the centre step
      if(j==M){ if(!(c.lam.h<0&&c.sig.lo()>0)){out.why=8;return out;} ell=(I(c.sig.lo())/I(-c.lam.lo())).lo(); }
      else { I y=I(c.lam.lo())*I(de); ell=(I(ell)*iexp(y)+I(c.sig.lo())*I(de)*iexm(y)).lo(); } if(!(ell>0)||BADF){out.why=9;out.x=-9-j;return out;} Lm=min(Lm,ell); } }
  T2 x[4]; for(int i=0;i<4;i++){ T2 s=W.u[i].c[N-1]; for(int k=N-2;k>=0;k--) s=s*I(U0)+W.u[i].c[k]; I p(1.0); for(int k=0;k<N;k++)p=p*I(U0); s.c[0]=s.c[0]+p*W.u[i].rem; x[i]=s; }
  I r2(U0); double t=0; bool ypos=true, xpos=true;
  for(int st=0;st<400;st++){ refresh(x); I rv[4]; for(int i=0;i<4;i++){rv[i]=rng(x[i]); if(bad(rv[i])||mg(rv[i])>1e3){out.why=10;out.x=t;return out;}}
    if(DUMP){printf("D %.17g %.17g",t,r2.h);for(int i=0;i<4;i++){I p=evalpt(x[i]);printf(" %.17g %.17g %.17g %.17g",p.lo(),p.h,rv[i].lo(),rv[i].h);}printf(" %.17g\n",ell);}
    // exits: at every parameter point Y<0 or Xi<0 has already occurred (Y=1, Xi=3 at the centre)
    { bool ex=false; char ev='?'; if(rv[2].h<0){ex=true;ev=ypos?'X':'m';} else if(rv[1].h<0){ex=true;ev=xpos?'y':'m';} else { for(double k=.25;k<=1024&&!ex;k*=2) if(rng(x[2]+x[1]*I(k)).h<0){ex=true;ev='m';} } if(ex){out.ok=true;out.ev=ev;out.x=t;out.r2=r2.h;out.eta=ell;return out;} }
    double h=H0; bool got=false; for(int tr=0;tr<6&&!got;tr++,h*=.5){ setH(h); BADF=false; I p=r2; for(int k=0;k<N;k++){W.R.c[k]=T2(p); p=p*I(2.0)*(I(1.0)/I((double)(k+1)));} W.R.rem=p*iexp(iv(0,2*h));
      for(int i=0;i<4;i++)W.u[i].c[0]=x[i]; I rk; for(int k=0;k<N;k++){ order(W,P,k); if(BADF)break; if(k<N-1){rk=I(1.0)/I((double)(k+1)); for(int i=0;i<4;i++)W.u[i].c[k+1]=W.Ft[i].c[k]*rk;} }
      if(!BADF&&enclose(W,P,false,top)){ bool sm=true; double hn=1; for(int k=0;k<N+1;k++)hn*=h; for(int i=0;i<4;i++) if(mg(W.Ft[i].rem)*hn>1e-6)sm=false; if(sm||tr==5)got=true; } if(got)break; }
    if(!got){out.why=11;out.x=t;return out;}
    static T3 L[4][N]; for(int i=0;i<4;i++)for(int k=0;k<N;k++)L[i][k]=lift(W.u[i].c[k]);
    { I yr=full(W.u[1]), xr=full(W.u[2]); if(!(yr.lo()>0))ypos=false; if(!(xr.lo()>0))xpos=false; }
    for(int j=0;j<SUB;j++){ double t0=h*j/SUB,t1=h*(j+1)/SUB; T3 u[4]; for(int i=0;i<4;i++)u[i]=at(W.u[i],L[i],t0,t1);
      double m=.5*(t0+t1),d=.5*(t1-t0); T3 e(I(2.0)*I(m)); e.c[T3::tb.lin[2]]=I(2.0)*I(d); T3 R(1.0); for(int k=8;k>=1;k--) R=T3(1.0)+R*e*(I(1.0)/I((double)k)); { double g=2*h,p=2; for(int k=1;k<=9;k++)p*=g/k; R.c[0]=R.c[0]+iv(-p,p);} R=R*r2; // exp(2t), tail (2h)^9/9!*2
      QA=t+t0;QB=t+t1;DQ=DUMP; Cond c=conditions(P,u,R); DQ=false; if(!c.ok){out.why=c.why;out.x=t;return out;}
      double dt=h/SUB; I y=I(c.lam.lo())*I(dt); ell=(I(ell)*iexp(y)+I(c.sig.lo())*I(dt)*iexm(y)).lo(); if(BADF||!(ell>0)){out.why=9;out.x=t;return out;} Lm=min(Lm,ell); }
    I hI(h); I hp=I(1.0); for(int k=0;k<N+1;k++)hp=hp*hI; I in1=I(1.0)/I((double)(N+1));
    for(int i=0;i<4;i++){ T2 s=top[i]; for(int k=N-1;k>=0;k--) s=s*hI+W.u[i].c[k]; s.c[0]=s.c[0]+hp*in1*W.Ft[i].rem; x[i]=s; }
    r2=r2*iexp(I(2*h)); t+=h; out.steps++; }
  out.why=12; return out; }
static double strtoD(const char*s){return atof(s);}
int main(int argc,char**argv){
  fesetround(FE_UPWARD); { volatile double a=1,b=3; volatile double up=a/b; volatile double dn=-((-a)/b); I t=I(1.0)/I(3.0); if(!(dn<up)||!(t.lo()<t.h)){puts("rounding mode not honoured");return 2;} }
  if(argc>1&&!strcmp(argv[1],"dump")){ // dump ls is lf jf ps pf : cell (is,jf) at levels, local test point (ps,pf)
    int ls=atoi(argv[2]);double is=strtoD(argv[3]);int lf=atoi(argv[4]);double jf=strtoD(argv[5]);PS=atof(argv[6]);PF=atof(argv[7]);DUMP=true;
    double hs=ldexp(1,-ls),hf=ldexp(1,-lf); Out o=run((is+.5)*hs,.5*hs,(jf+.5)*hf,.5*hf); printf("END ok=%d why=%d x=%.4f ev=%c steps=%d r2=%.4f eta=%.4g\n",o.ok,o.why,o.x,o.ev,o.steps,o.r2,o.eta); return 0; }
  // prove L shard nshards maxdepth outfile [neg [CT]]: start from the 2^L x 2^L grid on [0,1]^2
  int L=atoi(argv[1]),sh=atoi(argv[2]),ns=atoi(argv[3]),md=atoi(argv[4]); FILE*f=fopen(argv[5],"w"); if(argc>6)NEG=atoi(argv[6]); if(argc>7)CT=atof(argv[7]);
  struct Cell{int ls;long i;int lf;long j;}; vector<Cell> S; for(long i=0;i<(1L<<L);i++)for(long j=0;j<(1L<<L);j++) if((i*7+j)%ns==sh) S.push_back({L,i,L,j});
  long ok=0,fail=0,tried=0; int wh[24]={0}; clock_t T0=clock(); double gT=1e300,gF=1e300,gU=1e300,gL=1e300;
  while(S.size()){ Cell c=S.back();S.pop_back(); tried++; double hs=ldexp(1,-c.ls),hf=ldexp(1,-c.lf); Out o=run((c.i+.5)*hs,.5*hs,(c.j+.5)*hf,.5*hf);
    if(o.ok){ok++; fprintf(f,"OK %d %ld %d %ld %c %.4f %d %.4g\n",c.ls,c.i,c.lf,c.j,o.ev,o.r2,o.steps,Lm); gT=min(gT,Tm);gF=min(gF,Fm);gU=min(gU,Um);gL=min(gL,Lm);}
    else { wh[o.why]++; if(c.ls+c.lf>=md){fail++; fprintf(f,"FAIL %d %ld %d %ld why=%d x=%.3f\n",c.ls,c.i,c.lf,c.j,o.why,o.x);}
      else if(c.lf<=c.ls){S.push_back({c.ls,c.i,c.lf+1,2*c.j});S.push_back({c.ls,c.i,c.lf+1,2*c.j+1});} else {S.push_back({c.ls+1,2*c.i,c.lf,c.j});S.push_back({c.ls+1,2*c.i+1,c.lf,c.j});} }
    fflush(f); }
  fprintf(f,"DONE ok=%ld fail=%ld tried=%ld minT %.4g minF %.4g minU %.4g mineta %.4g time %.1f why",ok,fail,tried,gT,gF,gU,gL,(double)(clock()-T0)/CLOCKS_PER_SEC); for(int i=0;i<24;i++)if(wh[i])fprintf(f," %d:%d",i,wh[i]); fprintf(f,"\n"); fclose(f); }
/* NOTES. What a leaf marked OK means, and why it gives (H*) of PROOF.md section 5.
Variables (eps_c=1, rho=4 pi r^2, th=theta=s phi, r2=rho/th; PROOF.md has rho_s=phi r2, V the same, its Y = phi times ours):
  v=th r2 V, y=th^2 r2 Y, z=th r2 Z, Z=1-phi+phi Y, X=s Xi, 1-omega=th r2 C, U=Z-V, D=Xi-G, G=g/s, K=tan t=NK/D (NK and D never both 0, as F>0).
Certified on every leaf, at every point from the centre up to and including the first of Y=0 or Xi=0 (and a little beyond):
  (i) 1-2v>0, z>v, omega>0, D^2 R a/n^2=F>0;   (ii) T1 D^2/(th^2 r2)>0 wherever P>=0;   (iii) ell>0, where ell is a lower bound for eta.
Hand steps (identities checked in sym.py and sym16.py). d=derivative in central pressure at fixed r, eps_0; z0=rho(1-phi)>0 as phi<1.
 1. X=g+dy/dv solves the X equation and k0X->3, so da=X dv/q. (dv)'=dv(k0(X-g)-1), so dv>0 while X is finite. X is finite while positive (enclosed).
    (da,dy/w) is a multiple of the mode (A,B), so A=0 iff X=0: the end x_e of PROOF.md is the first of Y=0 or Xi=0.
 2. W=P dq-q_tau da=2 s z0 dv omega/q, and omega'=k0X(1-omega)-(g+wE)omega. So W>0 by (i).
 3. H=dm+R dq/(z-v) obeys H_tau=R_m H+R_a|_{q,m} W/(z-v)-R M/(z-v)^2, M=-2 z0 dv(1-omega). eta=H D^2/(2 s z0 dv) obeys eta'=lam eta+sig, with lam, sig regular
    at D=0, and the formula for c in step 4 extends there by continuity. H=O(rho^2) at the centre, so eta is the bounded solution there and eta>=min sig/max(-lam) on the first slice; later slices use the scalar comparison.
    Hence H D^2>0, i.e. C=R dq-q_tau dm=(z-v)H>0 in the projective sense, on all of S.
 4. c=n (d_a m)/R=n C/(W R)=a q U eta/(omega nu F). All factors are positive, so c>0 on all of S. This contains (I2).
 5. h=1-cP/n=S (z-v)/(R W), S=R da-P dm. For f=S/P, f_tau=R_m f+2n T1 W/(a P^2). f=O(rho^2) at the centre and R_m->3, so the homogeneous part
    vanishes and T1>0 gives S>0 on the first interval with P>0. If another began, S=R da>0 at P=0 and the same argument runs. So h>0 where P>0: (I1).
 6. P<=0: h>=1 from c>0, so S>0 there too.
At phi=1 S and C vanish identically (z0=0); that edge isn't in S. The certified facts (i)-(iii) hold there as limits.
Centre step: 2u w'=F(u,w) in u=r2 on [0,1/4]; w=p+u^N rho, rho(u)=int_0^1 tau^(N-1)/2 f(u tau)dtau lies in f/(2N); the program checks f(box)/(2N) inside box. */
