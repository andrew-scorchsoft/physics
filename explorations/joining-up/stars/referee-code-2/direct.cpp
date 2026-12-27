/* Second, independent bounded check of condition (H) for s=1 and of C<0.31259. The formulas are derived in ../REFEREE-2.md, section 3.
   Different from ../referee-code/bounded.py in every layer:
   - what is tested: H1 itself, through the derivative of the family of candidates. No c, h, Om, T1 or lower bound L (AC (16), Lemma 10).
   - variables: nu=n/R, Y, X=tan((t-3pi/4)/2) (X=-1 at t=pi/4, no pole before t=7pi/4), R, plus the family derivatives
     D=da/R, E=dn/R, F=dt+sin2t dn/n, rho=dR/R; independent variable tau.
   - arithmetic: intervals of doubles with directed rounding, +-*:/ and sqrt only (no library sine or arctan).
   - enclosure: centre + (corner position)*vector + box, moved with an interval enclosure of the flow's derivative matrix.
   H1 = R nu^2 phi/J with phi = D r/a - Ph F, J = Nh D - Ph E, Ph=P/R, Nh=N/R. J>0 is step 1 of PROOF.md, so (H) <=> phi>=0.
   build: g++ -O2 -std=c++17 -frounding-math -ffp-contract=off -o direct direct.cpp
   usage: ./direct H [part parts] | C [part parts [10^7 Cmax]] | small | sharp | neg | test [bug] | arith */
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
/* ---- intervals: stored as (-lower, upper), so rounding is always upward ---- */
struct I{ double m,h; I():m(0),h(0){} I(double x):m(-x),h(x){} I(double l,double u):m(-l),h(u){} double lo()const{return -m;} double hi()const{return h;} };
static inline I operator+(const I&a,const I&b){I r;r.m=a.m+b.m;r.h=a.h+b.h;return r;}
static inline I operator-(const I&a){I r;r.m=a.h;r.h=a.m;return r;}
static inline I operator-(const I&a,const I&b){I r;r.m=a.m+b.h;r.h=a.h+b.m;return r;}
static inline double mx(double a,double b){return (a>=b||a!=a)?a:b;}            // keeps a NaN
static inline I operator*(const I&a,const I&b){ double al=-a.m,bl=-b.m; I r;
  r.h=mx(mx(al*bl,al*b.h),mx(a.h*bl,a.h*b.h)); r.m=mx(mx(a.m*bl,a.m*b.h),mx((-a.h)*bl,(-a.h)*b.h));
  if(!(r.h==r.h)||!(r.m==r.m)){r.m=r.h=INFINITY;} return r; }
struct Fail{};
static inline I inv(const I&a){ if(!(a.lo()>0||a.hi()<0)) throw Fail(); I r; r.h=1.0/a.lo(); r.m=(-1.0)/a.hi(); return r; }
static inline I Sqrt(const I&a){ if(!(a.lo()>0)) throw Fail(); I r; r.h=sqrt(a.h); double s=sqrt(a.lo()); r.m=-(nextafter(s,0.0)); return r; }
static inline double mag(const I&a){return mx(fabs(a.m),fabs(a.h));}
static inline double mid(const I&a){double x=0.5*(a.h-a.m); return x;}
static inline I hull(const I&a,const I&b){I r;r.m=mx(a.m,b.m);r.h=mx(a.h,b.h);return r;}
static inline bool in(const I&a,const I&b){return a.m<=b.m&&a.h<=b.h;}           // a inside b
static inline I sym(double e){return I(-e,e);}
/* ---- value + gradient ---- */
template<int G> struct Du{ I v,g[G]; };
template<int G> Du<G> operator+(const Du<G>&a,const Du<G>&b){Du<G> r;r.v=a.v+b.v;for(int i=0;i<G;i++)r.g[i]=a.g[i]+b.g[i];return r;}
template<int G> Du<G> operator-(const Du<G>&a,const Du<G>&b){Du<G> r;r.v=a.v-b.v;for(int i=0;i<G;i++)r.g[i]=a.g[i]-b.g[i];return r;}
template<int G> Du<G> operator*(const Du<G>&a,const Du<G>&b){Du<G> r;r.v=a.v*b.v;for(int i=0;i<G;i++)r.g[i]=a.g[i]*b.v+a.v*b.g[i];return r;}
template<int G> Du<G> inv(const Du<G>&a){Du<G> r;r.v=inv(a.v);I w=-(r.v*r.v);for(int i=0;i<G;i++)r.g[i]=a.g[i]*w;return r;}
template<int G> Du<G> Sqrt(const Du<G>&a){Du<G> r;r.v=Sqrt(a.v);I w=inv(r.v*I(2));for(int i=0;i<G;i++)r.g[i]=a.g[i]*w;return r;}
static void setc(I&a,const I&x){a=x;} template<int G> void setc(Du<G>&a,const I&x){a.v=x;for(int i=0;i<G;i++)a.g[i]=I(0);}
/* ---- Taylor series in tau, coefficients of type T, truncated after index ORD ---- */
const int K=8; static int ORD=0;
template<class T> struct Se{ T c[K+1]; };
template<class T> Se<T> operator+(const Se<T>&a,const Se<T>&b){Se<T> r;for(int i=0;i<=ORD;i++)r.c[i]=a.c[i]+b.c[i];return r;}
template<class T> Se<T> operator-(const Se<T>&a,const Se<T>&b){Se<T> r;for(int i=0;i<=ORD;i++)r.c[i]=a.c[i]-b.c[i];return r;}
template<class T> Se<T> operator*(const Se<T>&a,const Se<T>&b){Se<T> r;for(int i=0;i<=ORD;i++){T s=a.c[0]*b.c[i];for(int j=1;j<=i;j++)s=s+a.c[j]*b.c[i-j];r.c[i]=s;}return r;}
template<class T> Se<T> inv(const Se<T>&a){Se<T> r;r.c[0]=inv(a.c[0]);T z;setc(z,I(0));for(int i=1;i<=ORD;i++){T s=z;for(int j=1;j<=i;j++)s=s-a.c[j]*r.c[i-j];r.c[i]=s*r.c[0];}return r;}
template<class T> Se<T> Sqrt(const Se<T>&a){Se<T> r;r.c[0]=Sqrt(a.c[0]);T w=inv(r.c[0]+r.c[0]);for(int i=1;i<=ORD;i++){T s=a.c[i];for(int j=1;j<i;j++)s=s-r.c[j]*r.c[i-j];r.c[i]=s*w;}return r;}
template<class T> void setc(Se<T>&a,const I&x){setc(a.c[0],x);for(int i=1;i<=ORD;i++)setc(a.c[i],I(0));}
/* ---- the equations: u = nu, Y, X, R [, D, E, F, rho] ---- */
static int BUG=0;                                   // deliberate mistakes for the controls
template<class T> struct Aux{T n,y,a,q,ia,iv,Ph,Nh,M,s2,c2,S2,S,C,r,Th;};
template<class T> T cst(double x){T r;setc(r,I(x));return r;}
template<class T> Aux<T> aux(const T*u){ Aux<T> A; const T&v=u[0],&Y=u[1],&X=u[2],&R=u[3]; T one=cst<T>(1),two=cst<T>(2),half=cst<T>(0.5);
  A.n=R*v; A.y=R*Y; A.a=Sqrt(one+two*A.y+A.n*A.n); A.q=A.a-A.n; A.ia=inv(A.a); A.iv=inv(v); A.Ph=two*Y-A.n*v;
  A.Nh=cst<T>(4)*Y+one-A.n*v-v*A.q; A.M=A.Nh*A.iv;
  T w=inv(one+X*X),su=two*X*w,cu=(one-X*X)*w;                          // sin and cos of t-3pi/4
  A.s2=su*su-cu*cu; A.c2=two*su*cu; A.S2=(one-A.c2)*half;               // sin 2t, cos 2t, sin^2 t
  A.S=cu-su; A.C=cst<T>(0)-cu-su;                                       // sqrt2 sin t, sqrt2 cos t
  A.r=(one+two*A.y)*A.S2+(one-two*A.n*A.n)*A.s2*half+one+A.c2; A.Th=A.r*A.ia-A.M*A.s2; return A; }
/* core: the curve of corner points (Y fixed = 1/(k-1)), in the units of the outer layer */
template<int N,class T> void field(const T*u,T*f,bool core){ Aux<T> A=aux(u); const T&v=u[0],&Y=u[1],&X=u[2],&R=u[3]; T one=cst<T>(1),two=cst<T>(2);
  f[0]=A.Nh-two*A.q*v; f[1]=cst<T>(0)-(two*Y+one)*A.n; f[2]=(one+X*X)*cst<T>(0.5)*A.Th; f[3]=two*A.q*R;
  if(core){ T w=(two+inv(Y))*A.n; f[0]=f[0]+w*v; f[1]=cst<T>(0); f[3]=f[3]-w*R; }
  if(N==8){ const T&D=u[4],&E=u[5],&F=u[6],&rh=u[7]; T dy=A.a*D-A.n*E,four=cst<T>(4);
    f[4]=two*A.n*(D-two*E);
    f[5]=two*A.a*D-four*A.n*E+rh+dy+A.q*(D-E)-two*A.q*E;
    T rt=(two*A.y-one)*A.s2+(one-two*A.n*A.n)*A.c2;                     // dr/dt
    f[6]=R*A.ia*(two*A.S2*dy-two*A.n*A.s2*E)-A.r*R*D*A.ia*A.ia+(rt*A.ia-two*A.M*A.c2)*F+E*A.iv*A.ia*(two*A.r*A.c2-rt*A.s2);
    f[7]=two*R*(D-E);
    if(BUG==1) f[5]=f[5]-two*rh; if(BUG==2) f[6]=f[6]-cst<T>(3)*F; } }
/* Taylor coefficients 0..K of the solution through u */
template<int N,class T> void taylor(const T*u,Se<T>*s,bool core,int KK=K){ for(int i=0;i<N;i++)s[i].c[0]=u[i]; Se<T> f[N];
  for(int j=0;j<KK;j++){ ORD=j; field<N,Se<T>>(s,f,core); I w=inv(I(j+1)); T t; setc(t,w); for(int i=0;i<N;i++) s[i].c[j+1]=f[i].c[j]*t; } ORD=0; }
/* a set of states: c + sigma*b + r, |sigma|<=w */
template<int N> struct Set{ double c[N],b[N],r[N],w; I at(int i)const{return I(c[i])+sym(1)*(I(fabs(b[i]))*I(w)+I(r[i]));} void box(I*B)const{for(int i=0;i<N;i++)B[i]=at(i);} };
/* Picard: a box that holds every solution from B0 for tau in H (H contains 0) */
template<int N> void tube(const I*B0,const I&H,I*B,bool core){ I f[N],X[N]; for(int i=0;i<N;i++)X[i]=B0[i]; double hm=mag(H);
  for(int it=0;it<14;it++){ field<N,I>(X,f,core); bool ok=it>0; for(int i=0;i<N;i++){ B[i]=B0[i]+H*f[i]; if(!in(B[i],X[i])) ok=false; if(!(mag(B[i])<1e6)) throw Fail(); }
    if(ok) return; for(int i=0;i<N;i++) X[i]=B0[i]+H*f[i]*I(1,1)+sym(1)*(I(hm)*I(mag(f[i]))*I(0.25)+I(1e-15)); }
  throw Fail(); }
/* one rigorous step */
template<int N> Set<N> step(const Set<N>&S,double h,bool core,const I*B0,const I*B){ typedef Du<N> Dn; Se<I> p[N]; static Se<Dn> g0[N],gT[N]; I u[N];
  for(int i=0;i<N;i++)u[i]=I(S.c[i]); taylor<N,I>(u,p,core); Dn d[N];
  for(int i=0;i<N;i++){setc(d[i],B0[i]);d[i].g[i]=I(1);} taylor<N,Dn>(d,g0,core);
  for(int i=0;i<N;i++){setc(d[i],B[i]);d[i].g[i]=I(1);} taylor<N,Dn>(d,gT,core);
  /* |dU(x)/dU(0)-1| <= e^{hL}-1 on the step, L the largest row sum of the Jacobian (first Taylor coefficient of the gradient) */
  double L=0; for(int i=0;i<N;i++){double s=0;for(int j=0;j<N;j++)s=s+mag(gT[i].c[1].g[j]); L=mx(L,s);} double x=h*L; if(!(x<=1.5)) throw Fail(); double ex=x+x*x;
  I M[N][N],Mt[N][N]; for(int i=0;i<N;i++)for(int j=0;j<N;j++)Mt[i][j]=I(i==j?1:0)+sym(ex);
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){ I s(0); for(int l=0;l<N;l++) s=s+gT[i].c[K].g[l]*Mt[l][j]; for(int m=K-1;m>=0;m--) s=s*I(h)+g0[i].c[m].g[j]; M[i][j]=s; }
  Set<N> Q; Q.w=S.w; for(int i=0;i<N;i++){ I e=gT[i].c[K].v; for(int m=K-1;m>=0;m--) e=e*I(h)+p[i].c[m]; Q.c[i]=mid(e); I s(0); double rr=mag(e-I(Q.c[i])); for(int j=0;j<N;j++){ s=s+M[i][j]*I(S.b[j]); rr=rr+mag(M[i][j])*S.r[j]; }
    Q.b[i]=mid(s); rr=rr+mag(s-I(Q.b[i]))*S.w; if(!(rr<1e3)) throw Fail(); Q.r[i]=rr; }
  return Q; }
template<int N> Set<N> boxset(const I*B){Set<N> S; S.w=0; for(int i=0;i<N;i++){S.c[i]=mid(B[i]);S.b[i]=0;S.r[i]=mag(B[i]-I(S.c[i]));} return S;}
/* before the end Y>0 and G>0, where G = sqrt2 [nu q sin t - (2Y+R nu^2-2a nu) cos t] has the sign of sin(t-arctan K0) */
static I Gt(const I*u){Aux<I> A=aux(u); return u[0]*A.q*A.S-(I(2)*u[1]+A.n*u[0]-I(2)*A.a*u[0])*A.C;}
static bool ended(const I*u){ I g=Gt(u); if(u[1].hi()<0||g.hi()<0) return true; for(double w=0.125;w<200;w*=2) if((u[1]*I(w)+g).hi()<0) return true; return false; }
static double MARG=0; static bool Jok=true;
/* phi on a box: must be positive. MARG asks for more, as a control. Jok records whether the boxes show J>0 too (not needed). */
static bool signs(const I*u){ Aux<I> A=aux(u); I x=u[4]*A.r*A.ia,z=A.Ph*u[6],phi=x-z-I(MARG)*(I(mag(x))+I(mag(z))),J=A.Nh*u[4]-A.Ph*u[5]; if(!(J.lo()>0)) Jok=false; return phi.lo()>0; }
/* first step after the corner: phi=phi'=0 there exactly, so phi=tau^2 phi2(xi), phi2 = second Taylor coefficient somewhere on the tube */
static bool signs0(const I*B){ Se<I> s[8]; taylor<8,I>(B,s,false,2); ORD=2; Aux<Se<I>> A=aux(s); Se<I> phi=s[4]*A.r*A.ia-A.Ph*s[6],J=A.Nh*s[4]-A.Ph*s[5]; ORD=0; if(!(J.c[1].lo()>0)) Jok=false; return phi.c[2].lo()>0; }
static long nsteps=0;
/* follow a cell of corners to the end of the outer layer, testing the sign all the way */
static bool followH(Set<8> S,double h0,bool corner){ I B0[8],B[8];
  for(int it=0;it<3000;it++){ S.box(B0); if(!corner&&ended(B0)) return true; bool ok=false; double h=h0;
    for(int tr=0;tr<5&&!ok;tr++,h/=2){ try{ tube<8>(B0,I(0,h),B,false); if(corner?signs0(B):signs(B)){ S=step<8>(S,h,false,B0,B); ok=true; } }catch(Fail&){} }
    if(!ok) return false; corner=false; nsteps++; } return false; }
/* ---- corner curve ---- */
const double H0=1.0/64,R00=0x1p-40;
/* trapping box near the centre: R in (0,R00], nu within ev of nu0=(4Y+1)/3, X within ex of -1 */
static void curvetrap(const I&Y,double ev,double ex,I*B){ I nu0=(I(4)*Y+I(1))*inv(I(3)); B[0]=nu0+sym(ev); B[1]=Y; B[2]=I(-1)+sym(ex); B[3]=I(0,R00); I f[4],W[4];
  for(int sg=-1;sg<=1;sg+=2) for(int i:{0,2}){ for(int j=0;j<4;j++)W[j]=B[j]; W[i]=(i?I(-1):nu0)+I(sg*(i?ex:ev)); field<4,I>(W,f,true); if(!((I(sg)*f[i]).hi()<0)){printf("curve trap: face %d %d fails\n",i,sg);exit(1);} } }
struct Pt{double x; Set<4> S;};
static vector<Pt> curve(const I&Y,double ev,double ex){ I B[4],B0[4],T[4]; curvetrap(Y,ev,ex,B); B[3]=I(R00); Pt p; p.x=0; p.S=boxset<4>(B); vector<Pt> v; v.push_back(p);
  for(;;){ p.S.box(B0); tube<4>(B0,I(0,H0),T,true); p.S=step<4>(p.S,H0,true,B0,T); p.x+=H0; v.push_back(p); p.S.box(B0); if(aux(B0).Ph.hi()<0) return v; if(v.size()>3000){printf("curve did not end\n");exit(1);} } }
/* all corners with curve time in p.x+[lo,hi]: centre + sigma*(speed) + second order */
template<int N> Set<N> cell(const Pt&p,double lo,double hi){ double m=0.5*(lo+hi),w=0.5*(hi-lo); I B0[4],T[4]; Set<4> S=p.S; p.S.box(B0); if(m>0){ tube<4>(B0,I(0,m),T,true); S=step<4>(S,m,true,B0,T); }
  S.box(B0); tube<4>(B0,sym(w),T,true); Se<I> s[4]; taylor<4,I>(T,s,true,2); I c[4],f[4],g[4]; for(int i=0;i<4;i++)c[i]=I(S.c[i]); field<4,I>(c,f,true); field<4,I>(B0,g,true);
  Set<N> Q; Q.w=w; for(int i=0;i<4;i++){ Q.c[i]=S.c[i]; Q.b[i]=mid(f[i]); Q.r[i]=mag(sym(S.r[i])+I(w)*sym(mag(g[i]-I(Q.b[i])))+I(w)*I(w)*sym(mag(s[i].c[2]))); }
  if(N==8){ for(int i=4;i<8;i++){Q.c[i]=0;Q.b[i]=0;Q.r[i]=0;} Q.c[7]=-1; } return Q; }
/* corners with R in (0,R00]: run to tau=8 with R in [0,..], then a trapping box up to R=R1, then one ordinary run */
static bool small(const I&Y,double ev,double ex){ I B[8]; curvetrap(Y,ev,ex,B); B[4]=B[5]=B[6]=I(0); B[7]=I(-1); Set<8> S=boxset<8>(B);
  I B0[8],T[8]; double h=1.0/64; for(int it=0;it<512;it++){ S.box(B0); tube<8>(B0,I(0,h),T,false); if(!(it?signs(T):signs0(T))){printf("small cores: sign fails at step %d\n",it);return false;} S=step<8>(S,h,false,B0,T); }
  S.box(B0); double R1=B0[3].hi(); I nu0=(I(4)*Y+I(1))*inv(I(3)),E0=-inv(I(3)),F0=E0*inv(nu0); I ctr[8]={nu0,Y,I(-1),I(0),I(0),E0,F0,I(-1)}; double e[8]={6e-5,2e-5,4e-4,0,2e-5,2e-4,1.2e-2,2e-5}; I W[8],X[8],f[8];
  for(int i=0;i<8;i++) W[i]=ctr[i]+sym(e[i]); W[3]=I(0,R1); bool ok=true;
  for(int sg=-1;sg<=1;sg+=2) for(int i:{0,2,5,6}){ for(int j=0;j<8;j++)X[j]=W[j]; X[i]=ctr[i]+I(sg)*I(e[i]); field<8,I>(X,f,false); if(!((I(sg)*f[i]).hi()<0)){printf("small cores: face %d %d not inward\n",i,sg);ok=false;} }
  double IR=mag(I(R1)*inv(I(2)*aux(W).q)); /* integral of R dtau; Y, D and rho drift by at most |rate/R|*IR */
  for(int i:{1,4,7}){ I rate=i==1?-((I(2)*W[1]+I(1))*W[0]):i==4?I(2)*W[0]*(W[4]-I(2)*W[5]):I(2)*(W[4]-W[5]); if(!in(B0[i]+sym(mag(I(mag(rate))*I(IR))),W[i])){printf("small cores: drift %d too big\n",i);ok=false;} }
  for(int i:{0,2,5,6}) if(!in(B0[i],W[i])){printf("small cores: hand-over %d fails\n",i);ok=false;}
  if(!signs(W)){printf("small cores: sign fails in the box\n");ok=false;} if(!ok) return false;
  W[3]=I(R1); bool g=followH(boxset<8>(W),1.0/64,false); printf("small cores: corners with R<=%.3g: first run ok, trapping box up to R=%.3g ok, run to the end %s\n",R00,R1,g?"ok":"FAILED"); return g; }
/* the surface: 1 if C<Cmax on the whole cell (3 if also A>0 all the way), 2 if A<0 there, 0 undecided */
static bool FINE=false;
static int surf(Set<4> S,double Cmax,I&C,I&G){ I B0[4],B[4],f[4]; bool Apos=true;
  for(int it=0;it<2000;it++){ I c[4]; for(int i=0;i<4;i++)c[i]=I(S.c[i]); field<4,I>(c,f,false); double g=mid(I(S.c[1])*inv(-f[1])); if(!(g>1e-13)) break; double h=min(g,1.0/32); if(FINE) h=min(h,max(g/4,1e-7)); bool ok=false;
    for(int tr=0;tr<6&&!ok;tr++,h/=2){ try{ S.box(B0); tube<4>(B0,I(0,h),B,false); if(!(Gt(B).lo()>0)) Apos=false; S=step<4>(S,h,false,B0,B); ok=true; }catch(Fail&){} } if(!ok) return 0; }
  S.box(B0); double w=1e-10; /* every member reaches Y=0 at some |tau|<=g<w from here */
  try{ for(int tr=0;;tr++){ if(tr==40) return 0; tube<4>(B0,sym(w),B,false); field<4,I>(B,f,false); if(!(f[1].hi()<0)) return 0; double g=mag(B0[1]*inv(f[1])); if(g<w) break; w=2*g; }
    B[1]=I(0); Aux<I> A=aux(B); C=(I(1)-A.q*A.q)*I(0.5); G=Gt(B); }catch(Fail&){return 0;}
  if(!(G.lo()>0)) Apos=false; if(C.hi()<Cmax) return Apos?3:1; if(G.hi()<0) return 2; return 0; }
int main(int argc,char**argv){ fesetround(FE_UPWARD); if(fegetround()!=FE_UPWARD) return 1; const char*m=argc>1?argv[1]:"H"; int part=argc>3?atoi(argv[2]):0,parts=argc>3?atoi(argv[3]):1; clock_t t0=clock();
  /* (H): k=1/x' in [3-2^-20,3], Y=1/(k-1) */
  bool H=!strcmp(m,"H")||!strcmp(m,"small"); I Yk=H?hull(I(0.5),inv(I(2)-I(0x1p-20))):I(0.5); double ev=H?4e-6:1e-6,ex=H?2e-5:5e-6;
  if(!strcmp(m,"small")) return small(Yk,ev,ex)?0:1;
  if(H){ vector<Pt> v=curve(Yk,ev,ex); long n=0,bad=0,nJ=0; double sm=1; { I B[4]; v.back().S.box(B); if(!part) printf("corner curve: %zu pieces, ends with P<0 at R=%.6f, largest radius of the last box %.2g\n",v.size()-1,mid(B[3]),*max_element(v.back().S.r,v.back().S.r+4)); }
    for(size_t i=0;i+1<v.size();i++){ if((int)(i%parts)!=part) continue; vector<pair<double,double>> st{{0,H0}};
      while(!st.empty()){ auto [lo,hi]=st.back(); st.pop_back(); bool ok=false; Jok=true; try{ ok=followH(cell<8>(v[i],lo,hi),1.0/32,true); }catch(Fail&){}
        if(ok){n++;nJ+=Jok;sm=min(sm,hi-lo);} else if(hi-lo<1e-6){bad++;printf("FAILED near curve time %.8f\n",v[i].x+lo);if(bad>5)return 1;} else {double q=0.5*(lo+hi);st.push_back({q,hi});st.push_back({lo,q});} } }
    printf("(H) direct, part %d of %d, k in [3-2^-20,3]: cells proved %ld (boxes show J>0 as well in %ld), failed %ld, smallest cell %.3g, steps %ld, %.0f s\n",part,parts,n,nJ,bad,sm,nsteps,double(clock()-t0)/CLOCKS_PER_SEC); return bad!=0; }
  if(!strcmp(m,"C")||!strcmp(m,"sharp")){ int c7=argc>4?atoi(argv[4]):3125900; double Cmax=(I(c7)*inv(I(10000000))).lo(); vector<Pt> v=curve(I(0.5),ev,ex); long n=0,bad=0,lab[4]={0,0,0,0};
    if(!strcmp(m,"C")&&!part){ /* corners with R<=R00 and the linear star at p1, together: trapping box up to R=1e-5, then one run */ I B[4],C,G; curvetrap(I(0.5),ev,ex,B);
      double R1=1e-5,e[4]={1e-4,3e-5,5e-4,0}; I ctr[4]={I(1),I(0.5),I(-1),I(0)},W[4],X[4],f[4]; for(int i=0;i<4;i++) W[i]=ctr[i]+sym(e[i]); W[3]=I(0,R1); bool ok=in(B[0],W[0])&&in(B[2],W[2]);
      for(int sg=-1;sg<=1;sg+=2) for(int i:{0,2}){ for(int j=0;j<4;j++)X[j]=W[j]; X[i]=ctr[i]+I(sg)*I(e[i]); field<4,I>(X,f,false); ok=ok&&(I(sg)*f[i]).hi()<0; }
      ok=ok&&mag((I(2)*W[1]+I(1))*W[0]*I(R1)*inv(I(2)*aux(W).q))<e[1]; W[3]=I(R1); int g=surf(boxset<4>(W),Cmax,C,G);
      printf("small cores and the linear star at p1: trap %s, C in [%.5f,%.5f], A at the surface %s, verdict %s\n",ok?"ok":"FAILED",C.lo(),C.hi(),G.lo()>0?"> 0":G.hi()<0?"< 0":"undecided",ok&&g?"ok":"FAILED"); if(!ok||!g) bad++; }
    if(!strcmp(m,"sharp")){ /* thin cells: a very compact candidate with A>0 all the way */ FINE=true; double best=0,bl=0; size_t bi=0; const double th=0x1p-44;
      for(size_t i=v.size()-200;i+1<v.size();i++){ I C,G; try{ int g=surf(cell<4>(v[i],0,th),Cmax,C,G); if(g==3&&C.lo()>best){best=C.lo();bi=i;} }catch(Fail&){} }
      double lo=0,hi=H0; for(int it=0;it<30;it++){ double q=0.5*(lo+hi); I C,G; int g=0; try{g=surf(cell<4>(v[bi],q,q+th),Cmax,C,G);}catch(Fail&){} if(g==3){lo=q;if(C.lo()>best){best=C.lo();bl=q;}} else hi=q; }
      I C,G,B[4]; int g=surf(cell<4>(v[bi],bl,bl+th),Cmax,C,G); cell<4>(v[bi],bl,bl+th).box(B); printf("a candidate at x=1/3 with A>0 from centre to surface (verdict %d): corner R in [%.9f,%.9f], C in [%.9f,%.9f]\n",g,B[3].lo(),B[3].hi(),C.lo(),C.hi()); return 0; }
    for(size_t i=0;i+1<v.size();i++){ if((int)(i%parts)!=part) continue; vector<pair<double,double>> st{{0,H0}};
      while(!st.empty()){ auto [lo,hi]=st.back(); st.pop_back(); I C,G; int g=0; try{ g=surf(cell<4>(v[i],lo,hi),Cmax,C,G); }catch(Fail&){}
        if(g){n++;lab[g]++;} else if(hi-lo<1e-10){bad++;printf("FAILED near %.10f C [%.8f %.8f] G [%.3g %.3g]\n",v[i].x+lo,C.lo(),C.hi(),G.lo(),G.hi()); if(bad>5) return 1;} else {double q=0.5*(lo+hi);st.push_back({q,hi});st.push_back({lo,q});} } }
    printf("C<%d/10^7 or A<0 at the surface, part %d of %d: cells %ld (C small %ld, A<0 %ld), failed %ld, %.0f s\n",c7,part,parts,n,lab[1]+lab[3],lab[2],bad,double(clock()-t0)/CLOCKS_PER_SEC); return bad!=0; }
  if(!strcmp(m,"neg")){ vector<Pt> v=curve(I(0.5),ev,ex); struct{const char*s;int bug;double mg;} L[]={{"true equations",0,0},{"phi margin 0.2 of its scale",0,0.2},{"phi margin 0.4",0,0.4},{"phi margin 0.6",0,0.6},{"phi margin 0.8",0,0.8},{"wrong sign for the effect of rho",1,0},{"wrong damping of F",2,0}};
    for(auto&l:L){ BUG=l.bug; MARG=l.mg; int ok=0,tot=0; for(size_t i=v.size()-330;i+1<v.size();i+=11){ tot++; try{ ok+=followH(cell<8>(v[i],0,1.0/512),1.0/32,true); }catch(Fail&){} } printf("%-34s cells passed %d of %d\n",l.s,ok,tot); } return 0; }
  if(!strcmp(m,"test")){ if(argc>2) BUG=atoi(argv[2]); /* enclosures, for test.py to compare with ordinary high-accuracy numerics */ vector<Pt> v=curve(I(0.5),ev,ex);
    for(size_t i=500;i+1<v.size();i+=23){ Set<8> S=cell<8>(v[i],0,1.0/512); printf("cell %.17g",v[i].x); I B0[8],B[8]; S.box(B0); for(int j=0;j<8;j++)printf(" %.17g %.17g",B0[j].lo(),B0[j].hi()); printf("\n");
      for(int it=0;it<200;it++){ S.box(B0); if(ended(B0)) break; tube<8>(B0,I(0,1.0/64),B,false); S=step<8>(S,1.0/64,false,B0,B); if(it%8==7){ S.box(B0); printf("at %d",it+1); for(int j=0;j<8;j++)printf(" %.17g %.17g",B0[j].lo(),B0[j].hi()); printf("\n"); } } } return 0; }
  if(!strcmp(m,"arith")){ /* print random interval operations exactly, for test.py */ srand(1); auto rn=[](){return (rand()/double(RAND_MAX)-0.4)*pow(2.0,rand()%20-10);}; for(int i=0;i<4000;i++){ double a=rn(),b=rn(),c=rn(),d=rn(); I x(min(a,b),max(a,b)),y(min(c,d),max(c,d)); printf("%a %a %a %a",x.lo(),x.hi(),y.lo(),y.hi()); I z[4]={x+y,x-y,x*y,I(0)}; try{z[3]=x*inv(y);}catch(Fail&){z[3]=I(-INFINITY,INFINITY);} for(auto&q:z)printf(" %a %a",q.lo(),q.hi()); I w(min(fabs(a),fabs(b)),max(fabs(a),fabs(b))); I sq=Sqrt(w); printf(" %a %a %a %a\n",w.lo(),w.hi(),sq.lo(),sq.hi()); } return 0; }
}
