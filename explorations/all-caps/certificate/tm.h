// Interval arithmetic (always run with FE_UPWARD; intervals stored as (-lo,hi)) and Taylor models with interval coefficients.
#pragma once
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
using std::max; using std::min;
struct I{double n,h; I(double x=0):n(-x),h(x){} I(double l,double u,int):n(-l),h(u){} double lo()const{return -n;} };
static inline I iv(double a,double b){return I(a,b,0);}
static bool BADF=false; // set when any operation is undefined; the cell then fails
static inline I operator+(I a,I b){I r;r.n=a.n+b.n;r.h=a.h+b.h;return r;}
static inline I operator-(I a){I r;r.n=a.h;r.h=a.n;return r;}
static inline I operator-(I a,I b){I r;r.n=a.n+b.h;r.h=a.h+b.n;return r;}
static inline I operator*(I a,I b){double al=-a.n,ah=a.h,bl=-b.n,bh=b.h; I r;
  r.h=max(max(al*bl,al*bh),max(ah*bl,ah*bh)); r.n=max(max(a.n*bl,a.n*bh),max((-ah)*bl,(-ah)*bh));
  return r;}
static inline bool bad(I a){return !(std::isfinite(a.n)&&std::isfinite(a.h)&&a.lo()<=a.h);}
static I inv(I a){ if(bad(a)||!(a.lo()>0||a.h<0)){BADF=true;return iv(-INFINITY,INFINITY);} I r;double l=a.lo(); r.h=max(1.0/l,1.0/a.h); r.n=max((-1.0)/l,(-1.0)/a.h); return r;}
static I operator/(I a,I b){return a*inv(b);}
static inline double mg(I a){return max(fabs(a.n),fabs(a.h));}
static I hull(I a,I b){I r;r.n=max(a.n,b.n);r.h=max(a.h,b.h);return r;}
static I isqrt(I a){ double l=a.lo(); if(bad(a)||!(l>0)){BADF=true;return iv(0,INFINITY);} double s=sqrt(l); s=nextafter(nextafter(s,-1.),-1.); return iv(s,sqrt(a.h));}
static I sqr(I a){ I r=a*a; if(a.lo()<=0&&a.h>=0) return iv(0,r.h); return r;}
// exp(y) and (exp(y)-1)/y for |y|<=1, by series with a rigorous tail
static I iexp(I y){ if(bad(y)||mg(y)>1){BADF=true;return iv(0,INFINITY);} I s(1.0); for(int k=22;k>=1;k--) s=I(1.0)+y*s*(I(1.0)/I((double)k)); return s+iv(-1e-20,1e-20);} // tail <= e/23! < 1.1e-22
static I iexm(I y){ if(bad(y)||mg(y)>1){BADF=true;return iv(0,INFINITY);} I s(1.0); for(int k=22;k>=2;k--) s=I(1.0)+y*s*(I(1.0)/I((double)k)); return s+iv(-1e-20,1e-20);} // sum_{k>=0} y^k/(k+1)!
// monomials in NV variables, total degree <=DEG, graded order
constexpr int binom(int n,int k){ long r=1; for(int i=1;i<=k;i++) r=r*(n-k+i)/i; return (int)r; }
template<int NV,int DEG> struct Tab{ static constexpr int NC=binom(NV+DEG,NV); int ex[NC][NV],dg[NC],start[DEG+2],lin[NV],ev[NC]; int id[NC][NC];
  Tab(){int q=0; for(int d=0;d<=DEG;d++){start[d]=q; int e[4]={0,0,0,0}; gen(q,d,0,e);} start[DEG+1]=q; if(q!=NC)abort();
    for(int i=0;i<NC;i++){ev[i]=1;for(int v=0;v<NV;v++)if(ex[i][v]%2)ev[i]=0; if(dg[i]==1)for(int v=0;v<NV;v++)if(ex[i][v])lin[v]=i;
      for(int j=0;j<NC;j++){id[i][j]=-1; if(dg[i]+dg[j]<=DEG) for(int l=0;l<NC;l++){bool ok=true;for(int v=0;v<NV;v++)if(ex[l][v]!=ex[i][v]+ex[j][v])ok=false;if(ok)id[i][j]=l;}}}}
  void gen(int&q,int d,int v,int*e){ if(v==NV-1){e[v]=d;for(int k=0;k<NV;k++)ex[q][k]=e[k];dg[q]=0;for(int k=0;k<NV;k++)dg[q]+=e[k];q++;return;} for(int i=d;i>=0;i--){e[v]=i;gen(q,d-i,v+1,e);} } };
// value = sum c[i]*monomial_i(variables in [-1,1]) + sum e[k]*eps_k (eps_k in [-1,1]); each coefficient is an interval, the remainder sits in c[0]
template<int NV,int DEG,int NE> struct TM{ static constexpr int NC=Tab<NV,DEG>::NC; static const Tab<NV,DEG> tb; I c[NC]; I e[NE?NE:1];
  TM(double x=0){c[0]=I(x);} TM(I x){c[0]=x;}
  friend TM operator+(const TM&a,const TM&b){TM r;for(int i=0;i<NC;i++)r.c[i]=a.c[i]+b.c[i];for(int k=0;k<NE;k++)r.e[k]=a.e[k]+b.e[k];return r;}
  friend TM operator-(const TM&a,const TM&b){TM r;for(int i=0;i<NC;i++)r.c[i]=a.c[i]-b.c[i];for(int k=0;k<NE;k++)r.e[k]=a.e[k]-b.e[k];return r;}
  friend TM operator-(const TM&a){TM r;for(int i=0;i<NC;i++)r.c[i]=-a.c[i];for(int k=0;k<NE;k++)r.e[k]=-a.e[k];return r;}
  friend TM operator*(const TM&a,I b){TM r;for(int i=0;i<NC;i++)r.c[i]=a.c[i]*b;for(int k=0;k<NE;k++)r.e[k]=a.e[k]*b;return r;}
  static inline bool z(I x){return x.n==0&&x.h==0;}
  friend TM operator*(const TM&a,const TM&b){ TM r; double A[DEG+1],B[DEG+1]; double ea=0,eb=0;
    for(int d=0;d<=DEG;d++){A[d]=B[d]=0;for(int i=tb.start[d];i<tb.start[d+1];i++){A[d]+=mg(a.c[i]);B[d]+=mg(b.c[i]);}}
    for(int i=0;i<NC;i++){ if(z(a.c[i]))continue; int m=tb.start[DEG-tb.dg[i]+1]; const int*q=tb.id[i]; I ai=a.c[i]; for(int j=0;j<m;j++) r.c[q[j]]=r.c[q[j]]+ai*b.c[j]; }
    double o=0; for(int d=1;d<=DEG;d++)for(int f=DEG-d+1;f<=DEG;f++)o+=A[d]*B[f];
    if(NE){ for(int k=0;k<NE;k++){ea+=mg(a.e[k]);eb+=mg(b.e[k]);r.e[k]=a.c[0]*b.e[k]+a.e[k]*b.c[0];}
      double Ah=0,Bh=0;for(int d=1;d<=DEG;d++){Ah+=A[d];Bh+=B[d];} o+=ea*Bh+eb*Ah+ea*eb; }
    r.c[0]=r.c[0]+iv(-o,o); return r;}
};
template<int NV,int DEG,int NE> const Tab<NV,DEG> TM<NV,DEG,NE>::tb;
template<int NV,int DEG,int NE> static I rng(const TM<NV,DEG,NE>&a){ I s=a.c[0]; double o=0,p=0,m=0; for(int i=1;i<a.NC;i++){ if(a.tb.ev[i]){p+=max(a.c[i].h,0.);m+=max(a.c[i].n,0.);} else o+=mg(a.c[i]);} for(int k=0;k<NE;k++)o+=mg(a.e[k]); s.h+=p+o; s.n+=m+o; return s;}
template<int NV,int DEG,int NE> static TM<NV,DEG,NE> inv(const TM<NV,DEG,NE>&a){ typedef TM<NV,DEG,NE> T; // 1/(c(1+r)), sum_{i<=DEG+1}(-r)^i + tail
  double c=0.5*(a.c[0].h-a.c[0].n); if(!std::isfinite(c)||c==0){BADF=true;return T(iv(-INFINITY,INFINITY));}
  I ic=I(1.0)/I(c); T r=a*ic; r.c[0]=r.c[0]-I(1.0); double m=mg(rng(r)); if(!(m<0.8)){BADF=true;return T(iv(-INFINITY,INFINITY));}
  T s(1.0); for(int i=0;i<DEG+1;i++) s=T(1.0)-r*s; double e=1; for(int i=0;i<DEG+2;i++)e*=m; e=e/(-(m-1)); s.c[0]=s.c[0]+iv(-e,e); return s*ic;}
template<int NV,int DEG,int NE> static TM<NV,DEG,NE> tsqrt(const TM<NV,DEG,NE>&a){ typedef TM<NV,DEG,NE> T; // sqrt(a): p approximate, a-p^2=:r, sqrt(a)=p+r/(sqrt(a)+p)
  I ra=rng(a); if(bad(ra)||!(ra.lo()>0)){BADF=true;return T(iv(-INFINITY,INFINITY));}
  T p(sqrt(0.5*(a.c[0].h-a.c[0].n))); for(int it=0;it<4;it++){ p=(p+a*inv(p))*I(0.5); if(BADF)return p; for(int i=0;i<p.NC;i++)p.c[i]=I(0.5*(p.c[i].h-p.c[i].n)); for(int k=0;k<NE;k++)p.e[k]=I(0.5*(p.e[k].h-p.e[k].n)); }
  I rp=rng(p); if(!(rp.lo()>0)){BADF=true;return p;} I d=rng(a-p*p)*inv(isqrt(ra)+rp); p.c[0]=p.c[0]+d; return p;}
