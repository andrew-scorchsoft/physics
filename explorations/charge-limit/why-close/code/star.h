// spherical static charged star, action R+6L -F^2-4|DPhi|^2-4m^2Phi^2, lam=1 AdS4 (L=1), lam=0 flat
#include <cmath>
#include <cstdio>
#include <vector>
#include <algorithm>
typedef double D;
struct Sys{ D q,m2,lam; };
// y: g-part M (g=1+lam r^2-2M/r), lnN, A, X=A'/N*sqrt g, Phi, P=sqrt(g) Phi'
static inline void rhs(const Sys&s,D r,const D*y,D*d){
 D N=exp(y[1]);D g=1+s.lam*r*r-(r>0?2*y[0]/r:0);D sg=sqrt(g);
 D qa=s.q*y[2]/N; D ph=y[4],P=y[5],E=y[3];
 D rho=2*(qa*qa*ph*ph+P*P+s.m2*ph*ph)+E*E;
 D pr=2*(qa*qa*ph*ph+P*P-s.m2*ph*ph)-E*E;
 d[0]=0.5*r*r*rho;
 D dl=(2*y[0]/(r*r) *1.0 + 2*s.lam*r + r*pr)/(2*g); // N'/N : 2gN'/N=(1-g)/r+3lam r+r pr ; (1-g)/r=2M/r^2-lam r
 d[1]=dl;
 d[2]=N*E/sg;
 d[3]=2*s.q*s.q*ph*ph*y[2]/N/sg-2*E/r;
 d[4]=P/sg;
 d[5]=(s.m2-qa*qa)*ph/sg-2*P/r-dl*P;
}
struct Out{int code;D r;D y[6];D Q,M,mu,Kc,maxr;};
// code +1: crossed zero; -1: turned up
static Out shoot(const Sys&s,D p0,D A0,D tol=1e-11,D rmax=1e4){
 D r=1e-4/(1+fabs(A0)*s.q+fabs(p0)*fabs(A0)*s.q); D y[6];
 D rho0=2*(s.q*s.q*A0*A0*p0*p0+s.m2*p0*p0),pr0=2*(s.q*s.q*A0*A0*p0*p0-s.m2*p0*p0);
 y[0]=rho0*r*r*r/6; y[1]=r*r/2*(rho0/6+s.lam+pr0/2); D a2=2*s.q*s.q*p0*p0*A0/3;
 y[2]=A0*1+a2*r*r/2; y[3]=a2*r; D f2=(s.m2-s.q*s.q*A0*A0)*p0/3; y[4]=p0+f2*r*r/2; y[5]=f2*r;
 D h=r; Out o; o.code=0; 
 static const D c2=.2,c3=.3,c4=.8,c5=8./9;
 D k1[6],k2[6],k3[6],k4[6],k5[6],k6[6],k7[6],t[6],n[6];
 rhs(s,r,y,k1); D best=1e99; o.r=r; for(int i=0;i<6;i++)o.y[i]=y[i];
 for(int it=0;it<200000;it++){
  for(int i=0;i<6;i++)t[i]=y[i]+h*.2*k1[i]; rhs(s,r+c2*h,t,k2);
  for(int i=0;i<6;i++)t[i]=y[i]+h*(3./40*k1[i]+9./40*k2[i]); rhs(s,r+c3*h,t,k3);
  for(int i=0;i<6;i++)t[i]=y[i]+h*(44./45*k1[i]-56./15*k2[i]+32./9*k3[i]); rhs(s,r+c4*h,t,k4);
  for(int i=0;i<6;i++)t[i]=y[i]+h*(19372./6561*k1[i]-25360./2187*k2[i]+64448./6561*k3[i]-212./729*k4[i]); rhs(s,r+c5*h,t,k5);
  for(int i=0;i<6;i++)t[i]=y[i]+h*(9017./3168*k1[i]-355./33*k2[i]+46732./5247*k3[i]+49./176*k4[i]-5103./18656*k5[i]); rhs(s,r+h,t,k6);
  for(int i=0;i<6;i++)n[i]=y[i]+h*(35./384*k1[i]+500./1113*k3[i]+125./192*k4[i]-2187./6784*k5[i]+11./84*k6[i]); rhs(s,r+h,n,k7);
  D e=0; bool bad=false; for(int i=0;i<6;i++){D er=h*(71./57600*k1[i]-71./16695*k3[i]+71./1920*k4[i]-17253./339200*k5[i]+22./525*k6[i]-1./40*k7[i]);
   D sc=tol*(1e-3+fabs(y[i])); if(i>=4) sc=tol*(1e-6*p0+fabs(y[4])+fabs(y[5])); if(!std::isfinite(er))bad=true; e=std::max(e,fabs(er)/sc);}
  if(bad){h*=.2; if(h<1e-14*r){o.code=-1;return o;} continue;}
  if(e<=1){ r+=h; for(int i=0;i<6;i++){y[i]=n[i];k1[i]=k7[i];}
   D g=1+s.lam*r*r-2*y[0]/r; if(g<1e-9){o.code=-1;return o;}
   if(y[4]<0){o.code=1;return o;}
   if(y[5]>0){o.code=-1;return o;}
   // record: last point 
   o.r=r;for(int i=0;i<6;i++)o.y[i]=y[i];
   if(r>rmax){o.code=-1;return o;}
  }
  D f=.9*pow(std::max(e,1e-10),-.2); if(f>4)f=4; if(f<.2)f=.2; h*=f; if(h<1e-15*r){o.code=-1;return o;}
 }
 return o;
}
static void fin(const Sys&s,Out&o){ // match to RN
 D r=o.r; D N=exp(o.y[1]); D Q=r*r*o.y[3]; D g=1+s.lam*r*r-2*o.y[0]/r; D c=N/sqrt(g);
 o.Q=Q; o.M=o.y[0]+Q*Q/(2*r); o.mu=o.y[2]/c+Q/r;}
// find q for given p0, A0 
static bool findq(D p0,D A0,D m2,D lam,D qlo,D qhi,D&q,Out&o,D tol=1e-11){
 Sys s; s.m2=m2;s.lam=lam; s.q=qlo; if(shoot(s,p0,A0,tol).code>0)return false; s.q=qhi; if(shoot(s,p0,A0,tol).code<0)return false;
 Out a,b; for(int i=0;i<60;i++){D qm=.5*(qlo+qhi); if(qm==qlo||qm==qhi)break; s.q=qm; Out t=shoot(s,p0,A0,tol); if(t.code>0){qhi=qm;b=t;}else{qlo=qm;a=t;}}
 s.q=qlo; a=shoot(s,p0,A0,tol); s.q=qhi; b=shoot(s,p0,A0,tol);
 // agree region: use the crossing solution, evaluated last before zero; use one with smaller Phi
 q=qlo; o=a; fin(s,o); Out o2=b; fin(s,o2); o.Q=.5*(o.Q+o2.Q);o.mu=.5*(o.mu+o2.mu);o.M=.5*(o.M+o2.M); o.maxr=fabs(o.Q-o2.Q);
 return true;}
