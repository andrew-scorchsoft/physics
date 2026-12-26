// NON-RIGOROUS scan. scaled state (v,Y,Z,X), y=zeta*Y,z=zeta*Z ; adjoints for grad C_T ("C") and scaled grad J_T ("X")
#include "barrier.h"
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cstring>
using namespace std; typedef double D;
struct S{D a[12];};
static D ze,k;
static inline void rhs(const S&s,S&o){ const D*u=s.a; D v=u[0],Y=u[1],Z=u[2],X=u[3],y=ze*Y,E=1/(1-2*v),g=(v+y)*E,W=Y+Z,w=ze*W;
 D gv=E+2*g*E,gy=ze*E,Ev=2*E*E,wy=ze;
 o.a[0]=-(ze*Z-v);o.a[1]=-(2*Y-W*g);o.a[2]=-(2*Z-k*W*g);o.a[3]=(g*g+(4*v+2*y)*E)-X*(3-g-w*E)-k*X*(g-X);
 D m30=-(2*g*gv+4*E+(4*v+2*y)*Ev)+X*(-gv-w*Ev)+k*X*gv, m31=-(2*g*gy+2*ze*E)+X*(-gy-wy*E)+k*X*gy, m32=-X*wy*E, m33=3-g-w*E+k*(g-2*X);
 for(int j=1;j<3;j++){const D*l=s.a+4*j;D*r=o.a+4*j;
  r[0]=-l[0]-W*gv*l[1]-k*W*gv*l[2]+m30*l[3];
  r[1]=(2-g-W*gy)*l[1]-k*(g+W*gy)*l[2]+m31*l[3];
  r[2]=ze*l[0]-g*l[1]+(2-k*g)*l[2]+m32*l[3];
  r[3]=m33*l[3];}}
static void rk(S&s,D h){S a,b,c,d,t;rhs(s,a);for(int i=0;i<12;i++)t.a[i]=s.a[i]+h/2*a.a[i];rhs(t,b);for(int i=0;i<12;i++)t.a[i]=s.a[i]+h/2*b.a[i];rhs(t,c);for(int i=0;i<12;i++)t.a[i]=s.a[i]+h*c.a[i];rhs(t,d);for(int i=0;i<12;i++)s.a[i]+=h/6*(a.a[i]+2*b.a[i]+2*c.a[i]+d.a[i]);}
struct Res{D texit,mn,tmn;int why;D breq;D PCmin,PXmin;};
// a,b weights (>=0). mn = min over t in (0,texit] of P/(|terms|) and at t=0 dP/dt normalized
Res traj(D C,D X,D zeta,D a,D b,D h=0.01,bool pr=false){ ze=zeta; S s; memset(&s,0,sizeof s); D E=1/(1-2*C),g=C*E;
 s.a[0]=C;s.a[1]=0;s.a[2]=1;s.a[3]=X; D rho=X/g;
 // f outward at T, scaled
 D f0=zeta-C,f2=2-k*g,f3=-(g*g+4*C*E)+X*(3-g-zeta*E)+k*X*(g-X);
 D*l=s.a+4; l[0]=1;l[1]=f0/g;l[2]=0;l[3]=0; // correction: -(grad.f)/f_Y, f_Y=-g
 l=s.a+8; l[0]=-rho*E*E;l[2]=rho*(1-rho)*g;l[3]=1; l[1]=(l[0]*f0+l[2]*f2+l[3]*f3)/g;
 Res r{0,1e9,0,0,0,1e9,1e9}; D t=0; D s0=3; if(k==3)s0=1;
 auto P=[&](int j,const S&s,D&ab){const D*u=s.a,*l=s.a+4*j;D y=ze*u[1],g=(u[0]+y)/(1-2*u[0]),W=u[1]+u[2];D p=W*g*l[2],q=-u[3]*(g-u[3])*l[3];ab=fabs(p)+fabs(q);return p+q;};
 for(int n=0;n<6000;n++){ S o=s; D hh=(n<4)?h/4:h; rk(s,hh);t+=hh;
  D*u=s.a; D y=ze*u[1],z=ze*u[2],v=u[0],q=v<.5?sqrt(1-2*v):0,gg=(v+y)/(1-2*v);
  D ac,ax; D pc=P(1,s,ac),px=P(2,s,ax); D m=a*pc+b*px, sc=a*ac+b*ax; 
  D rel=m/sc/min(1.0,t); if(rel<r.mn){r.mn=rel;r.tmn=t;}
  r.PCmin=min(r.PCmin,pc/ac/min(1.0,t)); r.PXmin=min(r.PXmin,px/ax/min(1.0,t)); if(pc<0) r.breq=max(r.breq,px>0?-pc/px:1e99);
  int w=0; if(v<z/3)w=1; else if(z<y*k)w=2; else if(y*(1-q)>=v*(3*q-1))w=3; else if(u[3]<=0)w=4; else if(u[3]>max(s0,gg))w=5; if(!isfinite(m))w=9;
  if(pr&&n%20==0)printf("t=%.3f v=%.4f y=%.4f z=%.4f X=%.4f PC=%.4g PX=%.4g rel=%.4g\n",t,v,y,z,u[3],pc/ac,px/ax,rel);
  if(w){r.texit=t;r.why=w;return r;} 
  // renormalise adjoint
  D N=0;for(int i=4;i<12;i++)N=max(N,fabs(s.a[i])); if(N>1e6||N<1e-6)for(int i=4;i<12;i++)s.a[i]/=N, 0; if(N>1e6||N<1e-6){r.breq=r.breq;}
 } r.texit=t;r.why=0;return r;}
int main(int c,char**v){ int kk=atoi(v[1]);k=kk;Bar B(kk); int N=atoi(v[2]);
 D gmaxs=3*B.s; auto rep=[&](const char*n,D J,D C,D X,D z,const Res&r,D ratio){printf("%s J=%.5g C=%.6g X=%.5g z=%.5g : min rel P=%.4g at t=%.3f texit=%.3f why=%d breq/b=%.4g PCmin=%.3g PXmin=%.3g\n",n,J,C,X,z,r.mn,r.tmn,r.texit,r.why,ratio,r.PCmin,r.PXmin);};
 // Sheet I
 {Res w;w.mn=1e9;D bC=0,bz=0,mt=0,mC=0,mz=0;int why[10]={0},neg=0; for(int i=0;i<=N;i++)for(int j=0;j<=N;j++){D q=(D)i/N;D C=B.c[0]+(4./9-B.c[0])*q*q; D x=(j+1e-9)/N; D z=3*C*x*x; Res r=traj(C,0,z,0,1);why[r.why]++;if(r.mn<=0)neg++;if(r.mn<w.mn)w=r,bC=C,bz=z; if(r.texit>mt)mt=r.texit,mC=C,mz=z;}
  rep("I worst",0,bC,0,bz,w,0);printf("neg=%d max texit %.3f at C=%.6g z=%.5g; exits",neg,mt,mC,mz);for(int i=0;i<10;i++)printf(" %d",why[i]);puts("");}
 // Sheet II by regions of J
 struct Rg{const char*n;D lo,hi;int sg;int typ;}; D Ml=B.Ml,M1=B.M[1];
 vector<Rg> R={{"II 0<=M<=M1",0,M1,0,0},{"II M1..1",M1,1,1,0},{"II 1..Ml",1,Ml,1,0},{"II Jv..0-",B.Jv,0,2,1}};
 for(auto&g:R){ if(g.hi<=g.lo)continue; Res w;w.mn=1e9;D bJ=0,bC=0,bX=0,bz=0,mt=0,mJ=0,mz=0,mr=0,rJ=0,rz=0;int why[10]={0},neg=0; D pcm=1e9,pxm=1e9;
  for(int i=0;i<=N;i++)for(int j=0;j<=N;j++){ D x=(D)i/N; D m,J; if(g.typ==0){ m=g.lo+(g.hi-g.lo)*(g.lo==0?x*x*x:x); J=(m==1)?INFINITY:B.J0*m/(1-m);} else J=B.Jv*(1-x)*(1-x)*(1-x)-1e-12;
   D C,dC;B.ev(J,g.sg,C,dC); D E=1/(1-2*C),gg=C*E; D Xm=max(gmaxs,gg); D zmax=3*C; if(J<0) zmax=min(zmax,-J*(1-gg/Xm)); if(zmax<=0)continue; D u=(j+1e-6)/N; D z=zmax*u*u; if(j==N)z=zmax*(1-1e-12);
   D X,a,b; if(isinf(J)){X=gg;a=0;b=1; a=z*gg; b=-(B.c[g.sg+1]-B.c[g.sg])/(B.M[g.sg+1]-B.M[g.sg])*B.J0; /* -c'(J+z)^2 -> -sl*J0 */ }
   else {X=J*gg/(z+J); a=z*gg; b=-dC*(z+J)*(z+J);} 
   Res r=traj(C,X,z,a,b);why[r.why]++;if(r.mn<=0)neg++; if(r.mn<w.mn)w=r,bJ=J,bC=C,bX=X,bz=z; if(r.texit>mt)mt=r.texit,mJ=J,mz=z; if(b>0&&a*r.breq/b>mr)mr=a*r.breq/b,rJ=J,rz=z; pcm=min(pcm,r.PCmin);pxm=min(pxm,r.PXmin);}
  rep(g.n,bJ,bC,bX,bz,w,0);printf("   neg=%d max texit %.3f at J=%.6g z=%.5g; max breq*a/b=%.6g at J=%.5g z=%.5g; PCmin %.3g PXmin %.3g exits",neg,mt,mJ,mz,mr,rJ,rz,pcm,pxm);for(int i=0;i<10;i++)printf(" %d",why[i]);puts("");}
}
