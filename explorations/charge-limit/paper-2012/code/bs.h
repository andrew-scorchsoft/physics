// charged boson star shooting. L=1,16piG=1 (hatted). y=s,p,b,E,mu,lnS
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#ifdef QUAD
#include <quadmath.h>
typedef __float128 R;
#define SQ sqrtq
#define EX expq
#define AB fabsq
#else
#ifdef LD
typedef long double R;
#define SQ sqrtl
#define EX expl
#define AB fabsl
#else
typedef double R;
#define SQ sqrt
#define EX exp
#define AB fabs
#endif
#endif
#include "coef.h"
static int NODE=0; static R m2=100; static R g;
static inline void rhs(R r,const R*y,R*d){
  R s=y[0],p=y[1],b=y[2],E=y[3],mu=y[4],iS=EX(-y[5]);
  R N=1-2*mu/r+r*r, iN=1/N, h=g*b*iS, h2=h*h*s*s*iN, e=E/(r*r);
  R rho=(N*p*p+m2*s*s+h2+e*e)/2;
  R dS=r/4*(p*p+h2*iN), dmu=r*r*rho/4;
  R dN=2*mu/(r*r)-2*dmu/r+2*r;
  d[0]=p; d[1]=((m2-h*h*iN)*s*iN)-p*(2/r+dN*iN+dS);
  d[2]=e/iS; d[3]=r*r*g*g*b*s*s*iS*iN; d[4]=dmu; d[5]=dS;
}
typedef struct{int cls;R r,y[6];R Nmin,rN,Smax;R sm;R st;R Ms,Me;} Res;
// cls 0: diverges up, 1: crosses zero, 2: horizon while undecided
// if out!=NULL print the profile. y at the smallest |s| kept in Res when up; stop
static Res shoot(R s0,R b0,double tol,FILE*out,double rmax){
  R r=1e-3,sg=1,y[6],k[NS+1][6],yt[6],yn[6]; Res z; double mm=(double)m2;
  {double w=(double)(g*b0*(s0>1?s0:1)); if(w>10)r=1e-2/w;} int nc=0;
  R c=(m2-g*g*b0*b0)*s0;
  y[0]=s0+c*r*r/6;y[1]=c*r/3;y[2]=b0+g*g*b0*s0*s0*r*r/6;y[3]=g*g*b0*s0*s0*r*r*r/3;
  y[4]=r*r*r/12*(m2*s0*s0+g*g*b0*b0*s0*s0)/2; y[5]=r*r/8*g*g*b0*b0*s0*s0;
  R h=r; z.Nmin=1;z.rN=0; z.sm=s0; R smax=s0; int n=0; rhs(r,y,k[0]);
  z.r=r; for(int i=0;i<6;i++)z.y[i]=y[i];
  while(n++<20000){
    for(int i=1;i<NS;i++){for(int j=0;j<6;j++){R a=0;for(int l=0;l<i;l++)if(A8[i][l]!=0)a+=A8[i][l]*k[l][j];yt[j]=y[j]+h*a;}
      R ri=0; for(int l=0;l<i;l++)ri+=A8[i][l]; rhs(r+h*ri,yt,k[i]);}
    for(int j=0;j<6;j++){R a=0;for(int l=0;l<NS;l++)a+=B8[l]*k[l][j];yn[j]=y[j]+h*a;}
    R rn=r+h; rhs(rn,yn,k[NS]);
    double e5=0,e3=0;
    for(int j=0;j<6;j++){R a=0,b=0;for(int l=0;l<=NS;l++){a+=E5[l]*k[l][j];b+=E3[l]*k[l][j];}
      R ay=AB(y[j]),an=AB(yn[j]); double sc=(double)(an>ay?an:ay); if(j==0||j==1)sc+=1e-6*(double)s0;
      if(j==5)sc+=1; if(j==3||j==4)sc+=1e-8; sc=sc*tol+1e-300;
      double q5=(double)a/sc,q3=(double)b/sc;e5+=q5*q5;e3+=q3*q3;}
    double err=fabs((double)h)*e5/sqrt((e5+0.01*e3)*6+1e-300);
    R Nn=1-2*yn[4]/rn+rn*rn;
    if(!(err<1)||!(Nn>0)){ double f=(err==err&&Nn>0)?0.9*pow(err,-0.125):0.2; if(!(f>0.2))f=0.2; if(f>0.9)f=0.9; h*=f; if(h<1e-12*r){z.cls=(sg*y[1]>0)?0:2; if(z.sm>=s0*0.999999)z.cls=2; z.st=r; return z;} continue;}
    r=rn; for(int j=0;j<6;j++){y[j]=yn[j];k[0][j]=k[NS][j];}
    if(out) {R rh[6]; rhs(r,y,rh); fprintf(out,"%.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g\n",(double)r,(double)y[0],(double)y[1],(double)y[2],(double)y[3],(double)y[4],(double)y[5],(double)Nn);}
    if(sg*y[0]<0){nc++;if(nc>NODE){z.cls=1;z.st=r;return z;} sg=-sg;z.sm=1e9;}
    if(sg*y[0]<=z.sm||(nc>0&&sg*y[1]>0&&z.sm>1e-7)){z.sm=sg*y[0];z.r=r;for(int j=0;j<6;j++)z.y[j]=y[j]; if(Nn<z.Nmin){z.Nmin=Nn;z.rN=r;}}
    if(y[0]>smax)smax=y[0];
    if(sg*y[0]>2*s0||(sg*y[1]>0&&sg*y[0]>1e4*z.sm)){z.cls=0;z.st=r;return z;}
    if(r>rmax){z.cls=y[1]>0?0:1;z.st=r;return z;}
    double f=0.9*pow(err+1e-30,-0.125); if(f>5)f=5; h*=f; if(h>0.2*r)h=0.2*r;
  }
  z.cls=3;z.st=r; return z;
}
