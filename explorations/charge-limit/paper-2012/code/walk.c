// walk the ground-state contour (class 1 | class 0) in (ln s0, ln w), w=g b0/m
// args: q s0 wlo whi dir maxpts dsmax tol ; prints one line per solution
#include "bs.h"
#include <string.h>
static double tol=1e-13; static int nsh=0;
static Res S(R x,R y){nsh++;return shoot(EX(x),EX(y)*10/g,tol,0,1e4);}
// bisect between (xa,ya) and (xb,yb); need one class 1 and other not
static int bis(R xa,R ya,R xb,R yb,R*xo,R*yo,Res*zo){
  Res a=S(xa,ya),b=S(xb,yb); if((a.cls==1)==(b.cls==1))return 0;
  if(a.cls==1){R t=xa;xa=xb;xb=t;t=ya;ya=yb;yb=t;Res q=a;a=b;b=q;}
#ifdef QUAD
  int nb=108;
#else
  int nb=62;
#endif
  for(int i=0;i<nb;i++){R x=(xa+xb)/2,y=(ya+yb)/2;Res z=S(x,y);if(z.cls==1){xb=x;yb=y;}else{xa=x;ya=y;a=z;}}
  if(a.cls!=0)return -1; *xo=xa;*yo=ya;*zo=a;return 1;}
static double lastM;
static void pr(R x,R y,Res z,double ds){
  R r=z.r,E=z.y[3],mu=z.y[4],S0=EX(z.y[5]); R M=mu+E*E/(8*r);
  R om=g*(z.y[2]/S0+E/r);
  R Nm=z.Nmin,rN=z.rN; for(int i=0;i<4000;i++){R t=r*(1+0.001*i);R N=1-2*M/t+E*E/(4*t*t)+t*t;if(N<Nm){Nm=N;rN=t;}}
  double q=(double)g/10;
  printf("%.10g %.10g M= %.10g N= %.10g om= %.9g Nmin= %.4e at %.7g red= %.4e lnS= %.6g rm= %.5g sm= %.2e ds= %.1e\n",(double)EX(x),(double)EX(y),(double)(10*M),(double)(2.5*E/q),(double)om,(double)Nm,(double)rN,(double)(1/(S0*S0)),(double)z.y[5],(double)r,(double)z.sm,ds);fflush(stdout);}
int main(int c,char**v){if(getenv("NODE"))NODE=atoi(getenv("NODE"));double q=atof(v[1]);g=q;g*=10;
  R x0=log(atof(v[2])),ya=log(atof(v[3])),yb=log(atof(v[4]));int dir=atoi(v[5]),mx=atoi(v[6]);double dsm=atof(v[7]);tol=atof(v[8]);double dsmin=c>9?atof(v[9]):1e-10;
  R xp,yp;Res z;int k=bis(x0,ya,x0,yb,&xp,&yp,&z);if(k!=1){printf("start fail %d\n",k);return 1;}
  pr(xp,yp,z,0);
  R tx=dir,ty=0;double ds=dsm*0.25,fr=0.4;int first=1;
  for(int n=0;n<mx;){
    R px=xp+ds*tx,py=yp+ds*ty,h=first?ds:ds*fr;R xn,yn;Res zn; if(first){h=ds*3;}
    k=bis(px+ty*h,py-tx*h,px-ty*h,py+tx*h,&xn,&yn,&zn);
    if(k!=1){ds*=0.5;if(fr<3)fr*=1.4;if(ds<dsmin)break;continue;}
    fr=0.4;
    double dx=(double)(xn-xp),dy=(double)(yn-yp),d=sqrt(dx*dx+dy*dy);double co=dx/d*(double)tx+dy/d*(double)ty;
    tx=dx/d;ty=dy/d;xp=xn;yp=yn;n++;pr(xp,yp,zn,ds);first=0;
    if(co>0.995&&ds<dsm)ds*=1.5; if(co<0.97)ds*=0.5;
  }
  printf("# end ds=%.2e shoots %d\n",ds,nsh);}
