// continue a contour to its end with polynomial prediction in x=ln s0. args: q file(lines "s0 w") tol maxpts dsmin
#include "bs.h"
#include <string.h>
static double tol; static Res S(R x,R y){return shoot(EX(x),EX(y)*10/g,tol,0,60);}
int main(int c,char**v){g=atof(v[1]);g*=10;tol=atof(v[3]);int mx=atoi(v[4]);double dmin=atof(v[5]);
 R X[4000],Y[4000];int n=0;double a,b,Nl=1e9;FILE*f=fopen(v[2],"r");while(fscanf(f,"%lf %lf",&a,&b)==2){X[n]=
#ifdef LD
 logl(a);Y[n]=logl(b);
#else
 logq(a);Y[n]=logq(b);
#endif
 n++;}
 double st=(double)(X[n-1]-X[n-2]),err=fabs(st)*.05;int k=0;
 while(k<mx){ if(fabs(st)<dmin)break; R x=X[n-1]+st;
  R x0=X[n-3],x1=X[n-2],x2=X[n-1];R p=Y[n-3]*(x-x1)*(x-x2)/((x0-x1)*(x0-x2))+Y[n-2]*(x-x0)*(x-x2)/((x1-x0)*(x1-x2))+Y[n-1]*(x-x0)*(x-x1)/((x2-x0)*(x2-x1));
  int ok=0;R lo,hi;Res z;double h=err*.5+1e-16;R yn;int c0=S(x,p).cls==1;
  for(int i=0;i<14&&!ok;i++,h*=2.5){for(int s=-1;s<2&&!ok;s+=2){R e=p+s*h;if((S(x,e).cls==1)!=c0){R o=c0?p:e,w=c0?e:p; // o class1, w not
    for(int j=0;j<62;j++){R m=(o+w)/2;Res q=S(x,m);if(q.cls==1)o=m;else{w=m;z=q;}}
    z=S(x,w); if(z.cls==0&&z.sm<1e-6&&(double)z.Nmin<Nl*1.02){ok=1;yn=w;}}}}
  if(!ok){st*=.6;err*=.6;continue;}
  err=fabs((double)(yn-p))+1e-17;X[n]=x;Y[n]=yn;n++;k++;
  R r=z.r,E=z.y[3],S0=EX(z.y[5]),M=z.y[4]+E*E/(8*r);
  printf("%.16g %.16g M= %.10g N= %.10g om= %.9g Nmin= %.4e at %.7g red= %.4e lnS= %.6g rm= %.5g sm= %.2e ds= %.1e\n",(double)EX(x),(double)EX(yn),(double)(10*M),(double)(25*E/g),(double)(g*(z.y[2]/S0+E/r)),(double)z.Nmin,(double)z.rN,(double)(1/S0/S0),(double)z.y[5],(double)r,(double)z.sm,st);fflush(stdout);
  Nl=(double)z.Nmin;st*=1.15;}
 printf("# end st %g\n",st);}
