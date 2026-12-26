/* Averaged inverse-radius designer, M_Pl reduced=1; CLASS units are Mpc.
   All model-dependent state is initialised before parallel k evolution. */
#ifndef WARD_DESIGNER_H
#define WARD_DESIGNER_H
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define WTAB 16384
static double ward_s[WTAB+1];
static int ward_active=0;
static double ward_x0=64., ward_f0=.999;
static double ward_slope(double n,double s,struct background * b){
  double a=exp(n);
  double e4=b->Omega0_g+b->Omega0_ur+
            (b->Omega0_b+b->Omega0_cdm)*a+b->Omega0_lambda*a*a*a*a;
  return -sqrt(3.*b->Omega0_cdm*a/e4)/(2.*ward_x0*ward_f0*sqrt(1.+s*s));
}
static void ward_setup(struct background * b){
  const char *mode=getenv("WARD_MODEL");
  ward_active=mode!=NULL && strcmp(mode,"weak")==0;
  if(!ward_active)return;
  const char *xenv=getenv("WARD_X0"), *fenv=getenv("WARD_F0");
  ward_x0=xenv?atof(xenv):64.; ward_f0=fenv?atof(fenv):.999;
  if(!(ward_f0>0. && ward_f0<1. && ward_x0>0.)) return; /* checked by caller */
  const double step=-30./WTAB;
  ward_s[0]=sqrt((1.-ward_f0)/ward_f0);
  for(int i=0;i<WTAB;i++){
    double n=i*step,s=ward_s[i];
    double k1=ward_slope(n,s,b),k2=ward_slope(n+step/2,s+step*k1/2,b);
    double k3=ward_slope(n+step/2,s+step*k2/2,b),k4=ward_slope(n+step,s+step*k3,b);
    ward_s[i+1]=s+step*(k1+2*k2+2*k3+k4)/6.;
  }
}
struct ward_bg {double x,xp,Ux,me2,rho,xddot;};
static inline struct ward_bg ward_bg_at(struct background *b,double *back) {
  const double a=back[b->index_bg_a], H=back[b->index_bg_H];
  const double hdot=back[b->index_bg_H_prime]/a;
  const double ireal=fmax(0.,fmin(WTAB-1.e-8,-log(a)*WTAB/30.));
  const int i=(int)ireal;
  const double s=ward_s[i]+(ireal-i)*(ward_s[i+1]-ward_s[i]);
  const double tref=3.*back[b->index_bg_rho_cdm]; /* rho/M_Pl^2 */
  const double x=ward_x0*ward_f0*(1.+s*s),rho=tref/(1.+s*s);
  const double p=-sqrt(tref)*s/sqrt(1.+s*s); /* cosmic-time derivative */
  const double acc=(rho/x-3.*H*p)/2.;
  const double Uxx=(rho/x*(-3.*H-2.*p/x)-3.*hdot*p-3.*H*acc)/(2.*p);
  struct ward_bg ret={x,a*p,acc,Uxx+2.*rho/(x*x),rho,acc};
  return ret;
}
#endif
