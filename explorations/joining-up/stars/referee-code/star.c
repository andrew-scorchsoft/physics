/* Referee's own star solver. G=c=1, pressure is the independent variable, central pressure = 1.
   The equation of state is eps(p) on any partition: jumps J_k >= 0 at p_k and slope 1+S_k >= 1 above it,
   lifted to eps = 3p wherever it would fall below (cap=3; cap=0 switches the trace constraint off).
   Every admissible eps(p) is a limit of these. Alongside r and m we carry their exact derivatives with
   respect to central pressure at fixed p, and the baryon number, so that stability is decided by the
   zero-frequency radial mode itself: stable iff the Lagrangian displacement has no node and dN/dpc > 0
   (interfaces stay at their transition pressure, i.e. fast phase changes).
   out: C, M, R, dN (scaled), max xi (must be <0), dM, number of xi sign changes, p/eps at centre */
#include <math.h>
#define P4 (4*M_PI)
typedef struct {double a,b,ea,s;} Seg;
static void rhs(double y,const double*u,const Seg*g,double*d,double pc){
  double p=pc-y*y, e=g->ea+g->s*(p-g->a), r=u[0],m=u[1],dr=u[2],dm=u[3],H=u[5];
  double A=r*(r-2*m), B=(e+p)*(m+P4*r*r*r*p);
  double f=2*y*A/B;                       /* dr/dy */
  double fr=2*y*((2*r-2*m)/B - A*(e+p)*3*P4*r*r*p/(B*B)), fm=2*y*(-2*r/B - A*(e+p)/(B*B));
  double df=fr*dr+fm*dm;
  double x=1-2*m/r, sx=1/sqrt(x), n=(e+p)*exp(-H);
  d[0]=f; d[1]=P4*r*r*e*f; d[2]=df; d[3]=P4*e*(2*r*dr*f+r*r*df);
  /* d(1/sqrt x) = -.5 x^-1.5 dx, dx = -2dm/r + 2m dr/r^2 */
  double dx=-2*dm/r+2*m*dr/(r*r);
  d[4]=P4*n*(2*r*dr*f*sx + r*r*df*sx - r*r*f*0.5*sx/x*dx);
  d[5]=-2*y/(e+p);
}
int star(int n,const double*p,const double*J,const double*S,double cap,int sub,double*out){
  Seg g[2048]; int ng=0; double e=0;       /* p[0]=0 ... p[n]=1 ; J,S length n */
  for(int k=0;k<n;k++){
    double a=p[k],b=p[k+1]; if(e<cap*a)e=cap*a; e+=J[k]; double s=1+S[k];
    if(b<=a) continue;
    if(e+s*(b-a)>=cap*b){g[ng++]=(Seg){a,b,e,s}; e+=s*(b-a);}
    else { double q=(e-s*a)/(cap-s); if(q>a){g[ng++]=(Seg){a,q,e,s};} else q=a; g[ng++]=(Seg){q,b,cap*q,cap}; e=cap*b; }
  }
  if(g[0].ea<=0) return 1;
  double ec=e, pc=1, y0=1e-4, u[6];
  double K=6/(P4*(ec+pc)*(ec+3*pc)), r=y0*sqrt(K);
  u[0]=r;u[1]=P4*r*r*r*ec/3;u[2]=K/(2*r);u[3]=P4*r*r*ec*u[2];u[4]=P4*r*r*(ec+pc)*u[2];u[5]=0;
  double y=y0,mx=-1e300; int nod=0; double last=-1;
  for(int i=ng-1;i>=0;i--){
    double y1=sqrt(pc-g[i].a); if(y1<=y) continue;
    double w=y1-y; int ns=sub+(int)(w*sub*12); double hb=w/ns, yy=y;
    while(yy<y1*(1-1e-14)){ double h=hb; if(h>0.1*yy)h=0.1*yy; if(h>y1-yy)h=y1-yy;   /* small steps near the centre */
      double k1[6],k2[6],k3[6],k4[6],v[6];
      rhs(yy,u,g+i,k1,pc); for(int q=0;q<6;q++)v[q]=u[q]+h/2*k1[q];
      rhs(yy+h/2,v,g+i,k2,pc); for(int q=0;q<6;q++)v[q]=u[q]+h/2*k2[q];
      rhs(yy+h/2,v,g+i,k3,pc); for(int q=0;q<6;q++)v[q]=u[q]+h*k3[q];
      rhs(yy+h,v,g+i,k4,pc);
      for(int q=0;q<6;q++)u[q]+=h/6*(k1[q]+2*k2[q]+2*k3[q]+k4[q]);
      if(!(u[0]>2*u[1])||!isfinite(u[0])) return 2;
      /* xi at both ends of each step: dr - dN / (4 pi r^2 n /sqrt(1-2m/r)) */
      double pp=pc-(yy+h)*(yy+h); double en=g[i].ea+g[i].s*(pp-g[i].a);
      double nn=(en+pp)*exp(-u[5]);
      double xi=u[2]-u[4]*sqrt(1-2*u[1]/u[0])/(P4*u[0]*u[0]*nn); xi/=u[0]; yy+=h;
      if(yy>0.02){ if(xi>mx)mx=xi; if(xi*last<0)nod++; if(xi!=0)last=xi; } /* start-up error decays as 1/r^3 */
    }
    y=y1;
  }
  out[0]=u[1]/u[0];out[1]=u[1];out[2]=u[0];out[3]=u[4]/u[1];out[4]=mx;out[5]=u[3]/u[1];out[6]=nod;out[7]=pc/ec;
  return 0;
}
