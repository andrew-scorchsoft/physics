/* Structure and tidal deformability of slow stars, for matter given as a chain of layers with constant sound speed squared.
   Written for the independent check. Variable: log enthalpy h, dp = (e+p) dh. Layers are solved in closed form for e(h), p(h).
   A layer with c2 = 0 is a density jump. Units: G = c = 1, lengths in km, e and p in MeV/fm^3 (multiplied by K). */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define K 1.3238333e-6     /* G/c^4 in km^-2 per MeV/fm^3 */
#define MS 1.476625        /* G Msun/c^2 in km */
typedef struct{int n; double *h,*e,*p,*c;} Eos;   /* layer i starts at (h,e,p) and has slope c = dp/de */

static void rhs(double r,double m,double y,double e,double p,double c,double *dr,double *dm,double *dy){
  double r2=r*r,f=r-2*m,g=m+4*M_PI*r2*r*p; *dr=-r*f/g; *dm=4*M_PI*r2*e*(*dr);
  double F=(r-4*M_PI*r2*r*(e-p))/f;
  double Q=4*M_PI*r2*r*(5*e+9*p+(e+p)/c)/f-6*r/f-4*g*g/(f*f);
  *dy=-(y*y+y*F+Q)/r*(*dr); }

/* returns 0 if fine. out: M (Msun), R (km), Lambda */
static int star(const Eos*E,double hc,double dh,double*M,double*R,double*L){
  int i=E->n-1; while(i>0&&E->h[i]>hc)i--; while(i>0&&E->c[i]<=0)i--;
  double w0=(E->e[i]+E->p[i]),a=1+1/E->c[i],w=w0*exp(a*(hc-E->h[i])),p=E->p[i]+(w-w0)/a,e=w-p;
  double d=2e-4*hc; double C=e+3*p,r=sqrt(3*d/(2*M_PI*C)),c=E->c[i];
  /* series: h = hc - (2pi/3)(e+3p) r^2 */
  double m=4*M_PI/3*e*r*r*r,y=2-4*M_PI/7*(e/3+11*p+(e+p)/c)*r*r,h=hc-d;
  for(;i>=0;i--){
    if(E->c[i]<=0){ /* jump: going outwards the density falls */
      double de=E->e[i+1]-E->e[i]; y-=4*M_PI*r*r*r*de/(m+4*M_PI*r*r*r*E->p[i]); continue; }
    double hb=E->h[i],W0=E->e[i]+E->p[i],cc=E->c[i],A=1+1/cc; if(h<=hb)continue;
    double lim=dh*(1+3*hb); int small=E->p[i]<1e-3*K,k=0; double full=h-hb,x,s;
#define EP(H) {double ww=W0*exp(A*((H)-hb)); p=E->p[i]+(ww-W0)/A; e=ww-p;}
    while(h>hb*(1+1e-14)+1e-16){ double a1,b1,c1,a2,b2,c2,a3,b3,c3,a4,b4,c4; x=h;
      s=.3*(hc-h); if(s>lim)s=lim; if(small&&s>full/3)s=full/3; if(s>=h-hb)s=h-hb; else if(s>.5*(h-hb))s=.5*(h-hb); s=-s; if(++k>5000)return 1;
      EP(x) rhs(r,m,y,e,p,cc,&a1,&b1,&c1); EP(x+s/2) rhs(r+s/2*a1,m+s/2*b1,y+s/2*c1,e,p,cc,&a2,&b2,&c2);
      rhs(r+s/2*a2,m+s/2*b2,y+s/2*c2,e,p,cc,&a3,&b3,&c3); EP(x+s) rhs(r+s*a3,m+s*b3,y+s*c3,e,p,cc,&a4,&b4,&c4);
      r+=s/6*(a1+2*a2+2*a3+a4); m+=s/6*(b1+2*b2+2*b3+b4); y+=s/6*(c1+2*c2+2*c3+c4); h=x+s; 
      if(!(r>2*m)||!(r<1e3)) return 1; } h=hb; }
  double b=m/r,B=1-2*b; *M=m/MS;*R=r;
  double t=2*b*(6-3*y+3*b*(5*y-8))+4*b*b*b*(13-11*y+b*(3*y-2)+2*b*b*(1+y))+3*B*B*(2-y+2*b*(y-1))*log(B);
  double k2=8*pow(b,5)/5*B*B*(2+2*b*(y-1)-y)/t; *L=2./3*k2/pow(b,5); return !(k2>-1&&k2<1); }

/* layers given as p (MeV/fm3), e, c. Fills h. */
int curve(int n,const double*p,const double*e,const double*c,int nc,const double*pc,double dh,double*M,double*R,double*L){
  Eos E; E.n=n; E.h=malloc(n*8);E.e=malloc(n*8);E.p=malloc(n*8);E.c=malloc(n*8); int bad=0;
  double h=0; for(int i=0;i<n;i++){E.p[i]=p[i]*K;E.e[i]=e[i]*K;E.c[i]=c[i];E.h[i]=h; if(i<n-1&&c[i]>0){double a=1+1/c[i]; h+=log((e[i+1]+p[i+1])/(e[i]+p[i]))/a;}}
  for(int j=0;j<nc;j++){ double P=pc[j]*K; int i=n-1; while(i>0&&(E.p[i]>=P))i--; while(i>0&&E.c[i]<=0)i--; 
    double a=1+1/E.c[i],w0=E.e[i]+E.p[i],hc=E.h[i]+log(1+a*(P-E.p[i])/w0)/a;
    int s=star(&E,hc,dh,M+j,R+j,L+j); if(s){M[j]=R[j]=L[j]=NAN;bad++;} }
  free(E.h);free(E.e);free(E.p);free(E.c); return bad; }
