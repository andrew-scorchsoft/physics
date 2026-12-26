// Star structure, tidal deformability and radial stability for a layered equation of state.
// G=c=1. Layer i starts at pressure p[i] (p[0]=0, rising inwards) with energy density e[i] just inside,
// and deps/dp = k[i] = 1/cs^2 up to p[i+1]. Density jumps are allowed at every layer edge and at the surface.
// Independent variable: h = integral dp/(eps+p). Every layer edge is hit exactly.
// State: u=r^2, V=m/r^3, y (static l=2 tide), X (zero-frequency radial mode; X>0 throughout = stable, fast phase conversion).
#include <cmath>
#include <algorithm>
using namespace std;
static const double P4=4*M_PI;
struct L{double p,e,k,h;};
static int slow=0; // 0: fast phase conversion at jumps, 1: slow (matter doesn't cross the interface)
extern "C" void set_slow(int s){slow=s;}
static inline void eos(const L&l,double h,double&p,double&e){double t=expm1((1+l.k)*(h-l.h))*(l.e+l.p)/(1+l.k);p=l.p+t;e=l.e+l.k*t;}
static void f(const L&l,double h,const double*a,double*d){
  double p,e;eos(l,h,p,e);double u=a[0],V=a[1],y=a[2],X=a[3];
  double E=1/(1-2*u*V),G=(V+P4*p)*E,g=u*G,q=-1/g; // q = dlnr/dh
  double z=P4*u*e,pp=P4*u*p,w=z+pp,v=u*V;
  d[0]=-2/G; d[1]=(P4*e-3*V)*q;
  double r2Q=E*(5*z+9*pp+w*l.k)-6*E-4*g*g;
  d[2]=-(y*y+y*E*(1+pp-z)+r2Q)*q;
  d[3]=(-(g*g+(4*v+2*pp)*E)+X*(3-g-w*E)+l.k*X*(g-X))*q;}
// out: M,R,C,k2,Lambda,minX(sign),H_c,yR ; returns 0 ok, 1 fail
extern "C" double lam_from(double C,double y){
  double b=1-2*C,A=2-y+2*C*(y-1);
  double D=2*C*(6-3*y+3*C*(5*y-8))+4*C*C*C*(13-11*y+C*(3*y-2)+2*C*C*(1+y))+3*b*b*A*log1p(-2*C);
  // below C=0.02 the exact form loses digits; not used there in this work
  return 16./15*b*b*A/D;}
extern "C" int star(int n,const double*p,const double*e,const double*k,double pc,double tol,double*out){
  if(n>512)return 1; static thread_local L l[512];double h=0;int c=0;
  for(int i=0;i<n;i++){ if(i)h=l[i-1].h+log1p((1+l[i-1].k)*(p[i]-l[i-1].p)/(l[i-1].e+l[i-1].p))/(1+l[i-1].k);
    l[i]={p[i],e[i],k[i],h}; if(p[i]<pc)c=i;}
  double hc=l[c].h+log1p((1+l[c].k)*(pc-l[c].p)/(l[c].e+l[c].p))/(1+l[c].k),pp,ec;
  h=hc;eos(l[c],h,pp,ec);
  double u0=1e-7/ec/P4,G0=P4*(ec/3+pp);double a[4]={u0,P4*ec/3,2.,3/l[c].k};h-=u0*G0/2;bool ok=true;double mx=a[3];
  static const double A[6][5]={{},{.2},{3./40,9./40},{.3,-.9,1.2},{-11./54,2.5,-70./27,35./27},{1631./55296,175./512,575./13824,44275./110592,253./4096}},
   B[6]={0,.2,.3,.6,1,.875},c5[6]={37./378,0,250./621,125./594,0,512./1771},c4[6]={2825./27648,0,18575./48384,13525./55296,277./14336,.25};
  double dh=-u0*G0; int steps=0;
  for(int i=c;i>=0;i--){double hb=l[i].h; if(h<=hb)return 1;
    while(h>hb){ bool last=false; if(h+dh<=hb){dh=hb-h;last=true;}
      double K[6][4],t[4];
      for(int s=0;s<6;s++){for(int j=0;j<4;j++){t[j]=a[j];for(int m=0;m<s;m++)t[j]+=dh*A[s][m]*K[m][j];}f(l[i],h+B[s]*dh,t,K[s]);}
      double er=0,nw[4];for(int j=0;j<4;j++){double x=0,z=0;for(int s=0;s<6;s++){x+=c5[s]*K[s][j];z+=(c5[s]-c4[s])*K[s][j];}nw[j]=a[j]+dh*x;
        if(j<3||ok)er=max(er,fabs(dh*z)/(fabs(nw[j])+fabs(a[j])+(j<2?0:1e-2)));}
      er/=tol; if(++steps>200000||!(er==er))return 1;
      if(er>1){dh*=max(.2,.9*pow(er,-.25));continue;}
      for(int j=0;j<4;j++)a[j]=nw[j]; h+=dh; if(last)h=hb; if(ok){mx=min(mx,a[3]);if(a[3]<=0){ok=false;}} if(!ok)a[3]=0;
      dh*=min(4.,.9*pow(er+1e-12,-.2));}
    double u=a[0],V=a[1],pb=l[i].p,E=1/(1-2*u*V),g=u*(V+P4*pb)*E,v=u*V;
    double eo=i?l[i-1].e+l[i-1].k*(pb-l[i-1].p):0.,de=l[i].e-eo;
    a[2]-=P4*u*de/(v+P4*u*pb);
    if(ok&&i&&slow){a[3]*=(l[i].e+pb)/(eo+pb);} // displacement and Lagrangian pressure change both continuous
    else if(ok&&i){double w=P4*u*(l[i].e+pb),J=a[3]*w/(g-a[3]);double wo=P4*u*(eo+pb);if(J<=0&&a[3]<g)ok=false;
      a[3]=g*J/(wo+J); if(!(a[3]>0))ok=false; if(!ok)a[3]=0; else mx=min(mx,a[3]);}
    if(i)dh=-min(fabs(dh)+1e-4*(l[i].h-l[i-1].h),l[i].h-l[i-1].h);}
  double R=sqrt(a[0]),C=a[0]*a[1],kk=lam_from(C,a[2])/1.*1.;
  // lam_from returns Lambda (=2k2/3C^5)
  out[0]=C*R;out[1]=R;out[2]=C;out[4]=kk;out[3]=kk*1.5*pow(C,5);out[5]=ok?1:0;out[6]=hc;out[7]=a[2];out[8]=ok?mx:0;return 0;}
