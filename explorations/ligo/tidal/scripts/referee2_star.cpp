// Referee 2: independent structure + radial zero mode + tidal solver, in log-enthalpy h. Units: G=c=1, density unit 1e15 g/cc.
// EOS = list of pieces in rising h. kind 0: polytrope {K,G,a}; kind 1: constant sound speed {s,w0=e0+p0,p0}, all with h0 at the bottom.
// Radial: MTW box 26.1 at omega^2 = om2. z=r^2 e^-Phi xi, F=P z'. Slow junction: z,F continuous. Fast: xi - Dp/p' continuous.
#include <cmath>
#include <vector>
#include <cstdio>
using namespace std;
struct Pc{int kind;double h0,h1,a,b,c;};
static const double PI4=4*M_PI;
static inline void eos(const Pc&q,double h,double&e,double&p,double&cs){
  if(q.kind==0){double x=expm1(h)-q.c;double rg=x*(q.b-1)/(q.a*q.b);double r=pow(rg,1/(q.b-1));p=q.a*pow(r,q.b);e=(1+q.c)*r+p/(q.b-1);cs=q.b*p/(e+p);}
  else{double w=q.b*exp((h-q.h0)*(1+1/q.a));p=q.c+q.a/(1+q.a)*(w-q.b);e=w-p;cs=q.a;}}
// y: r m Y z F | derivative with respect to h
static void rhs(const Pc&q,double h,double hc,double om2,const double*y,double*d){
  double e,p,cs;eos(q,h,e,p,cs);double r=y[0],m=y[1],Y=y[2],r2=r*r,f=1-2*m/r,A=m+PI4*r2*r*p;
  double dr=-r2*f/A; d[0]=dr; d[1]=PI4*r2*e*dr;
  double el=1/f, nu=2*A*el/r2; // nu' = 2 Phi'
  d[2]=dr*(-Y*Y-Y*el*(1-PI4*r2*(e-p))-r2*(PI4*el*(5*e+9*p+(e+p)/cs)-6*el/r2-nu*nu))/r;
  double L=sqrt(el),ph=hc-h,X=L*exp(3*ph),pp=-(e+p)*nu/2; // Phi measured from the centre
  double P=(e+p)*cs/r2*X, Q=X*(pp*pp/(e+p)/r2-4*pp/(r2*r)-2*PI4*(e+p)*p/r2*el), W=(e+p)/r2*L*L*L*exp(ph);
  d[3]=dr*y[4]/P; d[4]=-dr*(Q+om2*W)*y[3];}
// jumps are read off from the pressure-continuous but energy-discontinuous junction between pieces
// out: M R k2 Lam zsurfsign F nodes hc pc ; returns 0 ok
extern "C" int star(int n,const double*E,double hc,double om2,int fast,int N,double*out){
  const Pc*S=(const Pc*)0;static thread_local vector<Pc> v;v.clear();for(int i=0;i<n;i++){const double*t=E+6*i;v.push_back({(int)t[0],t[1],t[2],t[3],t[4],t[5]});}
  int k=n-1;while(k>0&&v[k].h0>=hc)k--;
  double e,p,cs;eos(v[k],hc,e,p,cs);double pc=p;
  double y[5];int nodes=0;double h=hc;
  // centre series
  double span=hc-v[k].h0; double t0=1e-3*sqrt(span<hc*.5?span:hc*.5);
  {double B=PI4*(e/3+p),dh=t0*t0,r=sqrt(2*dh/B),e1,p1,c1;eos(v[k],hc-.6*dh,e1,p1,c1);y[0]=r;y[1]=PI4/3*e1*r*r*r;y[2]=2;y[3]=1;y[4]=3*(e+p)*cs/(r*r*r);}
  // scale z so z(r0)=1: z=r^3/r0^3, F=P z' = (e+p)cs/r^2 *3/r0
  auto step=[&](const Pc&q,double tA,double tB,int mode){ // mode 0: h=hc-t^2 ; 1: h=t ; 2: h=exp(t)
    double H=tB-tA,k1[5],k2[5],k3[5],k4[5],u[5];
    auto D=[&](double t,const double*Y,double*d){double hh,j;if(mode==0){hh=hc-t*t;j=-2*t;}else if(mode==1){hh=t;j=1;}else{hh=exp(t);j=hh;}rhs(q,hh,hc,om2,Y,d);for(int i=0;i<5;i++)d[i]*=j;};
    D(tA,y,k1);for(int i=0;i<5;i++)u[i]=y[i]+H/2*k1[i];D(tA+H/2,u,k2);for(int i=0;i<5;i++)u[i]=y[i]+H/2*k2[i];D(tA+H/2,u,k3);for(int i=0;i<5;i++)u[i]=y[i]+H*k3[i];D(tB,u,k4);
    double z=y[3];for(int i=0;i<5;i++)y[i]+=H/6*(k1[i]+2*k2[i]+2*k3[i]+k4[i]); if(z*y[3]<0)nodes++;};
  for(int i=k;i>=0;i--){const Pc&q=v[i];double lo=q.h0,hi=(i==k)?hc:q.h1;
    if(i<k){double e1,p1,c1,e2,p2,c2;eos(v[i+1],v[i+1].h0,e1,p1,c1);eos(q,q.h1,e2,p2,c2);double de=e1-e2;
      if(fabs(de)>1e-9*e1){double r=y[0],m=y[1],A=m+PI4*r*r*r*p1,g=A/(r*(r-2*m));y[2]-=PI4*r*r*r*de/A;
        if(fast){double ph=hc-hi; // Dp = -F e^{-L-2Phi}; xi=z e^Phi/r^2 ; p'=-(e+p)g
          double Dp=-y[4]*sqrt(1-2*m/r)*exp(-2*ph);double z0=y[3];y[3]+=(-Dp/((e2+p2)*g)+Dp/((e1+p1)*g))*r*r*exp(-ph);if(z0*y[3]<0)nodes++;}}}
    if(i==k){double T=sqrt(hc-lo);if(i==0&&lo<=0){return 1;}for(int j=0;j<N;j++)step(q,t0+(T-t0)*j/N,t0+(T-t0)*(j+1)/N,0);}
    else if(lo>.003){for(int j=0;j<N;j++)step(q,hi+(lo-hi)*j/N,hi+(lo-hi)*(j+1)/N,1);}
    else{double a=log(hi),b=log(lo>0?lo:1e-7);int M=lo>0?N:3*N;for(int j=0;j<M;j++)step(q,a+(b-a)*j/M,a+(b-a)*(j+1)/M,2);}
    if(!(y[0]>2*y[1]))return 2;}
  double r=y[0],m=y[1],C=m/r,Y=y[2],o=1-2*C;r=2*m/(1-(1-2*C)*exp(-2e-7*0-2*1e-7));
  double num=1.6*pow(C,5)*o*o*(2+2*C*(Y-1)-Y),den=2*C*(6-3*Y+3*C*(5*Y-8))+4*C*C*C*(13-11*Y+C*(3*Y-2)+2*C*C*(1+Y))+3*o*o*(2-Y+2*C*(Y-1))*log(o);
  double k2=num/den;out[0]=m;out[1]=r;out[2]=k2;out[3]=2./3*k2/pow(C,5);out[4]=y[3];out[5]=y[4];out[6]=nodes;out[7]=pc;return 0;}
