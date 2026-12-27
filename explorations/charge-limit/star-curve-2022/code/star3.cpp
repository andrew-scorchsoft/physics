#include "star.hpp"
#include <cstdlib>
#include <cstring>
#include <string>
#include <math.h>
#ifndef REAL
#define REAL Q
#endif
typedef REAL T;
double D(T x){return (double)x;}
T parse(const char*s){ return (T)strtoflt128(s,0);}
const char* S(Q x){static char b[8][64];static int i=0;i=(i+1)%8;quadmath_snprintf(b[i],64,"%.34Qg",x);return b[i];}
Par<T> P; T TOL; int KK; int LOGA=0; double RMAX=2000,PT=1e-8; int NODESTOP=1;
struct Res{T F;int status;int nodes;T hmin,rmin,lmin; T Om,M,Qe,psip,n0; double l; T cons; T kth; T y[NV]; int turned;};
FILE*prof=0; double DLP=0;
Res shoot(T s0,T A0){
  T y[NV],yn[NV]; T l=T(0.08)/SQRT(1+A0*A0*(1+s0*s0/4)); if(l>T(4)/100)l=T(4)/100;
  start(s0,A0,l,y,P); GBS<T> g(KK,TOL);
  T H=l; Res R; memset(&R,0,sizeof R); R.hmin=1e30; R.cons=0;
  bool afterfirst=false; double lastp=-1e9; int psign=1;
  T pmax=0,pmin=1e30; long ns=0; int nrej=0;
  T yp[NV]; for(int i=0;i<NV;i++)yp[i]=y[i];
  while(true){
    T err; bool ok=g.step(y,H,yn,err,P);
    if(!ok||err>TOL){ T fac=ok?T(0.9)*POW(TOL/err,T(1)/(2*KK+1)):T(0.2); if(fac<T(0.2))fac=T(0.2); H*=fac; if(H<T(1e-5)*y[0]){R.status=3;break;} continue;}
    // locate minimum of h^2 (h' sign change from - to +)
    T f0[NV],f1[NV]; rhs(y,f0,P); rhs(yn,f1,P);
    if(f0[1]<0&&f1[1]>=0){ // refine by secant on step length
      T lo=0,hi=H,flo=f0[1],fhi=f1[1],ym[NV],e2,fm[NV]; 
      for(int it=0;it<60;it++){T m=lo+(hi-lo)*(-flo)/(fhi-flo); if(it%3==2)m=(lo+hi)/2; g.step(y,m,ym,e2,P); rhs(ym,fm,P); if(fm[1]<0){lo=m;flo=fm[1];}else{hi=m;fhi=fm[1];} if(hi-lo<T(1e-14)*H||fm[1]==0)break;}
      if(ym[1]<R.hmin){R.hmin=ym[1];R.rmin=ym[0];R.lmin=l+hi;R.kth=ym[2];}
    }
    l+=H; for(int i=0;i<NV;i++)y[i]=yn[i];
    ns++;
    { // constraint: 2k h/r + (h^2-1)/r^2 + Lam - 2al p_r =0
      T r=y[0],s2=y[3]*y[3],E=y[6]/(r*r); T c=2*y[2]*y[1]/r+(y[1]*y[1]-1)/(r*r)+P.Lam-2*P.al*(y[5]*y[5]*s2+y[4]*y[4]-(1-EXP(-s2))-E*E/2); c=ABS(c)*r*r; if(c>R.cons)R.cons=c; }
    if(prof&&D(l)-lastp>=DLP){lastp=D(l);fprintf(prof,"%.17g",D(l));for(int i=0;i<NV;i++)fprintf(prof," %.17g",D(y[i]));fprintf(prof,"\n");}
    if(y[3]*psign<0){psign=-psign;R.nodes++;}
    T fac=err>0?T(0.9)*POW(TOL/err,T(1)/(2*KK+1)):T(3); if(fac>3)fac=3; if(fac<T(0.2))fac=T(0.2); H*=fac; if(H>T(1.5))H=T(1.5);
    if(y[1]<=0){R.status=1;break;}               // r turns round: closes off (h=0)
    {T ap=ABS(y[3]); if(ap>pmax)pmax=ap; if(D(y[0])>3){ if(ap<pmin)pmin=ap; if(y[3]*y[4]>0&&ap>1000*pmin){R.status=5;break;} }}
    if(R.nodes>0&&NODESTOP){R.status=6;break;}
    if(ABS(y[3])>8+2*ABS(s0)){R.status=2;break;}            // scalar runs away
    if(D(y[0])>RMAX&&ABS(y[3])<T(PT)*pmax){R.status=0;break;}
    if(D(l)>5000||ns>3000){R.status=4;break;}
  }
  T r=y[0]; R.l=D(l);
  R.F=y[3]; if(R.status) {for(int i=0;i<NV;i++)R.y[i]=y[i];return R;}
  // psi ~ a r^-6 + b r^3 (only for Lam=-1/6: Delta_+=6, Delta_-=-3)
  T psr=y[4]/y[1];
   T dp=(3+SQRT(9-12/P.Lam))/2, dm=3-dp;
  T b=(r*psr+dp*y[3])/(dp-dm); // coefficient*r^{-dm}
  R.F=b*POW(r,dm); R.psip=(y[3]-b)*POW(r,dp);
  // sigma(inf): n/h=sigma. W_inf = A n ; V~Phi - Q/r so W(r)=W_inf + e Q/r
  T sig=EXP(y[7])/y[1];
  R.n0=1/sig;                    // lapse sqrt(-g_tt) at the centre with sigma(inf)=1
  R.Qe=y[6];
  T W=y[5]*EXP(y[7])/sig;
  R.Om=W-P.e*R.Qe/r;             // W=omega-eV=omega-e Phi+eQ/r
  T m=r*(1-y[1]*y[1])/2; R.M=m-P.Lam*r*r*r/6+P.al*R.Qe*R.Qe/(2*r);
  for(int i=0;i<NV;i++)R.y[i]=y[i];
  return R;
}
void pr(const char*tag,T s0,T A0,const Res&R){
  printf("%s s0 %s A0 %s F %.6e st %d nodes %d Om %.17g M %.17g QN %.17g psip %.12g Nmin %.17g rmin %.17g kth %.10g sig0 %.17g l %.5f lmin %.6f cons %.2e\n",tag,S(s0),S(A0),D(R.F),R.status,R.nodes,D(R.Om),D(R.M),D(-R.Qe/P.e),D(R.psip),D(R.hmin*R.hmin),D(R.rmin),D(R.kth),D(R.n0),R.l,D(R.lmin),D(R.cons));
}
// curve trace: circle of radius d (scaled by ws in s0, wa in A0) round the current point, bisect the angle on 'has >=1 node'
int side(const Res&R){return R.F>0&&R.nodes==0?1:-1;}
int trace(T s0,T A0,double th,double d,double dmax,double dmin,int nmax,double ws,double wa){
  double wid=getenv("WID")?atof(getenv("WID")):1.0; T eps=sizeof(T)==16?(TOL<T(1e-20)?T(1e-33):T(1e-19)):T(1e-16);
  int cnt=0;
  while(cnt<nmax){
    auto pt=[&](T a,T&s,T&A){ // angle a relative to th: cos,sin via double base + small-angle exact rotation in T
      T c=cosq((__float128)a+(__float128)th),sn=sinq((__float128)a+(__float128)th); s=s0+T(d)*T(ws)*c;A=LOGA?A0*EXP(T(d)*T(wa)*sn):A0+T(d)*T(wa)*sn;};
    T lo=-wid,hi=wid,s,A; pt(lo,s,A);int sl=side(shoot(s,A));pt(hi,s,A);int sh=side(shoot(s,A));
    if(sl==sh){ // finer search
      bool found=false; T prev=lo;int sp=sl; for(int i=1;i<=24;i++){T a=-wid+2*wid*i/24;pt(a,s,A);int q=side(shoot(s,A)); if(q!=sp){lo=prev;hi=a;sl=sp;found=true;break;} prev=a;}
      if(!found){d/=2;if(d<dmin){printf("lost d %g\n",d);return 1;}continue;} }
    double w0=D(hi-lo);
    while(hi-lo>eps/T(d)){T m=(lo+hi)/2;if(m==lo||m==hi)break;pt(m,s,A);if(side(shoot(s,A))==sl)lo=m;else hi=m;}
    Res R; pt(lo,s,A);R=shoot(s,A); if(R.status){T s2,A2;pt(hi,s2,A2);Res R2=shoot(s2,A2);if(R2.status==0){R=R2;s=s2;A=A2;}}
    if(R.status==1){d/=2;if(d<dmin){printf("lost(h0) d %g\n",d);pr("bad",s,A,R);return 1;}continue;}
    double turn=D(lo); pr("pt",s,A,R);fflush(stdout);cnt++; if(getenv("QUIT")&&(D(R.hmin)<1e-4||D(R.Om)>15||D(A)>1e4))return 0;
    s0=s;A0=A;th+=turn; if(fabs(turn)<0.15&&d<dmax)d*=1.4; else if(fabs(turn)>0.4)d/=1.6;
    if(d<dmin)return 0;
  }
  return 0;
}
int main(int c,char**v){
  // star e tol K cmd ...
  P.e=parse(v[1]);P.al=T(1)/10;P.Lam=T(-1)/6;TOL=parse(v[2]);KK=atoi(v[3]); if(getenv("RMAX"))RMAX=atof(getenv("RMAX")); if(getenv("PT"))PT=atof(getenv("PT")); if(getenv("NODES"))NODESTOP=0; if(getenv("LOGA"))LOGA=1; if(getenv("AL"))P.al=parse(getenv("AL"));
  std::string cmd=v[4];
  if(cmd=="one"){ if(c>7){prof=fopen(v[7],"w");DLP=atof(v[8]);} T s=parse(v[5]),A=parse(v[6]); Res R=shoot(s,A); pr("one",s,A,R);}
  if(cmd=="scan"){ T s=parse(v[5]); double a0=atof(v[6]),a1=atof(v[7]); int n=atoi(v[8]); for(int i=0;i<=n;i++){T A=a0+(a1-a0)*i/n;Res R=shoot(s,A);printf("%.6f st %d nodes %d F %.4e r %.4g psi %.3g hmin %.4g\n",D(A),R.status,R.nodes,D(R.F),D(R.y[0]),D(R.y[3]),D(R.hmin));}}
  if(cmd=="map"){ double s0=atof(v[5]),s1=atof(v[6]);int ns=atoi(v[7]);double a0=atof(v[8]),a1=atof(v[9]);int na=atoi(v[10]);
    // rows A0 descending; lower case=ended by h->0, digits/letters: nodes count
    for(int i=na;i>=0;i--){double A=a0+(a1-a0)*i/na;printf("%.4f ",A);for(int j=0;j<=ns;j++){Res R=shoot(T(s0+(s1-s0)*j/ns),T(A)); char ch=R.status==1?(R.F>0?'a':'A')+std::min(R.nodes,24):(R.nodes<10?'0'+R.nodes:'#'); if(R.status==4||R.status==3)ch='?'; putchar(ch);}putchar(10);fflush(stdout);} }
  if(cmd=="trace") return trace(parse(v[5]),parse(v[6]),atof(v[7]),atof(v[8]),atof(v[9]),atof(v[10]),atoi(v[11]),atof(v[12]),atof(v[13]));
  if(cmd=="solve"){ // fixed s0, bracket in A0
    T s=parse(v[5]),lo=parse(v[6]),hi=parse(v[7]); Res a=shoot(s,lo),b=shoot(s,hi); if((a.F<0)==(b.F<0)){printf("no bracket %g %g\n",D(a.F),D(b.F));return 1;}
    T eps=sizeof(T)==16?(TOL<T(1e-20)?T(1e-33):T(1e-18)):T(1e-15); Res R;T m=lo; 
    while(ABS(hi-lo)>eps*ABS(hi)){m=(lo+hi)/2; if(m==lo||m==hi)break; R=shoot(s,m); if((R.F<0)==(a.F<0))lo=m; else hi=m;}
    R=shoot(s,lo); if(R.status){Res R2=shoot(s,hi); if(R2.status==0)R=R2;} pr("sol",s,m,R); printf("bracket %s %s\n",S(lo),S(hi)); }
  return 0;
}
