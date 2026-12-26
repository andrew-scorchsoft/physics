#include "/home/user/physics/explorations/all-caps/certificate/tm.h"
#include <quadmath.h>
#include <random>
typedef __float128 Q; typedef TM<2,5,4> T2; typedef TM<3,4,0> T3; std::mt19937_64 g(5);
static double ud(double a,double b){ return a+(b-a)*(double)(g()%1000003)/1000003.0; }
static long bad_=0,n_=0; static void chk(I r,Q v,const char*w){ n_++; Q tol=0; if(!((Q)r.lo()<=v+tol&&v-tol<=(Q)r.h)){ if(bad_++<10)printf("VIOL %s %.17g %.17g %.17g\n",w,r.lo(),(double)v,r.h);} }
template<class T,int NV,int NE> static Q ev(const T&a,double*x,double*e,Q*pick){ Q s=0; for(int i=0;i<T::NC;i++){Q p=pick[i]*((Q)a.c[i].h-(Q)a.c[i].lo())+(Q)a.c[i].lo(); for(int v=0;v<NV;v++)for(int k=0;k<a.tb.ex[i][v];k++)p*=x[v]; s+=p;} for(int k=0;k<NE;k++)s+=(Q)a.e[k].lo()*e[k]; return s;}
template<class T,int NV,int NE> static I pt(const T&a,double*x,double*e){ I s(0.0); for(int i=0;i<T::NC;i++){I p=a.c[i];for(int v=0;v<NV;v++)for(int k=0;k<a.tb.ex[i][v];k++)p=p*I(x[v]);s=s+p;} for(int k=0;k<NE;k++)s=s+a.e[k]*I(e[k]); return s;}
template<class T,int NV,int NE> static void go(const char*nm){ for(int it=0;it<60000;it++){ T a(ud(.6,1.5)),b(ud(-2,2)); double sc=pow(10,ud(-4,-.9)); for(int i=1;i<T::NC;i++){a.c[i]=I(ud(-1,1)*sc/3);b.c[i]=I(ud(-1,1)*sc);if(i%3==0){double w=1e-9;a.c[i]=a.c[i]+iv(-w,w);b.c[i]=b.c[i]+iv(-w,w);}} for(int k=0;k<NE;k++){a.e[k]=I(ud(-1,1)*sc/3);b.e[k]=I(ud(-1,1)*sc);}
  double x[3],e[4]; for(int v=0;v<3;v++)x[v]=(it%2)?(g()%2?1:-1):ud(-1,1); for(int k=0;k<4;k++)e[k]=(it%2)?(g()%2?1:-1):ud(-1,1); Q pk[200],pl[200]; for(int i=0;i<200;i++){pk[i]=g()%2;pl[i]=g()%2;}
  Q A=ev<T,NV,NE>(a,x,e,pk),B=ev<T,NV,NE>(b,x,e,pl);
  #define P(z) pt<T,NV,NE>(z,x,e)
  T r=a*b; chk(P(r),A*B,"mul");chk(rng(r),A*B,"rngmul"); r=a+b;chk(P(r),A+B,"add"); r=a-b;chk(P(r),A-B,"sub"); BADF=false; r=inv(a); if(!BADF){chk(P(r),1/A,"inv");chk(rng(r),1/A,"rnginv");} BADF=false; r=tsqrt(a); if(!BADF){chk(P(r),sqrtq(A),"sqrt");} BADF=false; } printf("%s done\n",nm); }
int main(){ fesetround(FE_UPWARD); go<T2,2,4>("T2"); go<T3,3,0>("T3");
 for(long it=0;it<3000000;it++){ double s=pow(10,ud(-3,3)); double a0=ud(-1,1)*s,a1=a0+ud(0,1)*(it%3?s:1e-12*s),b0=ud(-1,1),b1=b0+ud(0,1); I a=iv(a0,a1),b=iv(b0,b1); Q A=(g()%2)?a0:a1,B=(g()%2)?b0:b1; chk(a*b,A*B,"I*");chk(a+b,A+B,"I+");chk(a-b,A-B,"I-"); if(b.lo()>0||b.h<0)chk(a/b,A/B,"I/"); if(a.lo()>0)chk(isqrt(a),sqrtq(A),"Isqrt"); chk(iexp(b*I(.5)),expq(B/2),"exp"); if(B!=0)chk(iexm(b*I(.5)),expm1q(B/2)/(B/2),"exm"); BADF=false; }
 printf("checks %ld violations %ld\n",n_,bad_); }
