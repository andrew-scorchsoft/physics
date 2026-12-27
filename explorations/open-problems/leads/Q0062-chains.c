// 2D test, null coords u,v in [0,1]^2, volume = du dv, tau^2 = 2 du dv. 
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct{double u,v;}P;
static unsigned long long s[2]={88172645463325252ULL,1234567ULL};
static double R(){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return ((s[1]+b)>>11)*0x1p-53;}
int cu(const void*a,const void*b){const P*x=a,*y=b;return x->u<y->u?-1:x->u>y->u?1:(x->v<y->v?-1:x->v>y->v);}
static P*A,*B;static long N; // A sorted by u, B = (v,u) sorted by v
static long lb(P*a,double x){long l=0,h=N;while(l<h){long m=(l+h)/2;if(a[m].u<x)l=m+1;else h=m;}return l;}
static long cnt(double u,double v,double a,double b){ // [u,u+a]x[v,v+b]
  P*q=A;if(b<a){q=B;double t=u;u=v;v=t;t=a;a=b;b=t;}
  long c=0;for(long i=lb(q,u);i<N&&q[i].u<=u+a;i++)if(q[i].v>=v&&q[i].v<=v+b)c++;return c;}
static double*T;
static long lis(double u,double v,double a,double b){long l=0;for(long i=lb(A,u);i<N&&A[i].u<=u+a;i++){double w=A[i].v;if(w<v||w>v+b)continue;
  long lo=0,hi=l;while(lo<hi){long m=(lo+hi)/2;if(T[m]<=w)lo=m+1;else hi=m;}T[lo]=w;if(lo==l)l++;}return l;}
static double rho,L,tmin,tmax;
static double K(double u,double v,double a,double b){ if(u<0||v<0||u+a>1||v+b>1)return 0;double t=sqrt(2*a*b);if(t<tmin||t>tmax)return 0;
  double m=rho*a*b;return (cnt(u,v,a,b)-m)/sqrt(m*L);}
int main(int c,char**g){rho=atof(g[1]);int mode=atoi(g[2]);double r=atof(g[3]);s[1]+=atoi(g[4])*7919ULL;for(int i=0;i<50;i++)R();
 L=log(rho);double cs=0.5;tmin=L/(cs*sqrt(rho));tmax=cs; // tau_min = c*^-1 rho^-1/2 log
 long cap=rho*1.2+1e4+20*sqrt(rho*L);A=malloc(cap*sizeof(P));B=malloc(cap*sizeof(P));T=malloc(cap*8);N=0;
 if(mode==0){ // Poisson (normal approx to count)
  double z=sqrt(-2*log(R()+1e-300))*cos(6.283185307*R());long n=rho+sqrt(rho)*z;for(long i=0;i<n;i++){A[N].u=R();A[N++].v=R();}
 } else { // golden lattice, covolume 1/rho, random shift: (a+b phi, a+b phi')
  double f=(1+sqrt(5))/2,f2=1-f,sc=1/sqrt(rho*sqrt(5.)),su=R(),sv=R();double M=1/sc;
  // u=(a+b f+su)sc in[0,1), v=(a+b f2+sv)sc
  for(long b=-(long)(M/sqrt(5))-3;b<=M/sqrt(5)+3;b++){double lo=fmax(-b*f-su,-b*f2-sv),hi=fmin(M-b*f-su,M-b*f2-sv);for(long a=ceil(lo);a<=hi;a++){A[N].u=(a+b*f+su)*sc;A[N++].v=(a+b*f2+sv)*sc;}}
 }
 long N0=N;double v=r*sqrt(2*rho); if(r>0){double d=1/v; for(double t=0.5*d;t<sqrt(2.);t+=d){A[N].u=t/sqrt(2.);A[N++].v=t/sqrt(2.);}}
 qsort(A,N,sizeof(P),cu);for(long i=0;i<N;i++){B[i].u=A[i].v;B[i].v=A[i].u;}qsort(B,N,sizeof(P),cu);
 double mx[4]={0},mn[4]={0};long nt[4]={0};
 int W=rho>3e6?6000:20000;
 for(int k=0;k<4*W;k++){int ty=k%4;double t=ty==1?tmin*(1+1e-6):tmin*pow(tmax/tmin,R());double bmax=log(0.98*sqrt(2.)/t);if(bmax<0)continue;
  double e=ty==0?(2*R()-1)*bmax*0.3:(2*R()-1)*bmax; if(ty==2)e=(R()<.5?-1:1)*bmax*(0.9+0.1*R()); // nearly null
  double a=t/sqrt(2.)*exp(e),b=t/sqrt(2.)*exp(-e);if(a>1||b>1)continue;double u,w;
  if(ty==0||ty==3){u=R()*(1-a);w=R()*(1-b);} else {double c0=fmax(a,b)/2+(1-fmax(a,b))*R();u=c0-a/2;w=c0-b/2;}
  double q=K(u,w,a,b);nt[ty]++;if(q>mx[ty])mx[ty]=q;if(q<mn[ty])mn[ty]=q;}
 printf("rho=%.0e %s r=v/sqrt(2rho)=%.2f L=%.1f npts=%ld+%ld\n  max signed excess/sqrt(rhoV L): generic %.2f/%.2f; tau_min on line %.2f/%.2f; near-null on line %.2f/%.2f; boosted off line %.2f/%.2f\n",rho,mode?"golden":"poisson",r,L,N0,N-N0,mx[0],mn[0],mx[1],mn[1],mx[2],mn[2],mx[3],mn[3]);
 // hill climb both signs
 double best[2]={0,0};int S=rho>3e6?25:60;for(int sg=0;sg<2;sg++)for(int k=0;k<S;k++){double t=tmin*pow(1.01+ (tmax/tmin-1.01)*R(),k%2?0.1:0.5),bm=log(0.95*sqrt(2.)/t);if(bm<0)bm=0;double e=(2*R()-1)*bm;double a=t/sqrt(2.)*exp(e),b=t/sqrt(2.)*exp(-e);if(a>1||b>1)continue;double u=R()*(1-a),w=R()*(1-b);
   if(k%3==0){double c0=fmax(a,b)/2+(1-fmax(a,b))*R();u=c0-a/2;w=c0-b/2;}
   double q=(sg?-1:1)*K(u,w,a,b);for(int i=0;i<1200;i++){double h=0.3*pow(0.001,R());double u2=u+(R()-.5)*h*a,w2=w+(R()-.5)*h*b,a2=a*exp((R()-.5)*h),b2=b*exp((R()-.5)*h);double q2=(sg?-1:1)*K(u2,w2,a2,b2);if(q2>=q){q=q2;u=u2;w=w2;a=a2;b=b2;}}if(q>best[sg])best[sg]=q;}
 printf("  adversarial hill climb: +%.2f / -%.2f\n",best[0],best[1]);
 for(int j=0;j<3;j++){double t=j==0?0.5:j==1?pow(rho,-0.25):tmin,a=t/sqrt(2.);double x=lis(.5-a/2,.5-a/2,a,a);printf("  tau=%.4f on-line chain/(sqrt(2rho)tau)=%.3f",t,x/(sqrt(2*rho)*t));}
 double av=0;for(int i=0;i<20;i++){double a=0.05;double x=lis(0.02+.02*R(),0.6+.3*R(),a,a);av+=x/sqrt(4*rho*a*a)/20;}printf("; off-line %.3f\n",av);
}
