// Switch in time at T/2, single points y=(0,0), x=(T,0), D=4: long times. The rule then has exactly one insertion:
//   K = k_b(n) + ((b-a)/rho) sum_{z before the switch} k_b(n(z,x)) k_a(n(y,z)),   labels a=1 before, b=2 after.
// Sprinkles the whole causal interval, so there is no boost cut-off. usage: far rho T webs seed [ts/T]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <immintrin.h>
using namespace std;
int main(int c,char**v){double rho=atof(v[1]),T=atof(v[2]);int webs=atoi(v[3]);mt19937_64 g(atol(v[4])*104729+7);double ts=T*(c>5?atof(v[5]):.5);
 uniform_real_distribution<double>U(0,1);normal_distribution<double>G;const double PI=M_PI,amp=sqrt(rho)/(2*PI*sqrt(6.));
 poisson_distribution<long>Po(rho*PI/24*pow(T,4));
 auto k=[&](double mu,long n){double u=sqrt(mu)*pow(24*n/(PI*rho),.25);return (n==0?amp:0)-mu*(u<1e-6?1/(8*PI):j1(u)/(4*PI*u));};
 for(int w=0;w<webs;w++){long N=Po(g);struct P{float t,x,y,z;};vector<P>p(N);
  for(auto&q:p){double s=T/2*pow(U(g),.25),b=cbrt(U(g)),r=s*b,t=(s-r)*(U(g)<.5?-1:1),a=G(g),d=G(g),e=G(g),n=sqrt(a*a+d*d+e*e);q={(float)(t+T/2),(float)(r*a/n),(float)(r*d/n),(float)(r*e/n)};}
  sort(p.begin(),p.end(),[](const P&a,const P&b){return a.t<b.t;});
  vector<float>t(N),x(N),y(N),z(N);for(long i=0;i<N;i++){t[i]=p[i].t;x[i]=p[i].x;y[i]=p[i].y;z[i]=p[i].z;}
  long E=lower_bound(t.begin(),t.end(),(float)ts)-t.begin();vector<int>n1(E,0),n2(E,0);const long B=4096;
  for(long jb=0;jb<N;jb+=B)for(long i=0;i<E;i++){long je=min(N,jb+B);
    __m512 ti=_mm512_set1_ps(t[i]),xi=_mm512_set1_ps(x[i]),yi=_mm512_set1_ps(y[i]),zi=_mm512_set1_ps(z[i]);
    if(jb>i||jb+B<=i){ if(jb>i||jb<i){int m=0;for(long j=jb;j<je;j+=16){__mmask16 kk=j+16>je?(1u<<(je-j))-1:0xffff;
       __m512 a=_mm512_sub_ps(_mm512_maskz_loadu_ps(kk,&t[j]),ti),b=_mm512_sub_ps(_mm512_maskz_loadu_ps(kk,&x[j]),xi),d=_mm512_sub_ps(_mm512_maskz_loadu_ps(kk,&y[j]),yi),e=_mm512_sub_ps(_mm512_maskz_loadu_ps(kk,&z[j]),zi);
       m+=__builtin_popcount(_mm512_mask_cmp_ps_mask(kk,_mm512_fmsub_ps(a,a,_mm512_fmadd_ps(b,b,_mm512_fmadd_ps(d,d,_mm512_mul_ps(e,e)))),_mm512_setzero_ps(),_CMP_GT_OQ));}
       if(jb>i)n2[i]+=m;else n1[i]+=m;}}
    else for(long j=jb;j<je;j++)if(j!=i){float a=t[j]-t[i],b=x[j]-x[i],d=y[j]-y[i],e=z[j]-z[i];if(a*a>b*b+d*d+e*e){if(j>i)n2[i]++;else n1[i]++;}}}
  double d=k(2,N),s=0;for(long i=0;i<E;i++)s+=k(2,n2[i])*k(1,n1[i]);
  printf("%g %d %ld %.6g %.6g\n",T,w,N,d+s/rho,d);fflush(stdout);}}
