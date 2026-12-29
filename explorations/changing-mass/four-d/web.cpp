// Fresh simulation of the frozen rule on sprinkled webs. DIM=4 (default) or DIM=2 (validation).
// Units M=1, density rho=(M l)^-4 (DIM 4). Labels: 1 -> 2.
// Every web carries five backgrounds/rules at once, for a blurred source and for a point source at the origin.
// usage: web rho Tmax webs seed [ts] [tube radius, 0=none] [R] [s]
// Output, one line per web, detector time and source type.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <random>
#include <algorithm>
#include <numeric>
#include <immintrin.h>
#include <cstdint>
#include <cstring>
#ifndef DIM
#define DIM 4
#endif
using namespace std; typedef uint64_t u64;
// fields: 0 const frozen(=K_1 alone) 1 switch frozen 2 drift frozen 3 wall frozen
//         4 const step 5 switch step 6 drift step 7 wall step   8 switch fixed-ref 9 drift fixed-ref 10 wall fixed-ref ; 11 spare
const int NF=12;
static inline int popc(const u64*a,const u64*b,long lo,long hi){ // words lo..hi inclusive
  __m512i s=_mm512_setzero_si512(); long i=lo;
  for(;i+8<=hi+1;i+=8) s=_mm512_add_epi64(s,_mm512_popcnt_epi64(_mm512_and_si512(_mm512_loadu_si512(a+i),_mm512_loadu_si512(b+i))));
  if(i<=hi){__mmask8 m=(1u<<(hi+1-i))-1; s=_mm512_add_epi64(s,_mm512_popcnt_epi64(_mm512_and_si512(_mm512_maskz_loadu_epi64(m,a+i),_mm512_maskz_loadu_epi64(m,b+i))));}
  return (int)_mm512_reduce_add_epi64(s);
}
int main(int c,char**v){
  double rho=atof(v[1]),T=atof(v[2]);int webs=atoi(v[3]);unsigned long seed=atol(v[4]);
  double ts=c>5&&atof(v[5])>0?atof(v[5]):T/2, tube=c>6?atof(v[6]):0, R=c>7?atof(v[7]):2, S=c>8?atof(v[8]):1;
  mt19937_64 g(seed*7919+13); uniform_real_distribution<double> U(0,1); normal_distribution<double> G;
  const double PI=M_PI, amp=sqrt(rho)/(2*PI*sqrt(6.));
  double H0=(DIM==4)?R+S:0; // the lens: r< t+H0 and r< T+H0-t, minus tips beyond the supports
  double half=T/2+H0;
#if DIM==4
  double vol=PI/24*pow(2*half,4);
  // H(v)=J1(u)/(4 pi u), u=mu^{1/2} tau_n, u^2 = mu sqrt(n) sqrt(24/(pi rho)) ; table in u^2
  double u2max=2*2*half*2*half*1.05+4; const double du=2e-3; vector<float> H((size_t)(u2max/du)+3);
  for(size_t i=0;i<H.size();i++){double u=sqrt(i*du);H[i]=u<1e-6?1/(8*PI) : ::j1(u)/(4*PI*u);}
#else
  double vol=2*half*half; vector<vector<double>> Lg(3,vector<double>(400000));
  for(int m=1;m<=2;m++){double x=m/(2*rho),p0=1,p1=1-x;Lg[m][0]=.5;Lg[m][1]=.5*p1;for(int n=1;n<399999;n++){double p2=((2*n+1-x)*p1-n*p0)/(n+1);p0=p1;p1=p2;Lg[m][n+1]=.5*p2;}}
#endif
  vector<float> sq(4000000); double sc=sqrt(24/(PI*rho))/2e-3; for(size_t i=0;i<sq.size();i++)sq[i]=sqrt((double)i)*sc;
  poisson_distribution<int> Po(rho*vol);
  // detectors
  vector<double> Td; double T0=DIM==4?2*S:T; for(double x=T0;x<=T+1e-9;x+=.5)Td.push_back(x);
  int nd=Td.size();
  struct P{double t,x,y,z;int ghost;};
  double wn=15/(16*S), bn=1/(4*PI*R*R*R*8/105.); // int 4 pi r^2 (1-r^2/R^2)^2 = 4 pi R^3 *8/105
  for(int w=0;w<webs;w++){
    int n0=Po(g); vector<P> p; p.reserve(n0+nd+1);
    for(int i=0;i<n0;i++){ // uniform in the double cone: |t-T/2|+r<half
#if DIM==4
      // density of r+|t'| =q ~ q^3 ; split: r=q*b with b~3b^2
      double q=half*pow(U(g),.25),b=cbrt(U(g)),r=q*b,t=(q-r)*(U(g)<.5?-1:1),a=G(g),d=G(g),e=G(g),nn=sqrt(a*a+d*d+e*e);
      P s={t+T/2,r*a/nn,r*d/nn,r*e/nn,0};
      if(s.t<-S||s.t>T+S)continue; if(tube>0&&r>tube)continue;
#else
      double u=T*U(g),vv=T*U(g); P s={(u+vv)/2,(u-vv)/2,0,0,0};
#endif
      p.push_back(s);
    }
    p.push_back({0,0,0,0,1}); for(double x:Td)p.push_back({x,0,0,0,2});
    sort(p.begin(),p.end(),[](const P&a,const P&b){return a.t<b.t;});
    long N=p.size(),W=(N+63)/64; vector<float> X(N),Y(N),Z(N),t(N); for(long i=0;i<N;i++){t[i]=p[i].t;X[i]=p[i].x;Y[i]=p[i].y;Z[i]=p[i].z;}
    vector<u64> real(W,0); for(long i=0;i<N;i++)if(!p[i].ghost)real[i>>6]|=1ull<<(i&63);
    vector<u64> Pa(N*W,0),Fu(N*W,0);
    auto rowbits=[&](long i,long lo,long hi,u64*o){ // causal relation of i with lo<=j<hi (time order gives the direction)
      __m512 ti=_mm512_set1_ps(t[i]),xi=_mm512_set1_ps(X[i]),yi=_mm512_set1_ps(Y[i]),zi=_mm512_set1_ps(Z[i]);
      for(long j=lo&~15L;j<hi;j+=16){ __mmask16 k=0xffff; if(j+16>N)k=(1u<<(N-j))-1;
        __m512 a=_mm512_sub_ps(_mm512_maskz_loadu_ps(k,&t[j]),ti),b=_mm512_sub_ps(_mm512_maskz_loadu_ps(k,&X[j]),xi),d=_mm512_sub_ps(_mm512_maskz_loadu_ps(k,&Y[j]),yi),e=_mm512_sub_ps(_mm512_maskz_loadu_ps(k,&Z[j]),zi);
        __m512 q=_mm512_fmsub_ps(a,a,_mm512_fmadd_ps(b,b,_mm512_fmadd_ps(d,d,_mm512_mul_ps(e,e))));
        u64 m=_mm512_mask_cmp_ps_mask(k,q,_mm512_setzero_ps(),_CMP_GT_OQ); 
        if(j<lo)m&=~((1ull<<(lo-j))-1); if(j+16>hi)m&=(1ull<<(hi-j))-1;
        o[j>>6]|=m<<(j&63);}
    };
    for(long i=0;i<N;i++){rowbits(i,0,i,&Pa[i*W]);rowbits(i,i+1,N,&Fu[i*W]);}
    // keep the causal bits (incl. ghosts) for pairing; counts mask ghosts by clearing them from F
    for(long i=0;i<N;i++)for(long k=0;k<W;k++)Fu[i*W+k]&=real[k];
    // labels
    vector<array<float,4>> mu(N); // const switch drift wall
    for(long i=0;i<N;i++){double tt=p[i].t;mu[i]={1.f,(float)(tt<ts?1:2),(float)(1+min(1.,max(0.,tt/T))),(float)(p[i].x<0?1:2)};}
    vector<float> Jb(N,0),Jp(N,0); double nsrc=0;
    for(long i=0;i<N;i++){double r2=p[i].x*p[i].x+p[i].y*p[i].y+p[i].z*p[i].z,tt=p[i].t;
      if(p[i].ghost==1)Jp[i]=1; if(!p[i].ghost&&fabs(tt)<S&&r2<R*R)Jb[i]=wn*pow(1-tt*tt/S/S,2)*bn*pow(1-r2/R/R,2)/rho;}
    vector<array<double,2*NF>> ph(N); for(auto&a:ph)a.fill(0);
    const long B=64; double ir=1/rho;
    for(long xb=0;xb<N;xb+=B)for(long zb=0;zb<=xb;zb+=B)
      for(long x=xb;x<min(N,xb+B);x++){ const u64*px=&Pa[x*W]; double*o=ph[x].data(); const auto&mx=mu[x];
        u64 bits=px[zb>>6]; long wx=x>>6; 
        while(bits){int k=__builtin_ctzll(bits);bits&=bits-1;long z=zb+k; if(p[z].ghost==2)continue;
          int n=popc(px,&Fu[z*W],z>>6,wx);
          const auto&mz=mu[z]; const double*q=ph[z].data(); double real1=p[z].ghost?0:1;
#if DIM==4
          double lk=n==0?amp:0; auto KK=[&](double m){float u=m*sq[n];int i=(int)u;float f=u-i;return lk-m*(H[i]+f*(H[i+1]-H[i]));};
#else
          double lk=.5; auto KK=[&](double m){return Lg[(int)(m+.5)][n];};
#endif
          double k1=KK(1),k2=KK(2),kd=DIM==4?KK(mx[2]):0;
          double kv[4]={k1,mx[1]<1.5?k1:k2,kd,mx[3]<1.5?k1:k2};
          double J[2]={Jb[z],Jp[z]};
          for(int s=0;s<2;s++){const double*qq=q+s*NF;double*oo=o+s*NF;
            for(int f=0;f<4;f++)oo[f]+=kv[f]*(J[s]-real1*ir*(mz[f]-mx[f])*qq[f]);
            for(int f=1;f<4;f++)oo[7+f]+=k1*(J[s]-real1*ir*(mz[f]-1)*qq[7+f]);
            if(lk!=0)for(int f=0;f<4;f++)oo[4+f]+=lk*(J[s]-real1*ir*mz[f]*qq[4+f]);}
        }}
    for(int d=0;d<nd;d++){ double o[2*NF]={0},cs=0;
      for(long i=0;i<N;i++){ if(!p[i].ghost){double r2=p[i].x*p[i].x+p[i].y*p[i].y+p[i].z*p[i].z,tt=p[i].t-Td[d]; if(fabs(tt)<S&&r2<R*R){double we=wn*pow(1-tt*tt/S/S,2)*bn*pow(1-r2/R/R,2)/rho; for(int f=0;f<NF;f++)o[f]+=we*ph[i][f];}}
        else if(p[i].ghost==2&&p[i].t==Td[d])for(int f=0;f<NF;f++)o[NF+f]=ph[i][NF+f];}
      for(int s=0;s<2;s++){printf("%d %g %d",w,Td[d],s);for(int f=0;f<NF-1;f++)printf(" %.5g",o[s*NF+f]);puts("");}}
    fflush(stdout); if(w==0)fprintf(stderr,"N=%ld\n",N);
  }}
