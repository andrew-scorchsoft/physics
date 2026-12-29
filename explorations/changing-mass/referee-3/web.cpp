// Sprinkled webs, blurred (or single-point) source and detector, one switch in time (or drift). Units M=1.
// Whole union of causal intervals, no box, no tube. Bitsets over time-ordered points.
// usage: web rho T ts webs seed mode[blur|point] full[0|1] drift[0|1]
// Prints per web: frozen, sender, kb only, ka only, mean-label one-shot, average-mass one-shot, [step, old-mass, new-mass]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <random>
#include <algorithm>
#include <numeric>
#include <cstdint>
#include <cstring>
#include <immintrin.h>
using namespace std; typedef uint64_t u64;
double rho; const double PI=M_PI; double KA=0,KB=0; // KAPPA1, KAPPA2 (environment): link term times (1-kappa) for labels 1 and 2
double kern(double n,double mu){ double A=sqrt(rho)/(2*PI*sqrt(6.)); if(n<.5) return A*(1-(mu==1?KA:mu==2?KB:0))-mu/(8*PI); double t=pow(24*n/(PI*rho),.25),m=sqrt(mu); return -m*j1(m*t)/(4*PI*t);}
struct Tab{ vector<float> v; Tab(){} Tab(double mu,long nmax){v.resize(nmax+2); for(long i=0;i<nmax+2;i++)v[i]=kern(i,mu);} float operator()(long n)const{return v[n];}};
int N,W; vector<float> t,x,y,z;
struct Bits{ u64*p; size_t n; Bits(size_t n):n(n){p=(u64*)aligned_alloc(64,((n*8+63)/64)*64); memset(p,0,n*8);} ~Bits(){free(p);} };
inline bool prec(int i,int j){ float dt=t[j]-t[i],dx=x[j]-x[i],dy=y[j]-y[i],dz=z[j]-z[i]; return dt>0&&dt*dt>dx*dx+dy*dy+dz*dz; }
// bits of points causally related to i, for indices in [lo,hi)
void row(int i,int lo,int hi,u64*out){ int a=lo&~63; __m512 T=_mm512_set1_ps(t[i]),X=_mm512_set1_ps(x[i]),Y=_mm512_set1_ps(y[i]),Z=_mm512_set1_ps(z[i]);
  uint16_t*o=(uint16_t*)out; for(int j=a;j<hi;j+=16){ __m512 dt=_mm512_sub_ps(_mm512_loadu_ps(&t[j]),T),dx=_mm512_sub_ps(_mm512_loadu_ps(&x[j]),X),dy=_mm512_sub_ps(_mm512_loadu_ps(&y[j]),Y),dz=_mm512_sub_ps(_mm512_loadu_ps(&z[j]),Z);
    __m512 s=_mm512_mul_ps(dt,dt); s=_mm512_fnmadd_ps(dx,dx,s); s=_mm512_fnmadd_ps(dy,dy,s); s=_mm512_fnmadd_ps(dz,dz,s);
    o[j>>4]=_mm512_cmp_ps_mask(s,_mm512_setzero_ps(),_CMP_GT_OQ);} 
  for(int j=hi;j<((hi+15)&~15);j++) out[j>>6]&=~(1ull<<(j&63));
  for(int j=a;j<lo;j++) out[j>>6]&=~(1ull<<(j&63)); }
inline long pop(const u64*a,const u64*b,int w0,int w1){ __m512i s=_mm512_setzero_si512(); int w=w0; for(;w+8<=w1;w+=8) s=_mm512_add_epi64(s,_mm512_popcnt_epi64(_mm512_and_si512(_mm512_loadu_si512(a+w),_mm512_loadu_si512(b+w)))); long r=_mm512_reduce_add_epi64(s); for(;w<w1;w++) r+=__builtin_popcountll(a[w]&b[w]); return r; }
int main(int c,char**v){ rho=atof(v[1]); if(getenv("KAPPA1")){KA=atof(getenv("KAPPA1"));KB=atof(getenv("KAPPA2"));} double T=atof(v[2]),ts=atof(v[3]); int webs=atoi(v[4]); unsigned seed=atoi(v[5]); bool point=!strcmp(v[6],"point"); int full=atoi(v[7]); int dr=c>8?atoi(v[8]):0;
  double a=1,b=2,D=b-a; double R=point?0:2,s=point?0:1; 
  double A0=sqrt(rho)/(2*PI*sqrt(6.));
  long nmax=(long)(1.3*rho*PI*pow(T+2*s,4)/24)+3000; Tab ka(a,nmax),kb(b,nmax),km((a+b)/2,nmax);
  double ws=1; if(!point){ // normalise blur: int (1-t^2)^2 dt=16/15; int 4pi r^2(1-r^2/R^2)^2 = 4pi R^3*8/105
    ws=1/((16./15)*4*PI*R*R*R*8/105); }
  for(int web=0;web<webs;web++){ mt19937_64 g(seed*1000003ull+web); uniform_real_distribution<double> U(0,1);
    // envelope r <= min(t+s+R, T+s-t+R), t in (-s,T+s): sample by slices with rejection
    double rm=(T+2*s)/2+R; double L=T+2*s; vector<array<float,4>> P;
    { double vol=2*PI/3*(pow(rm,4)-pow(R,4))*1.0; // int 4pi/3 r^3 dt both halves: 2*(pi/3)(rm^4-R^4)
      poisson_distribution<long> po(rho*vol); long n=po(g); P.reserve(n+2);
      for(long i=0;i<n;i++){ double u=U(g); double h=pow(u*(pow(rm,4)-pow(R,4))+pow(R,4),.25); // slice radius h
        double tt=h-R-s; if(U(g)<.5) tt=T-tt; double r=h*cbrt(U(g)); double cz=2*U(g)-1,ph=2*PI*U(g),sz=sqrt(1-cz*cz); P.push_back({(float)tt,(float)(r*sz*cos(ph)),(float)(r*sz*sin(ph)),(float)(r*cz)}); } }
    if(point){ P.push_back({0,0,0,0}); P.push_back({(float)T,0,0,0}); }
    sort(P.begin(),P.end()); auto wgt=[&](const array<float,4>&p,double t0)->double{ double r2=p[1]*p[1]+p[2]*p[2]+p[3]*p[3],dt=p[0]-t0; if(point) return (r2==0&&dt==0)?rho:0; if(fabs(dt)>=s||r2>=R*R) return 0; double q=1-dt*dt/(s*s),e=1-r2/(R*R); return ws*q*q*e*e; };
    vector<array<float,4>> S,Rr; for(auto&p:P){ if(wgt(p,0)>0)S.push_back(p); if(wgt(p,T)>0)Rr.push_back(p);} 
    auto pr=[](const array<float,4>&p,const array<float,4>&q){ float dt=q[0]-p[0],A=q[1]-p[1],B=q[2]-p[2],C=q[3]-p[3]; return dt>0&&dt*dt>A*A+B*B+C*C;};
    vector<array<float,4>> Q; for(auto&p:P){ bool o1=wgt(p,0)>0,o2=wgt(p,T)>0; if(!o1) for(auto&q:S) if(pr(q,p)){o1=1;break;} if(!o1)continue; if(!o2) for(auto&q:Rr) if(pr(p,q)){o2=1;break;} if(o2)Q.push_back(p);} P.swap(Q);
    N=P.size(); W=((N+511)/512)*8; int NP=W*64; t.assign(NP,-1e9);x.assign(NP,0);y=x;z=x; for(int i=0;i<N;i++){t[i]=P[i][0];x[i]=P[i][1];y[i]=P[i][2];z[i]=P[i][3];}
    vector<int> si,ri; vector<double> sw,rw; for(int i=0;i<N;i++){ double w=wgt(P[i],0)/rho; if(w>0){si.push_back(i);sw.push_back(w);} w=wgt(P[i],T)/rho; if(w>0){ri.push_back(i);rw.push_back(w);} }
    int ns=si.size(),nr=ri.size(); int nb=lower_bound(t.begin(),t.begin()+N,(float)ts)-t.begin(); // points before the switch
    Bits CS((size_t)ns*W),CR((size_t)nr*W); for(int k=0;k<ns;k++) row(si[k],si[k]+1,N,CS.p+(size_t)k*W); for(int k=0;k<nr;k++) row(ri[k],0,ri[k],CR.p+(size_t)k*W);
    auto has=[&](u64*q,int i){return (q[i>>6]>>(i&63))&1;};
    double Ffro=0,Fsen=0,Fb=0,Fa=0,Fml=0,Fav=0,Fstep=0,Fold=0,Fnew=0;
    vector<double> Trow; double driftF=0;
    { Bits BB(W); row(0,0,0,BB.p); u64*pre=BB.p; memset(pre,0,W*8); for(int i=0;i<nb;i++) pre[i>>6]|=1ull<<(i&63);
      for(int k=0;k<ns;k++)for(int l=0;l<nr;l++){ int i=si[k],j=ri[l]; if(!has(CS.p+(size_t)k*W,j))continue; u64*p=CS.p+(size_t)k*W,*q=CR.p+(size_t)l*W; long n1=0,n=pop(p,q,i>>6,(j>>6)+1); { u64 tot=0; for(int w=i>>6;w<=((nb-1)>>6);w++) tot+=__builtin_popcountll(p[w]&q[w]&pre[w]); n1=tot; }
        double w=sw[k]*rw[l]; Fa+=w*ka(n);Fb+=w*kb(n);Fav+=w*km(n); double fr=n?double(n1)/n:.5; double mb=fr*sqrt(a)+(1-fr)*sqrt(b); Fml+=w*kern(n,mb*mb);} }
    if(!dr){ // one insertion, either side; points handled in blocks of 16 to keep memory traffic down
      const int BL=16; Bits B((size_t)BL*W); double Sfro=0,Ssen=0; vector<double> pa(N,0),cb(N,0);
      auto block=[&](int i0,int i1,const u64*col,int w0,int w1,long*cnt){ __m512i sm[BL]; int nb_=i1-i0; for(int q=0;q<BL;q++)sm[q]=_mm512_setzero_si512(); w0&=~7;
        for(int w=w0;w<w1;w+=8){ __m512i C=_mm512_loadu_si512(col+w); if(!_mm512_test_epi64_mask(C,C))continue; 
          #pragma GCC unroll 16
          for(int q=0;q<BL;q++) sm[q]=_mm512_add_epi64(sm[q],_mm512_popcnt_epi64(_mm512_and_si512(C,_mm512_load_si512(B.p+(size_t)q*W+w)))); }
        for(int q=0;q<nb_;q++)cnt[q]=_mm512_reduce_add_epi64(sm[q]); };
      long cnt[BL];
      for(int i0=0;i0<N;i0+=BL){ int i1=min(N,i0+BL); memset(B.p,0,(size_t)BL*W*8); for(int i=i0;i<i1;i++) row(i,0,i,B.p+(size_t)(i-i0)*W);
        for(int k=0;k<ns;k++) if(si[k]<i1-1){ u64*col=CS.p+(size_t)k*W; bool any=0; for(int i=i0;i<i1;i++)any|=has(col,i); if(!any)continue; block(i0,i1,col,si[k]>>6,min(W,(i1>>6)+1),cnt); for(int i=i0;i<i1;i++) if(has(col,i)) pa[i]+=sw[k]*ka(cnt[i-i0]); }
        memset(B.p,0,(size_t)BL*W*8); for(int i=i0;i<i1;i++) row(i,i+1,N,B.p+(size_t)(i-i0)*W);
        for(int l=0;l<nr;l++) if(ri[l]>i0){ u64*col=CR.p+(size_t)l*W; bool any=0; for(int i=i0;i<i1;i++)any|=has(col,i); if(!any)continue; block(i0,i1,col,i0>>6,(ri[l]>>6)+1,cnt); for(int i=i0;i<i1;i++) if(has(col,i)) cb[i]+=rw[l]*kb(cnt[i-i0]); } }
      for(int i=0;i<N;i++) (i<nb?Sfro:Ssen)+=pa[i]*cb[i];
      // sender's label: ref = a. K = ka - (D/rho) sum_{z after} kb(z,x) ka(y,z)
      Ffro=Fb+D/rho*Sfro; Fsen=Fa-D/rho*Ssen; }
    if(full||dr){ // full solves: need past bitsets of every point
      auto mu=[&](int i){return dr? a+(b-a)*min(1.,max(0.,t[i]/T)) : (i<nb?a:b);};
      Bits PB((size_t)N*W); 
      for(int i=0;i<N;i++) row(i,0,i,PB.p+(size_t)i*W);
      // future bitset columns restricted on the fly: count(z',z)=pop(past(z) & future(z')). future(z') = built per z'
      vector<double> src(N,0); for(int k=0;k<ns;k++)src[si[k]]=sw[k];
      vector<double> ps(N,0); // step by step: links
      { vector<u64> rem(W); for(int i=0;i<N;i++){ u64*p=PB.p+(size_t)i*W; int w1=(i>>6)+1; memcpy(rem.data(),p,w1*8); double h=0; for(int w=w1-1;w>=0;w--) while(rem[w]){ int j=(w<<6)+63-__builtin_clzll(rem[w]); rem[w]&=~(1ull<<(j&63)); h+=src[j]-mu(j)*ps[j]/rho; u64*q=PB.p+(size_t)j*W; int e=(j>>6)+1; int u=0; for(;u+8<=e;u+=8)_mm512_storeu_si512(&rem[u],_mm512_andnot_si512(_mm512_loadu_si512(q+u),_mm512_loadu_si512(&rem[u]))); for(;u<e;u++)rem[u]&=~q[u]; } ps[i]=A0*h; } }
      for(int l=0;l<nr;l++)Fstep+=rw[l]*ps[ri[l]];
      // push-forward solves with interval counts: rules old (ref a), new (ref b), and frozen (needs ref=mu(x): accumulate per target)
      // old: only z after switch are inserted; new: only z before.
      vector<double> po(N,0),pn(N,0),pf(N,0); Bits F(W); vector<float> tk;
      vector<char> isr(N,0); for(int l=0;l<nr;l++)isr[ri[l]]=1; vector<double> mm(N); for(int i=0;i<N;i++)mm[i]=mu(i);
      for(int i=0;i<N;i++){ // po[i],pn[i],pf[i] complete here
        double q0=src[i]-(mm[i]-a)*po[i]/rho, q1=src[i]-(mm[i]-b)*pn[i]/rho; double f0=src[i]-mm[i]*pf[i]/rho,f1=pf[i]/rho; // frozen source: src-(mu_i-mu_x)pf_i = f0+mu_x*f1
        if(!dr && full==1) break; // full=1: step rule only; full=3: old/new-mass rivals too; full=2: also the generic frozen solve
        if(!dr && full==3 && q0==0&&q1==0) continue; if(q0==0&&q1==0&&f0==0&&f1==0)continue;
        memset(F.p,0,W*8); row(i,i+1,N,F.p); 
        for(int w=i>>6;w<W;w++){ u64 m=F.p[w]; while(m){ int j=(w<<6)+__builtin_ctzll(m); m&=m-1; if(full==3&&i<nb&&j>=nb&&src[i]==0&&!isr[j]) continue; long n=pop(F.p,PB.p+(size_t)j*W,i>>6,(j>>6)+1); po[j]+=ka(n)*q0; pn[j]+=kb(n)*q1; if(dr) pf[j]+=kern(n,mm[j])*(f0+mm[j]*f1); else if(full>1) pf[j]+=(j<nb?ka(n):kb(n))*(f0+mm[j]*f1);} } }
      for(int l=0;l<nr;l++){Fold+=rw[l]*po[ri[l]];Fnew+=rw[l]*pn[ri[l]];driftF+=rw[l]*pf[ri[l]];}
    }
    printf("%d %d %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e %.6e\n",web,N,Ffro,Fsen,Fb,Fa,Fml,Fav,Fstep,Fold,Fnew,driftF); fflush(stdout);
  } }
