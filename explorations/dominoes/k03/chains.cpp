// Longest chains through random points (Poisson, density 1) in flat spacetime with D space dimensions, speed of light 1.
// height(q) = 1 + largest height among points in q's past light cone.
// Time is cut into slabs of length 1. Inside a slab a point is handled only after every point that could precede it.
// Each unit cell keeps its last K points. "late" counts queries where a forgotten point might have mattered: 0 means exact.
// Build: g++ -O3 -march=native -std=c++17 -DDIM=2 chains.cpp -o chains2     (DIM=3 for three space dimensions)
// flat:  ./chains2 flat L tmax seed           wrap-around box, every place starts at height 0
// cone:  ./chains2 cone taumax nprobe seed    chains from one event, probed at fixed proper times (all boosts alike)
// brute: ./chains2 brute L tmax seed          compares every height with an all-pairs calculation
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
#ifndef DIM
#define DIM 2
#endif
#ifndef KEEP
#define KEEP 32
#endif
#ifndef HIST
#define HIST 32
#endif
const int D=DIM,K=KEEP,B=DIM==2?4:2,CB=16/B,NB=HIST;   // B cells per block side, CB blocks per coarse block side, NB slabs of history
struct Rng{uint64_t s[4];static uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
 Rng(uint64_t z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t x=z;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;s[i]=x^(x>>31);}}
 uint64_t next(){uint64_t r=rotl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rotl(s[3],45);return r;}
 double u(){return ((next()>>11)+0.5)*(1.0/9007199254740992.0);}};
struct P{float x[D],t;int32_t h,pm;};       // x is the offset inside the cell, t the time inside its slab history (see base)
struct Pend{float x[D],t;};
struct Front{
 int n,nb,nc;double L;bool per;std::vector<P> ring;std::vector<int64_t> cnt;std::vector<int32_t> bm,cm;int slab=0;int64_t late=0,steps=0,pts=0;
 std::vector<Pend> pend;std::vector<int32_t> pb,pe;    // points of this slab waiting, by cell
 struct Off{int o[D];double dmin;};std::vector<Off> offs;double (*dummy)()=nullptr;
 bool rec=false;std::vector<float> log;                // for the all-pairs check
 Front(int cells,bool periodic):per(periodic){nc=(cells+B*CB-1)/(B*CB);nb=nc*CB;n=nb*B;L=n;int64_t a=1,b=1,c=1;for(int i=0;i<D;i++){a*=n;b*=nb;c*=nc;}
  ring.resize(a*K);cnt.assign(a,0);bm.assign(b*NB,0);cm.assign(c*NB,0);pb.assign(a,0);pe.assign(a,0);
  int R=NB/B;if(per)R=std::min(R,(nb-1)/2);int w=2*R+1;int64_t tot=1;for(int i=0;i<D;i++)tot*=w;
  for(int64_t k=0;k<tot;k++){Off f;int64_t q=k;double d2=0;for(int i=0;i<D;i++){f.o[i]=q%w-R;q/=w;double g=std::max(0,std::abs(f.o[i])-1)*(double)B;d2+=g*g;}f.dmin=sqrt(d2);if(f.dmin<NB-3)offs.push_back(f);}
  std::sort(offs.begin(),offs.end(),[](const Off&a,const Off&b){int sa=0,sb=0;for(int i=0;i<D;i++){sa+=a.o[i]*a.o[i];sb+=b.o[i]*b.o[i];}return a.dmin!=b.dmin?a.dmin<b.dmin:sa<sb;});}
 inline int wrap(int c,int m,double&sh,double len){sh=0;if(c<0){sh=-len;return c+m;}if(c>=m){sh=len;return c-m;}return c;}
 // cell scan: raise best using points of cell ci (its corner is at cx relative to the query) with time <= t-dist
 inline void scan(int64_t ci,const float*cx,float t,float r,int&best,bool&lf){int64_t c=cnt[ci];const P*q=&ring[ci*K];int64_t lo=c>K?c-K:0;float tm=t-r;
  for(int64_t j=c-1;j>=lo;j--){const P&p=q[j%K];if(p.pm<=best)return;steps++;if(p.h>best&&p.t<=tm){float e=0;for(int i=0;i<D;i++){float z=p.x[i]+cx[i];e+=z*z;}float dt=t-p.t;if(e<=dt*dt)best=p.h;}}
  if(lo>0)lf=true;}
 // x: position, t: time since start of the current slab (so in 0..1)
 int query(const int*cell,const float*fx,float t,bool settle){int best=0;bool lf=false;int cb[D];int64_t cc=0;
  // near cells first
  int c3=1;for(int i=0;i<D;i++)c3*=3;static int order[27];static bool init=false;if(!init){std::vector<int> v(c3);for(int k=0;k<c3;k++)v[k]=k;auto w=[&](int k){int s=0;for(int i=0;i<D;i++){s+=std::abs(k%3-1);k/=3;}return s;};std::sort(v.begin(),v.end(),[&](int a,int b){return w(a)<w(b);});for(int k=0;k<c3;k++)order[k]=v[k];init=true;}
  for(int kk=0;kk<c3;kk++){int k=order[kk],q=k;int64_t ci=0;float cx[D],r2=0;int cs[D];bool ok=true;for(int i=0;i<D;i++){int o=q%3-1;q/=3;int c=cell[i]+o;cx[i]=o-fx[i];float g=o<0?fx[i]:(o>0?1-fx[i]:0);r2+=g*g;if(c<0||c>=n){if(!per){ok=false;break;}c=c<0?c+n:c-n;}cs[i]=c;}
   if(!ok)continue;for(int i=D-1;i>=0;i--)ci=ci*n+cs[i];float r=sqrtf(r2);if(settle&&r<t)drain(ci,cs,t-r);scan(ci,cx,t,r,best,lf);}
  for(int i=D-1;i>=0;i--){cb[i]=cell[i]/B;cc=cc*nc+cb[i]/CB;}
  double T=slab+t;const int32_t*G=&cm[cc*NB];
  for(auto&f:offs){int bin=(int)floor(T-f.dmin);if(bin<0)break;if(G[bin%NB]<=best)break;
   int64_t bi=0;float r2=0;int bb[D];float cx0[D];bool ok=true;
   for(int i=D-1;i>=0;i--){int c=cb[i]+f.o[i];float lo=(float)(c*B-cell[i])-fx[i],hi=lo+B;if(c<0||c>=nb){if(!per){ok=false;break;}c=c<0?c+nb:c-nb;}bb[i]=c;bi=bi*nb+c;cx0[i]=lo;float g=lo>0?lo:(hi<0?-hi:0);r2+=g*g;}
   if(!ok)continue;double r=sqrt((double)r2);if(r>=T)continue;bin=(int)(T-r);if(bin>slab)bin=slab;if(bin<slab-NB+2){lf=true;continue;}
   if(bm[bi*NB+bin%NB]<=best)continue;
   int c[D]={0};while(true){int64_t ci=0;float e2=0,cx[D];for(int i=D-1;i>=0;i--){ci=ci*n+bb[i]*B+c[i];cx[i]=cx0[i]+c[i];float g=cx[i]>0?cx[i]:(cx[i]<-1?-1-cx[i]:0);e2+=g*g;}
     scan(ci,cx,t,sqrtf(e2),best,lf);int i=0;while(i<D&&++c[i]==B){c[i]=0;i++;}if(i==D)break;}}
  if(G[(slab+1)%NB]>best&&slab>=NB-2)lf=true;     // oldest history kept: nothing beyond the window may still beat best
  if(lf)late++;return best;}
 void drain(int64_t ci,const int*cs,float t){while(pb[ci]<pe[ci]&&pend[pb[ci]].t<=t){Pend p=pend[pb[ci]++];int h=query(cs,p.x,p.t,true)+1;
   int64_t c=cnt[ci];P&q=ring[ci*K+c%K];int pm=c?ring[ci*K+(c-1)%K].pm:0;for(int i=0;i<D;i++)q.x[i]=p.x[i];q.t=p.t;q.h=h;q.pm=std::max(pm,h);cnt[ci]++;pts++;
   int64_t bi=0,gi=0;for(int i=D-1;i>=0;i--){bi=bi*nb+cs[i]/B;}int32_t&m=bm[bi*NB+slab%NB];if(h>m){m=h;
     int c3=1;for(int i=0;i<D;i++)c3*=3;for(int k=0;k<c3;k++){int q2=k;gi=0;bool ok=true;int g[D];for(int i=0;i<D;i++){int v=cs[i]/(B*CB)+q2%3-1;q2/=3;if(v<0||v>=nc){if(!per){ok=false;break;}v=(v+nc)%nc;}g[i]=v;}if(!ok)continue;for(int i=D-1;i>=0;i--)gi=gi*nc+g[i];int32_t&w=cm[gi*NB+slab%NB];if(h>w)w=h;}}
   if(rec){for(int i=0;i<D;i++)log.push_back(cs[i]+p.x[i]);log.push_back(slab+p.t);log.push_back(h);}}}
 template<class In> void step(Rng&g,In inside){ // one slab
  pend.clear();int64_t N=cnt.size();int cs[D]={0};static const double e1=exp(-1.0);
  for(int64_t ci=0;ci<N;ci++){pb[ci]=pend.size();if(inside(cs,(float*)nullptr,0.f)){double u=g.u(),p=e1,F=p;int k=0;while(u>F&&k<40){k++;p/=k;F+=p;}size_t b0=pend.size();
     for(int j=0;j<k;j++){Pend q;for(int i=0;i<D;i++)q.x[i]=(float)g.u();q.t=(float)g.u();if(inside(cs,q.x,q.t))pend.push_back(q);}std::sort(pend.begin()+b0,pend.end(),[](const Pend&a,const Pend&b){return a.t<b.t;});}
   pe[ci]=pend.size();int i=0;while(i<D&&++cs[i]==n){cs[i]=0;i++;}}
  // sweep block by block
  int64_t NBk=1;for(int i=0;i<D;i++)NBk*=nb;for(int64_t b=0;b<NBk;b++){int64_t q=b;int bb[D];for(int i=0;i<D;i++){bb[i]=q%nb;q/=nb;}int c[D]={0};
   while(true){int64_t ci=0;for(int i=D-1;i>=0;i--){cs[i]=bb[i]*B+c[i];ci=ci*n+cs[i];}drain(ci,cs,2.f);int i=0;while(i<D&&++c[i]==B){c[i]=0;i++;}if(i==D)break;}}
 }
 void next(){ // shift stored times by one slab
  for(size_t c=0;c<cnt.size();c++){int m=std::min<int64_t>(cnt[c],K);for(int j=0;j<m;j++)ring[c*K+j].t-=1.f;}
  int a=slab%NB,b=(slab+1)%NB;for(size_t i=0;i<bm.size();i+=NB)bm[i+b]=bm[i+a];for(size_t i=0;i<cm.size();i+=NB)cm[i+b]=cm[i+a];slab++;}
};
struct Stat{double n=0,m1=0,m2=0,m3=0,m4=0;void add(double x){n++;m1+=x;m2+=x*x;m3+=x*x*x;m4+=x*x*x*x;}
 void out(){double a=m1/n,v=m2/n-a*a,s=m3/n-3*a*m2/n+2*a*a*a,k=m4/n-4*a*m3/n+6*a*a*m2/n-3*a*a*a*a;printf("%.0f %.6f %.6f %.6f %.6f",n,a,v,s/pow(v,1.5),k/(v*v)-3);}};
int main(int argc,char**argv){std::string mode=argv[1];
 if(mode=="flat"||mode=="brute"){int L0=atoi(argv[2]);double tm=atof(argv[3]);Rng g(atoll(argv[4]));Front F(L0,true);F.rec=mode=="brute";
  std::vector<int> outs;for(double o=2;o<=tm*1.0001;o*=pow(2,0.5))outs.push_back((int)round(o));size_t io=0;
  printf("# %s D=%d L=%g tmax=%g seed=%s K=%d\n# t n mean(h-1.5t) var skew exkurt late\n",mode.c_str(),D,F.L,tm,argv[4],K);
  auto in=[](const int*,const float*,float){return true;};
  while(F.slab<tm){F.step(g,in);F.next();
   if(io<outs.size()&&F.slab==outs[io]){Stat S;int sp=D==2?2:2;int64_t tot=1;int m=F.n/sp;for(int i=0;i<D;i++)tot*=m;
    for(int64_t k=0;k<tot;k++){int c[D];float x[D];int64_t q=k;for(int i=0;i<D;i++){c[i]=(q%m)*sp;x[i]=0.5f;q/=m;}S.add(F.query(c,x,0.f,false)-1.5*F.slab);}
    printf("%d ",F.slab);S.out();printf(" %lld\n",(long long)F.late);fflush(stdout);io++;}}
  int64_t bad=0;if(F.rec){int w=D+2;size_t N=F.log.size()/w;std::vector<int> id(N);for(size_t i=0;i<N;i++)id[i]=i;auto&A=F.log;std::sort(id.begin(),id.end(),[&](int a,int b){return A[a*w+D]<A[b*w+D];});std::vector<int> h(N);
   for(size_t a=0;a<N;a++){float*q=&A[id[a]*w];int b=0;for(size_t e=0;e<a;e++){if(h[e]<=b)continue;float*p=&A[id[e]*w];double r=0;for(int i=0;i<D;i++){double z=fabs(p[i]-q[i]);z=std::min(z,F.L-z);r+=z*z;}double dt=q[D]-p[D];if(r<=dt*dt)b=h[e];}h[a]=b+1;if(h[a]!=(int)q[D+1])bad++;}}
  fprintf(stderr,"points %lld steps/pt %.1f late %lld bad %lld\n",(long long)F.pts,(double)F.steps/F.pts,(long long)F.late,(long long)bad);return 0;}
 if(mode=="cone"){double tau=atof(argv[2]);int np=atoi(argv[3]);Rng g(atoll(argv[4]));double boost=argc>5?atof(argv[5]):0.6;double X=boost*tau,tmax=sqrt(tau*tau+X*X);
  std::vector<double> taus;for(double o=tau;o>=3.9;o/=sqrt(2.0))taus.push_back(o);struct Q{double t,x[D];int k;};std::vector<Q> qs;
  for(size_t k=0;k<taus.size();k++)for(int i=0;i<np;i++){Q q;double r2;do{r2=0;for(int j=0;j<D;j++){q.x[j]=(2*g.u()-1)*boost*taus[k];r2+=q.x[j]*q.x[j];}}while(r2>boost*boost*taus[k]*taus[k]);q.t=sqrt(taus[k]*taus[k]+r2);q.k=k;qs.push_back(q);}
  std::sort(qs.begin(),qs.end(),[](const Q&a,const Q&b){return a.t<b.t;});
  Front F(2*(int)ceil((X+tmax)/2+2),false);double c0=F.L/2;std::vector<Stat> S(taus.size());size_t iq=0;
  while(iq<qs.size()){int s=F.slab;double top=std::min(s+1.0,X+tmax-s)+1.5;auto in=[&](const int*c,const float*x,float t){double r2=0;if(!x){for(int i=0;i<D;i++){double z=c[i]+0.5-c0;r2+=z*z;}return r2<top*top;}
     for(int i=0;i<D;i++){double z=c[i]+(double)x[i]-c0;r2+=z*z;}double T=s+t,lim=std::min(T,X+tmax-T);return lim>0&&r2<=lim*lim;};
   F.step(g,in);while(iq<qs.size()&&qs[iq].t<s+1){int c[D];float x[D];for(int i=0;i<D;i++){double z=qs[iq].x[i]+c0;c[i]=(int)z;x[i]=(float)(z-c[i]);}S[qs[iq].k].add(F.query(c,x,(float)(qs[iq].t-s),false)-1.5*taus[qs[iq].k]);iq++;}F.next();}
  printf("# cone D=%d taumax=%g boost=%g seed=%s K=%d\n# tau n mean(L-1.5tau) var skew exkurt late\n",D,tau,boost,argv[4],K);
  for(size_t k=0;k<taus.size();k++){printf("%.5f ",taus[k]);S[k].out();printf(" %lld\n",(long long)F.late);}
  fprintf(stderr,"points %lld steps/pt %.1f late %lld\n",(long long)F.pts,(double)F.steps/F.pts,(long long)F.late);return 0;}
}
