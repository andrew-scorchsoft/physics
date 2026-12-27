// The bundle of longest chains between two events a proper time T apart, in a Poisson sprinkling of density 1. DIM = space dimensions.
// f = longest chain from the bottom event up to a point (counting it), b = the same down from the top. L = max f.
// A point lies on some longest chain exactly when f+b-1 = L. The two end events are not counted anywhere.
//
// Points far from the axis can't matter: a chain through (t,x) loses about M*(T - tau1 - tau2) steps, tau being proper times.
// We keep only points whose loss is below "cut" (cut=0 keeps the whole diamond). Same seed gives the same points for every cut,
// so the effect of the cut is tested directly (mode "cut"). Method: points handled in time order; every unit cell of space holds
// its points in time order with running maxima, 2-wide blocks hold running maxima by unit time slab. The search is exact.
// The bundle itself then needs no second pass: see fast(). brute mode checks that against the f+b-1 = L definition.
// Coordinates are rounded to a power of two small enough for exact float differences, so f and b use the very same relation.
//
// Build: g++ -O3 -march=native -std=c++17 -DDIM=2 bundle.cpp -o bundle2
// ./bundle2 run T cut seed0 nseeds nblock out    per-seed line to out.seeds, shape sums per block of seeds to out.shape
// ./bundle2 brute T cut seed0 nseeds             all-pairs check of every f and b (and patience sorting too if DIM=1)
// ./bundle1 lis T cut seed0 nseeds              DIM=1 only: L and bundle against two passes of patience sorting, any size
// ./bundle2 cut T cut1 cut2 seed0 nseeds         compares L and the bundle for two cuts on the same points
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
#include <chrono>
#ifndef DIM
#define DIM 2
#endif
#ifndef SLABS
#define SLABS 3
#endif
const int D=DIM;const float SL=SLABS;   // SL time slabs per unit time
const double M=1.42;
struct Rng{uint64_t s;Rng(uint64_t z):s(z){}uint64_t next(){uint64_t x=(s+=0x9e3779b97f4a7c15ULL);x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);}
 double u(){return ((next()>>11)+0.5)*(1.0/9007199254740992.0);}};
static uint64_t mix(uint64_t a,uint64_t b){Rng r(a*0xd1342543de82ef95ULL+b);r.next();return r.next();}
struct P{float x[D],t;int32_t h,pm;};
struct Bundle{
 double T,cut,rmax;int W,n,nb,ns;std::vector<P> p;std::vector<int64_t> st,cur;std::vector<uint32_t> ord;std::vector<int32_t> f,b;std::vector<int32_t> bm,gm,cm;int nk;int64_t nks;int L=0;int64_t steps=0;
 struct Off{int o[D];float dmin;};std::vector<Off> offs;
 Bundle(double T_,double cut_):T(T_),cut(cut_){rmax=T/2;if(cut>0&&cut/M<T)rmax=std::min(rmax,sqrt(T*T-(T-cut/M)*(T-cut/M))/2);
  W=2*(int)ceil((rmax+1)/2);n=2*W;nb=W;ns=(int)(T*SL)+2;int64_t c=1,k=1;for(int i=0;i<D;i++){c*=n;k*=nb;}st.assign(c+1,0);cur.assign(c,0);bm.assign(k*ns,0);gm.assign(ns,0);nk=(nb+3)/4;nks=1;for(int i=0;i<D;i++)nks*=nk;cm.assign(nks*ns,0);
  int R=std::min(nb-1,D==1?100000:D==3?14:40),w=2*R+1;int64_t tot=1;for(int i=0;i<D;i++)tot*=w;
  for(int64_t j=0;j<tot;j++){Off o;int64_t q=j;double d=0;for(int i=0;i<D;i++){o.o[i]=q%w-R;q/=w;double g=2.0*std::max(0,std::abs(o.o[i])-1);d+=g*g;}o.dmin=sqrt(d);if(o.dmin<=2.0*R||R==nb-1)offs.push_back(o);}
  Rlim=R==nb-1?1e30f:2.f*R;
  std::sort(offs.begin(),offs.end(),[](const Off&a,const Off&b){int s=0,t=0;for(int i=0;i<D;i++){s+=a.o[i]*a.o[i];t+=b.o[i]*b.o[i];}return a.dmin!=b.dmin?a.dmin<b.dmin:s<t;});}
 float Rlim;int64_t over=0;
 void sprinkle(uint64_t seed){p.clear();double Q=pow(2.0,23-(int)ceil(log2(T+1)));int64_t C=cur.size();int c[D]={0};
  for(int64_t ci=0;ci<C;ci++){st[ci]=p.size();double r2=0;uint64_t key=seed;for(int i=0;i<D;i++){int z=c[i]-W;double g=z>=0?z:-z-1;r2+=g*g;key=mix(key,(uint64_t)(int64_t)z);}
   if(r2<rmax*rmax){Rng g(key);double t=0;while(true){t-=log(g.u());double x[D];for(int i=0;i<D;i++)x[i]=c[i]-W+floor(g.u()*Q)/Q;if(t>=T)break;
     double tq=floor(t*Q)/Q,r=0;for(int i=0;i<D;i++)r+=x[i]*x[i];double lo=std::min(tq,T-tq);if(r>=lo*lo)continue;
     if(cut>0&&M*(T-sqrt(tq*tq-r)-sqrt((T-tq)*(T-tq)-r))>=cut)continue;P q;for(int i=0;i<D;i++)q.x[i]=x[i];q.t=tq;q.h=q.pm=0;p.push_back(q);}}
   int i=0;while(i<D&&++c[i]==n){c[i]=0;i++;}}
  st[C]=p.size();std::vector<uint64_t> key(p.size());for(size_t i=0;i<p.size();i++)key[i]=((uint64_t)(uint32_t)(p[i].t*Q)<<32)|i;std::sort(key.begin(),key.end());ord.resize(p.size());for(size_t i=0;i<p.size();i++)ord[i]=(uint32_t)key[i];}
 inline void scan(int64_t ci,const float*x,float t,float tm,int&best){for(int64_t j=cur[ci]-1;j>=st[ci];j--){const P&q=p[j];if(q.pm<=best)return;steps++;if(q.h>best&&q.t<=tm){float e=0;for(int i=0;i<D;i++){float z=q.x[i]-x[i];e+=z*z;}float dt=t-q.t;if(dt>0&&e<=dt*dt)best=q.h;}}}
 void pass(){std::fill(bm.begin(),bm.end(),0);std::fill(gm.begin(),gm.end(),0);std::fill(cm.begin(),cm.end(),0);for(size_t i=0;i<cur.size();i++)cur[i]=st[i];int slab=0;const float eps=2e-3f;int nc=1<<D;
  for(uint32_t id:ord){P&q=p[id];float t=q.t;while(slab<(int)(t*SL)){slab++;for(size_t i=slab;i<bm.size();i+=ns)bm[i]=bm[i-1];for(size_t i=slab;i<cm.size();i+=ns)cm[i]=cm[i-1];gm[slab]=gm[slab-1];}
   int cb[D];int64_t ci=0,bi0=0,ki=0;for(int i=D-1;i>=0;i--){int c=(int)floorf(q.x[i])+W;ci=ci*n+c;cb[i]=c>>1;bi0=bi0*nb+cb[i];ki=ki*nk+(cb[i]>>2);}const int32_t*G=&cm[ki*ns];
   int best=0;scan(ci,q.x,t,t,best);bool fin=false;
   for(auto&o:offs){float tl=t-o.dmin+eps;if(tl<0){fin=true;break;}int z=std::min((int)(tl*SL),slab);if(gm[z]<=best||(o.dmin<=8&&G[z]<=best&&(t<8||gm[std::min((int)((t-8+eps)*SL),slab)]<=best))){fin=true;break;}
    int64_t bi=0;float r2=0;int bb[D];bool ok=true;for(int i=D-1;i>=0;i--){int c=cb[i]+o.o[i];if(c<0||c>=nb){ok=false;break;}bb[i]=c;bi=bi*nb+c;float lo=2*c-W-q.x[i],g=lo>0?lo:(lo<-2?-2-lo:0);r2+=g*g;}
    if(!ok)continue;float tb=t-sqrtf(r2)+eps;if(tb<0||bm[bi*ns+std::min((int)(tb*SL),slab)]<=best)continue;
    for(int k=0;k<nc;k++){int64_t cc=0;float e=0;for(int i=D-1;i>=0;i--){int c=2*bb[i]+((k>>i)&1);cc=cc*n+c;float lo=c-W-q.x[i],g=lo>0?lo:(lo<-1?-1-lo:0);e+=g*g;}
     scan(cc,q.x,t,t-sqrtf(e)+eps,best);}}
   if(!fin&&Rlim<1e29f&&t-Rlim>=0&&gm[std::min((int)((t-Rlim+2+eps)*SL),slab)]>best)over++;    // search window too small: must stay 0
   int h=best+1;q.h=h;int64_t j=cur[ci]++;q.pm=j>st[ci]?std::max(p[j-1].pm,h):h;int32_t&m=bm[bi0*ns+slab];if(h>m){m=h;int c3=1;for(int i=0;i<D;i++)c3*=3;for(int k=0;k<c3;k++){int q2=k;int64_t g=0;bool ok=true;int e[D];for(int i=0;i<D;i++){e[i]=(cb[i]>>2)+q2%3-1;q2/=3;if(e[i]<0||e[i]>=nk)ok=false;}if(!ok)continue;for(int i=D-1;i>=0;i--)g=g*nk+e[i];int32_t&w=cm[g*ns+slab];if(h>w)w=h;}}if(h>gm[slab])gm[slab]=h;}}
 void solve(uint64_t seed){sprinkle(seed);size_t N=p.size();f.resize(N);b.resize(N);pass();L=0;for(size_t i=0;i<N;i++){f[i]=p[i].h;L=std::max(L,f[i]);}
  flip();pass();for(size_t c=0;c<cur.size();c++)for(int64_t i=st[c];i<st[c+1];i++)b[st[c]+st[c+1]-1-i]=p[i].h;flip();}
 // bundle only, no second pass: from the top layer down, a point of height k is in when it precedes a bundle point of height k+1
 std::vector<uint8_t> in;std::vector<uint32_t> lst;std::vector<int64_t> ls;
 void fast(uint64_t seed){sprinkle(seed);size_t N=p.size();pass();L=0;for(auto&q:p)L=std::max(L,q.h);ls.assign(L+2,0);for(auto&q:p)ls[q.h]++;for(int k=1;k<=L+1;k++)ls[k]+=ls[k-1];lst.resize(N);for(size_t i=N;i-->0;)lst[--ls[p[ord[i]].h]]=ord[i];ls[L+1]=N;
  in.assign(N,0);std::vector<uint32_t> up,dn;for(int64_t i=ls[L];i<ls[L+1];i++){in[lst[i]]=1;up.push_back(lst[i]);}
  for(int k=L-1;k>=1;k--){dn.clear();for(int64_t j=ls[k];j<ls[k+1];j++){const P&a=p[lst[j]];for(uint32_t c:up){float e=0,dt=p[c].t-a.t;for(int i=0;i<D;i++){float z=a.x[i]-p[c].x[i];e+=z*z;}if(dt>0&&e<=dt*dt){in[lst[j]]=1;dn.push_back(lst[j]);break;}}}up.swap(dn);}}
 void flip(){for(size_t c=0;c<cur.size();c++){std::reverse(p.begin()+st[c],p.begin()+st[c+1]);for(int64_t i=st[c];i<st[c+1];i++)p[i].t=(float)(T-p[i].t);}
  // new global order: reversed, with every index mirrored inside its cell
  std::vector<uint32_t> mir(p.size());for(size_t c=0;c<cur.size();c++)for(int64_t i=st[c];i<st[c+1];i++)mir[i]=st[c]+st[c+1]-1-i;std::reverse(ord.begin(),ord.end());for(auto&i:ord)i=mir[i];}
 double r2(size_t i)const{double r=0;for(int k=0;k<D;k++)r+=(double)p[i].x[k]*p[i].x[k];return r;}
};
const int NS=16,NJ=26;   // shape bins: NS equal bins of min(s,1-s), and NJ bins of the step number from the nearer end, a factor sqrt2 apart
struct Shape{double w[NS]={},m2[NS]={},in[NS]={},r1[NS]={},tw[NS]={},tr[NS]={},tr2[NS]={},jw[NJ]={},jm[NJ]={},jin[NJ]={},jt[NJ]={};int n=0;};
int main(int argc,char**argv){std::string mode=argv[1];double T=atof(argv[2]),cut=atof(argv[3]);
 if(mode=="brute"){uint64_t s0=atoll(argv[4]);int ns=atoi(argv[5]);Bundle B(T,cut);long long bad=0,tot=0,badl=0,badb=0;for(int s=0;s<ns;s++){B.solve(s0+s);size_t N=B.p.size();tot+=N;auto&o=B.ord;auto&p=B.p;
   auto rel=[&](uint32_t a,uint32_t c){double e=0,dt=(double)p[c].t-p[a].t;for(int i=0;i<D;i++){double z=(double)p[a].x[i]-p[c].x[i];e+=z*z;}return dt>0&&e<=dt*dt;};std::vector<int> f(N),b(N);
   for(size_t i=0;i<N;i++){int m=0;for(size_t j=0;j<i;j++)if(f[o[j]]>m&&rel(o[j],o[i]))m=f[o[j]];f[o[i]]=m+1;if(m+1!=B.f[o[i]])bad++;}
   for(size_t i=N;i-->0;){int m=0;for(size_t j=i+1;j<N;j++)if(b[o[j]]>m&&rel(o[i],o[j]))m=b[o[j]];b[o[i]]=m+1;if(m+1!=B.b[o[i]])bad++;}
   std::vector<uint8_t> full(N);int LL=B.L;for(size_t i=0;i<N;i++)full[i]=B.f[i]+B.b[i]-1==B.L;B.fast(s0+s);if(B.L!=LL)badb++;for(size_t i=0;i<N;i++)if(full[i]!=B.in[i])badb++;
   if(D==1){std::vector<std::pair<double,double>> v(N);for(size_t i=0;i<N;i++)v[i]={(double)p[i].t+p[i].x[0],(double)p[i].t-p[i].x[0]};std::sort(v.begin(),v.end());std::vector<double> tl;for(auto&q:v){auto it=std::upper_bound(tl.begin(),tl.end(),q.second);if(it==tl.end())tl.push_back(q.second);else *it=q.second;}if((int)tl.size()!=B.L)badl++;}}
  printf("brute DIM=%d T=%g cut=%g seeds=%d points=%lld wrong f or b: %lld wrong L (patience): %lld wrong bundle (fast way): %lld window misses: %lld\n",D,T,cut,ns,tot,bad,badl,badb,(long long)B.over);return 0;}
 if(mode=="lis"&&D==1){ // large sizes in 1+1: the same bundle from two passes of patience sorting, which shares no search code with fast()
  uint64_t s0=atoll(argv[4]);int ns=atoi(argv[5]);Bundle B(T,cut);long long badl=0,badb=0;for(int s=0;s<ns;s++){B.fast(s0+s);size_t N=B.p.size();struct Q{float u,v;uint32_t i;};std::vector<Q> v(N);for(size_t i=0;i<N;i++)v[i]={B.p[i].t+B.p[i].x[0],B.p[i].t-B.p[i].x[0],(uint32_t)i};
   std::sort(v.begin(),v.end(),[](const Q&a,const Q&b){return a.u!=b.u?a.u<b.u:a.v<b.v;});std::vector<int> f(N),b(N);std::vector<float> tl;for(auto&q:v){auto it=std::upper_bound(tl.begin(),tl.end(),q.v);f[q.i]=it-tl.begin()+1;if(it==tl.end())tl.push_back(q.v);else *it=q.v;}
   int L=tl.size();tl.clear();for(size_t k=N;k-->0;){auto&q=v[k];auto it=std::upper_bound(tl.begin(),tl.end(),-q.v);b[q.i]=it-tl.begin()+1;if(it==tl.end())tl.push_back(-q.v);else *it=-q.v;}
   if(L!=B.L)badl++;for(size_t i=0;i<N;i++)if((f[i]+b[i]-1==L)!=(B.in[i]!=0))badb++;}
  printf("patience sorting DIM=1 T=%g cut=%g seeds=%d points %zu each: wrong L %lld, bundle membership differs for %lld points\n",T,cut,ns,B.p.size(),badl,badb);return 0;}
 if(mode=="cut"){double c2=atof(argv[4]);uint64_t s0=atoll(argv[5]);int ns=atoi(argv[6]);Bundle A(T,cut),B(T,c2);int dl=0,db=0;double ra=0,rb=0,mx=0;for(int s=0;s<ns;s++){A.fast(s0+s);B.fast(s0+s);long long na=0,nbb=0;double sa=0,sb=0;
   for(size_t i=0;i<A.p.size();i++)if(A.in[i]){na++;sa+=A.r2(i);double t=A.p[i].t,r=A.r2(i);mx=std::max(mx,M*(T-sqrt(t*t-r)-sqrt((T-t)*(T-t)-r)));}for(size_t i=0;i<B.p.size();i++)if(B.in[i]){nbb++;sb+=B.r2(i);}
   if(A.L!=B.L)dl++;if(na!=nbb||fabs(sa-sb)>1e-6*(1+sb))db++;ra+=sa/na;rb+=sb/nbb;}
  printf("cut DIM=%d T=%g cuts %g %g points %zu %zu seeds=%d L differs: %d bundle differs: %d mean r2 %.4f %.4f largest loss in bundle %.2f\n",D,T,cut,c2,A.p.size(),B.p.size(),ns,dl,db,ra/ns,rb/ns,mx);return 0;}
 uint64_t s0=atoll(argv[4]);int ns=atoi(argv[5]),nbk=atoi(argv[6]);std::string out=argv[7];FILE*fs=fopen((out+".seeds").c_str(),"a"),*fh=fopen((out+".shape").c_str(),"a");Bundle B(T,cut);auto t0=std::chrono::steady_clock::now();Shape S;int per=std::max(1,ns/nbk);
 fprintf(fs,"# DIM=%d T=%g cut=%g. Columns: T seed L nbundle rbar_all rbar_mid | per layer, all then middle third: r2 inner2 | r2 of middle layer | largest loss in bundle (compare with cut)\n",D,T,cut);
 std::vector<double> c,m;std::vector<double> xs;
 for(int s=0;s<ns;s++){B.fast(s0+s);int L=B.L;double ra=0,rm=0,na=0,nm=0,ml=0;c.assign(L+1,0);m.assign(L+1,0);xs.assign((L+1)*D,0);std::vector<double> tk(L+1,0);
  for(size_t i=0;i<B.p.size();i++)if(B.in[i]){int k=B.p[i].h;double r2=B.r2(i),r=sqrt(r2),t=B.p[i].t;ra+=r;na++;ml=std::max(ml,M*(T-sqrt(t*t-r2)-sqrt((T-t)*(T-t)-r2)));if(t>=T/3&&t<=2*T/3){rm+=r;nm++;}c[k]++;m[k]+=r2;tk[k]+=std::min(t,T-t);for(int a=0;a<D;a++)xs[k*D+a]+=B.p[i].x[a];
    int z=std::min(NS-1,(int)(std::min(t,T-t)/T*2*NS));S.tw[z]++;S.tr[z]+=r;S.tr2[z]+=r2;}
  double A2=0,I2=0,Am=0,Im=0,w=0,mid=0;for(int k=1;k<=L;k++){double r2=m[k]/c[k],cc=0;for(int a=0;a<D;a++){double q=xs[k*D+a]/c[k];cc+=q*q;}double in=r2-cc,sn=(k-0.5)/L;A2+=r2;I2+=in;if(sn>=1./3&&sn<=2./3){Am+=r2;Im+=in;w++;}if(k==(L+1)/2)mid=r2;
    double sf=std::min(sn,1-sn);int z=std::min(NS-1,(int)(sf*2*NS));S.w[z]++;S.m2[z]+=r2;S.in[z]+=in;int j=std::min(k,L+1-k),jb=std::min(NJ-1,(int)floor(2*log2((double)j)+1e-9));S.jw[jb]++;S.jm[jb]+=r2;S.jin[jb]+=in;S.jt[jb]+=tk[k]/c[k];}
  fprintf(fs,"%g %llu %d %.0f %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.2f\n",T,(unsigned long long)(s0+s),L,na,ra/na,nm?rm/nm:0,A2/L,I2/L,w?Am/w:0,w?Im/w:0,mid,ml);S.n++;
  if(S.n==per||s==ns-1){fprintf(fh,"%g %d",T,S.n);for(int z=0;z<NS;z++)fprintf(fh," %.6g %.6g %.6g %.6g %.6g %.6g",S.w[z],S.m2[z],S.in[z],S.tw[z],S.tr[z],S.tr2[z]);for(int z=0;z<NJ;z++)fprintf(fh," %.6g %.6g %.6g %.6g",S.jw[z],S.jm[z],S.jin[z],S.jt[z]);fprintf(fh,"\n");fflush(fh);fflush(fs);S=Shape();}}
 double sec=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();fprintf(stderr,"DIM=%d T=%g cut=%g seeds=%d points~%zu sec/seed %.4f window misses %lld\n",D,T,cut,ns,B.p.size(),sec/ns,(long long)B.over);}
