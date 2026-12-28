// Second referee's own program (written before seeing the builder's scripts or table).
// 2D sprinkling, unit-square light-cone coordinates U,V; u = Lu U, v = Lv V.
//   chain : plain chain sum on all points
//   X     : one fair colouring; residual chains on B, shuffle-averaged reference built from A
//   M     : rebuilt rule, working from the ORDER MATRIX and labels only (ranks recovered by
//           orienting the incomparability graph with bitsets)
//   Mraw  : same as M without the "make it monotone" step
// s-average: 16-node generalised Gauss-Laguerre, or exact coefficient recursion for small n.
// usage: ref2 case tau rho nweb seed doX doM
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <numeric>
#include <cstdint>
#include <cstring>
using namespace std;
typedef vector<double> vd; typedef vector<int> vi;
const int NG=16;
static char CASE; static double TAU,RHO,Lu,Lv,X0;
double mu(double U,double V){
  double u=Lu*U,v=Lv*V,t=(u+v)/M_SQRT2,x=(v-u)/M_SQRT2;
  switch(CASE){
    case 'A': case 'B': case 'C': case 'P': return x<X0?0.25:1.0;
    case 'D': return 0.625+0.375*tanh((x-5)/20.);
    case 'E': return 0.625*(1+0.6*sin(2*M_PI*t/40.));
    case 'F': return 1.0;
    case 'H': return 0.625; // true wave of the rough background in the fine limit
    case 'G': return u<Lu/2?0.25:1.0;
  } return 0;}
void setup(){ double L=TAU/M_SQRT2,lam=1; X0=0;
  if(CASE=='B')X0=0.15*TAU;
  if(CASE=='P')X0=0.3; // the builder's own wall position, added after reading its table
  if(CASE=='C'){lam=2;X0=0.25*TAU;}
  Lu=L/lam;Lv=L*lam;}
// ---------- Gauss nodes for density s^n e^-s/n!
void tridiag(vd&d,vd e,vd&w){ // implicit QL, first components
  int n=d.size(); vd z(n,0.); z[0]=1; e.push_back(0);
  for(int l=0;l<n;l++){int it=0,m;do{for(m=l;m<n-1;m++){double dd=fabs(d[m])+fabs(d[m+1]);if(fabs(e[m])<1e-16*dd)break;}
    if(m!=l){if(it++>200)abort();double g=(d[l+1]-d[l])/(2*e[l]),r=hypot(g,1.);g=d[m]-d[l]+e[l]/(g+copysign(r,g));
      double s=1,c=1,p=0;int i;for(i=m-1;i>=l;i--){double f=s*e[i],b=c*e[i];e[i+1]=r=hypot(f,g);if(r==0){d[i+1]-=p;e[m]=0;break;}
        s=f/r;c=g/r;g=d[i+1]-p;r=(d[i]-g)*s+2*c*b;d[i+1]=g+(p=s*r);g=c*r-b;f=z[i+1];z[i+1]=s*z[i]+c*f;z[i]=c*z[i]-s*f;}
      if(r==0&&i>=l)continue;d[l]-=p;e[l]=g;e[m]=0;}}while(m!=l);}
  w.resize(n);for(int i=0;i<n;i++)w[i]=z[i]*z[i];}
struct GN{bool ok=false;double s[NG],w[NG];}; vector<GN> gn;
const GN& nodes(int n){ if((int)gn.size()<=n)gn.resize(n+1); GN&g=gn[n]; if(!g.ok){vd d(NG),e(NG-1),w;
  for(int k=0;k<NG;k++)d[k]=2*k+1+n; for(int k=1;k<NG;k++)e[k-1]=sqrt((double)k*(k+n)); tridiag(d,e,w);
  for(int k=0;k<NG;k++){g.s[k]=d[k];g.w[k]=w[k];} g.ok=true;} return g;}
// mean over pairings of the chain sum: weights W(i,j) i,j<n ; rb = density of the points summed over
template<class F> double shuffle(int n,double rb,F W){
  if(n==0)return 0.5;
  if(n<=20){ // exact polynomial recursion
    const int K=n+1; static vector<long double> f; f.assign((n+1)*K,0.L); for(int j=0;j<=n;j++)f[j*K]=1;
    static vector<long double> diag; diag.resize(K); vector<long double> nd(K);
    for(int i=0;i<n;i++){ for(int k=0;k<K;k++)diag[k]=f[k];
      for(int j=0;j<n;j++){ long double w=-W(i,j)/(2*rb); 
        for(int k=0;k<K;k++)nd[k]=f[(j+1)*K+k];
        for(int k=0;k<K;k++){long double val=f[j*K+k]+nd[k]-diag[k]+(k?w*diag[k-1]:0.L); f[(j+1)*K+k]=val;}
        diag=nd; } }
    long double s=0,c=1; for(int k=0;k<K;k++){ if(k)c/=(n-k+1); s+=c*f[n*K+k]; } return 0.5*(double)s; }
  const GN&g=nodes(n); double c[NG]; for(int a=0;a<NG;a++)c[a]=1/(2*rb*g.s[a]);
  static vd f; f.assign((size_t)(n+1)*NG,1.); 
  for(int i=0;i<n;i++){ double dg[NG],lf[NG]; for(int a=0;a<NG;a++)dg[a]=lf[a]=1.; 
    double*p=f.data()+NG;
    for(int j=0;j<n;j++,p+=NG){ double w=W(i,j);
      #pragma GCC ivdep
      for(int a=0;a<NG;a++){double up=p[a];double nw=lf[a]+up-dg[a]-w*c[a]*dg[a]; p[a]=nw; lf[a]=nw; dg[a]=up;} } }
  double s=0; for(int a=0;a<NG;a++)s+=g.w[a]*f[(size_t)n*NG+a]; return 0.5*s;}
// nearest marked point in rank space on an m x m set of cell positions; perm ranks at integer sites
// cell position = ca(a),ca(b); points at (i,P[i])
void nearest(int m,double off,const vi&P,const vd&lab,vector<float>&R){ int n=P.size(); R.assign((size_t)m*m,0.f); if(!n)return;
  for(int a=0;a<m;a++){double A=a+off; for(int b=0;b<m;b++){double B=b+off; double best=1e300;double sum=0;int cnt=0;
    int lo=(int)floor(A),hi=lo+1; while(true){ double dl=lo>=0?A-lo:1e200,dh=hi<n?hi-A:1e200; int i; double d; if(dl<=dh){i=lo--;d=dl;}else{i=hi++;d=dh;}
      if(d>1e199||d*d>best+1e-9)break; double q=d*d+(P[i]-B)*(P[i]-B); if(q<best-1e-9){best=q;sum=lab[i];cnt=1;}else if(q<best+1e-9){sum+=lab[i];cnt++;} }
    R[(size_t)a*m+b]=sum/cnt; }}}
// ---------- PDE: 2 phi_uv = -mu phi, phi=1/2 on the edges; returns phi on diagonal
vd pde(int n){ vd f(n+1,.5),dg(n+1); dg[0]=.5; double A=Lu*Lv/n/(double)n; const int q=4;
  for(int i=0;i<n;i++){double d=f[0]; for(int j=0;j<n;j++){double m=0; for(int a=0;a<q;a++)for(int b=0;b<q;b++)m+=mu((i+(a+.5)/q)/n,(j+(b+.5)/q)/n); m/=q*q;
      double e=A*m/8,up=f[j+1]; double nw=((f[j]+up)*(1-e)-d*(1+e))/(1+e); d=up;f[j+1]=nw;} dg[i+1]=f[i+1];} return dg;}
// ---------- order -> ranks
typedef vector<uint64_t> bs;
struct Order{int n,w; bs lt,gt; bool L(int i,int j)const{return lt[(size_t)i*w+(j>>6)]>>(j&63)&1;}};
// returns ranks a,b (0-based) from the order alone. ngrp = number of independent choices made
void realise(const Order&O,mt19937_64&rng,vi&ra,vi&rb,int&ngrp){ int n=O.n,w=O.w; bs H((size_t)n*w,0),R((size_t)n*w,0),Lf((size_t)n*w,0);
  // R row a: b with a left of b ; Lf row b: a with a left of b
  for(int i=0;i<n;i++){for(int k=0;k<w;k++)H[(size_t)i*w+k]=~(O.lt[(size_t)i*w+k]|O.gt[(size_t)i*w+k]); if(n&63)H[(size_t)i*w+w-1]&=(1ull<<(n&63))-1; H[(size_t)i*w+(i>>6)]&=~(1ull<<(i&63));}
  vector<pair<int,int>> st; ngrp=0; bool bad=false;
  auto put=[&](int a,int b){R[(size_t)a*w+(b>>6)]|=1ull<<(b&63);Lf[(size_t)b*w+(a>>6)]|=1ull<<(a&63);st.push_back({a,b});};
  // visit start pairs in random order of rows, so a giant class is met first almost surely
  vi ord(n);iota(ord.begin(),ord.end(),0);std::shuffle(ord.begin(),ord.end(),rng);
  for(int a:ord)for(int k=0;k<w;k++){ while(true){uint64_t r=H[(size_t)a*w+k]&~R[(size_t)a*w+k]&~Lf[(size_t)a*w+k]; if(!r)break; int b=k*64+__builtin_ctzll(r);
      ngrp++; if(rng()&1)put(a,b);else put(b,a);
      while(!st.empty()){auto[x,y]=st.back();st.pop_back();
        for(int q=0;q<w;q++){uint64_t c=H[(size_t)x*w+q]&~H[(size_t)y*w+q]&~R[(size_t)x*w+q]; if(q==(y>>6))c&=~(1ull<<(y&63)); while(c){int z=q*64+__builtin_ctzll(c);c&=c-1;put(x,z);}
          c=H[(size_t)y*w+q]&~H[(size_t)x*w+q]&~Lf[(size_t)y*w+q]; if(q==(x>>6))c&=~(1ull<<(x&63)); while(c){int z=q*64+__builtin_ctzll(c);c&=c-1;put(z,y);} } }
      // later choices are forced within what is left of the graph (Golumbic's scheme)
      for(size_t q=0;q<H.size();q++)H[q]&=~(R[q]|Lf[q]); }}
  ra.assign(n,0);rb.assign(n,0); for(int i=0;i<n;i++)for(int k=0;k<w;k++){size_t q=(size_t)i*w+k;int d=__builtin_popcountll(O.gt[q]);ra[i]+=d+__builtin_popcountll(Lf[q]);rb[i]+=d+__builtin_popcountll(R[q]);}
  vi c1(n,0),c2(n,0);for(int i=0;i<n;i++){c1[ra[i]]++;c2[rb[i]]++;} for(int i=0;i<n;i++)if(c1[i]!=1||c2[i]!=1)bad=true;
  if(bad){fprintf(stderr,"order not realised\n");ngrp=-1;} }
// rule M: input is the order and labels only
void ruleM(const Order&O,const vd&lab,mt19937_64&rng,double&M,double&Mraw,int&ngrp,vi&ra,vi&rb){ int n=O.n; if(n==0){M=Mraw=.5;return;}
  realise(O,rng,ra,rb,ngrp); vi P(n);vd l(n);for(int i=0;i<n;i++){P[ra[i]]=rb[i];l[ra[i]]=lab[i];}
  vector<float> G;nearest(n,0.,P,l,G);
  Mraw=shuffle(n,RHO,[&](int i,int j){return (double)G[(size_t)i*n+j];});
  double best=1e300;int bd=0;
  for(int d=0;d<4;d++){double ch=0;for(int i=0;i<n;i++){float m=0;for(int k=0;k<n;k++){int j=(d&1)?k:n-1-k;float g=(d&2)?G[(size_t)j*n+i]:G[(size_t)i*n+j];m=max(m,g);ch+=m-g;}} if(ch<best){best=ch;bd=d;}}
  for(int i=0;i<n;i++){float m=0;for(int k=0;k<n;k++){int j=(bd&1)?k:n-1-k;float&g=(bd&2)?G[(size_t)j*n+i]:G[(size_t)i*n+j];m=max(m,g);g=m;}}
  M=shuffle(n,RHO,[&](int i,int j){return (double)G[(size_t)i*n+j];}); }
// rule X : knows the true ranks (left from right)
double ruleX(const vd&U,const vd&V,const vd&lab,mt19937_64&rng,int&nd){ vi A,B;for(size_t i=0;i<U.size();i++)((rng()>>33)&1?A:B).push_back(i);
  int na=A.size(),nb=B.size(); vd au,av;for(int i:A){au.push_back(U[i]);av.push_back(V[i]);} sort(au.begin(),au.end());sort(av.begin(),av.end());
  vi P(na);vd l(na);for(int i:A){int a=lower_bound(au.begin(),au.end(),U[i])-au.begin();P[a]=lower_bound(av.begin(),av.end(),V[i])-av.begin();l[a]=lab[i];}
  int m=na+1;vector<float> R;nearest(m,-.5,P,l,R); // cell a lies between A-ranks a-1 and a
  sort(B.begin(),B.end(),[&](int i,int j){return U[i]<U[j];});
  vi ca(nb),cb(nb);vd bv(nb);for(int k=0;k<nb;k++){bv[k]=V[B[k]];ca[k]=lower_bound(au.begin(),au.end(),U[B[k]])-au.begin();cb[k]=lower_bound(av.begin(),av.end(),bv[k])-av.begin();}
  vi D;vd dl;for(int k=0;k<nb;k++){double d=lab[B[k]]-R[(size_t)ca[k]*m+cb[k]];if(fabs(d)>1e-7){D.push_back(k);dl.push_back(d);}} nd=D.size();
  auto Q=[&](int p,int q)->double{ // p,q indices in B-order, -1 = y, nb = x
    int lo=p+1,hi=q;double v0=p<0?-1:bv[p],v1=q>=nb?2:bv[q]; static vi a,b;a.clear();b.clear();for(int k=lo;k<hi;k++)if(bv[k]>v0&&bv[k]<v1){a.push_back(ca[k]);b.push_back(cb[k]);}
    sort(b.begin(),b.end());return shuffle(a.size(),RHO/2,[&](int i,int j){return (double)R[(size_t)a[i]*m+b[j]];});};
  int d=D.size();vd psi(d);double tot=Q(-1,nb);
  for(int j=0;j<d;j++){double s=Q(-1,D[j]);for(int i=0;i<j;i++)if(bv[D[i]]<bv[D[j]])s-=psi[i]*dl[i]*Q(D[i],D[j])/(RHO/2);psi[j]=s;tot-=s*dl[j]*Q(D[j],nb)/(RHO/2);}
  return tot;}
// case H: an independent fair label 0.25 or 1 on every point (Theorem 6's background, cells -> 0)
int main(int c,char**v){ CASE=v[1][0];TAU=atof(v[2]);RHO=atof(v[3]);int nw=atoi(v[4]);mt19937_64 rng(atoll(v[5]));int doX=atoi(v[6]),doM=atoi(v[7]);setup();
  uniform_real_distribution<double> un(0,1);
  {vd a=pde(1500),b=pde(3000); double g=(4*b[3000]-a[1500])/3; // local size: rms over the last 7 units of time
   double s=0;int k=0;for(int i=max(0,(int)(3000*(1-7/TAU)));i<=3000;i++){s+=b[i]*b[i];k++;}
   printf("# case %c tau %g rho %g  true %.7f (n=3000 %.7f, n=1500 %.7f) localrms %.5f  J0(1)/2 %.7f\n",CASE,TAU,RHO,g,b[3000],a[1500],sqrt(s/k),.5*j0(TAU));fflush(stdout);}
  double V=Lu*Lv; poisson_distribution<int> po(RHO*V);
  for(int w=0;w<nw;w++){ int n=po(rng);vd U(n),W(n);for(auto&x:U)x=un(rng);for(auto&x:W)x=un(rng);sort(U.begin(),U.end());vd lab(n);for(int i=0;i<n;i++)lab[i]=CASE=='H'?(rng()>>40&1?0.25:1.0):mu(U[i],W[i]);
    vd phi(n);double C=1;for(int j=0;j<n;j++){double s=1;for(int i=0;i<j;i++)if(W[i]<W[j])s-=lab[i]*phi[i]/(2*RHO);phi[j]=s;C-=lab[j]*s/(2*RHO);} C*=.5;
    double M=NAN,Mr=NAN,X=NAN;int ng=0,nd=0;double disp=0;
    if(doM){ // give the rule a randomly relabelled order matrix
      vi pm(n);iota(pm.begin(),pm.end(),0);std::shuffle(pm.begin(),pm.end(),rng);Order O;O.n=n;O.w=(n+63)/64;O.lt.assign((size_t)n*O.w,0);O.gt=O.lt;vd l2(n);
      for(int i=0;i<n;i++){l2[pm[i]]=lab[i];for(int j=i+1;j<n;j++)if(W[i]<W[j]){int a=pm[i],b=pm[j];O.lt[(size_t)a*O.w+(b>>6)]|=1ull<<(b&63);O.gt[(size_t)b*O.w+(a>>6)]|=1ull<<(a&63);}}
      vi ra,rb;ruleM(O,l2,rng,M,Mr,ng,ra,rb); double d1=0,d2=0;for(int i=0;i<n;i++){d1=max(d1,fabs((double)ra[pm[i]]-i));d2=max(d2,fabs((double)rb[pm[i]]-i));}disp=min(d1,d2);}
    if(doX)X=ruleX(U,W,lab,rng,nd);
    printf("%d %.8g %.8g %.8g %.8g %d %g %d\n",n,C,X,M,Mr,ng,disp,nd);fflush(stdout);} }
