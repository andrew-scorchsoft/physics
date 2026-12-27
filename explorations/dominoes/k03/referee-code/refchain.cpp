// Referee's own code for K03. Density-1 sprinkling between (0,0) and (T,0) in d+1 dimensions.
// Usage: refchain d T nsamples seed mode [profile_file or -] [cut]
//   mode L : length only (exact), plus the length inside a tube if [cut] is given; mode W : tube only.
//   negative cut (any mode): drop everything outside the tube before starting.  mode B : full bundle.  mode C : check against O(N^2) brute force.
// Exact: every point of the interval is kept. L counts elements strictly between the endpoints.
// d>=2: points are added in time order to a 2^d-tree of space. Each block stores the first time
// at which it holds a point of level >= k, so a block that can't improve the current best is skipped.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <cstring>
#include <string>
using namespace std;
struct P{double t,x[3];int l;};
static int D;
struct Tree{
  int m; double R,a; vector<vector<vector<float>>> ft; vector<vector<P>> leaf;
  void init(double T){R=T/2*1.0000001; m=0; a=2*R; while(a>1.5){a/=2;m++;}
    ft.assign(m+1,{}); for(int k=0;k<=m;k++) ft[k].resize((size_t)1<<(D*k)); leaf.assign((size_t)1<<(D*m),{});}
  // blocks are numbered in Morton order
  size_t code(const P&p){size_t c=0;int q[3];for(int j=0;j<D;j++)q[j]=min((1<<m)-1,max(0,(int)((p.x[j]+R)/a)));
    for(int b=m-1;b>=0;b--)for(int j=0;j<D;j++)c=c<<1|((q[j]>>b)&1);return c;}
  void scan(size_t c,const P&p,int&g){auto&v=leaf[c];auto&f=ft[m][c];if((int)f.size()<=g)return;double stop=f[g]-1e-3;
    for(int i=(int)v.size()-1;i>=0;i--){if(v[i].t<stop)break; if(v[i].l<=g)continue;double dt=p.t-v[i].t,s=0;for(int j=0;j<D;j++){double e=p.x[j]-v[i].x[j];s+=e*e;}
      if(s<=dt*dt){g=v[i].l;if((int)f.size()<=g)return;stop=f[g]-1e-3;}}}
  void rec(int k,size_t c,const double*lo,const P&p,int&g){ // block passed test already
    if(k==m){scan(c,p,g);return;}
    double h=2*R/(1<<(k+1));int nc=1<<D;struct Q{double key;double dist;int i;}q[8];int n=0;
    for(int i=0;i<nc;i++){auto&f=ft[k+1][c<<D|i];if((int)f.size()<=g)continue;double s=0;
      for(int j=0;j<D;j++){double l0=lo[j]+(((i>>(D-1-j))&1)?h:0);double e=max(0.,max(l0-p.x[j],p.x[j]-l0-h));s+=e*e;}
      s=sqrt(s);double key=f[g]+s-p.t;if(key<=1e-3)q[n++]={key,s,i};}
    sort(q,q+n,[](const Q&a,const Q&b){return a.key<b.key;});
    for(int r=0;r<n;r++){auto&f=ft[k+1][c<<D|q[r].i];if((int)f.size()<=g||f[g]+q[r].dist-p.t>1e-3)continue;
      double l2[3];for(int j=0;j<D;j++)l2[j]=lo[j]+(((q[r].i>>(D-1-j))&1)?h:0);rec(k+1,c<<D|q[r].i,l2,p,g);}}
  int add(P&p){size_t c=code(p);int g=0;scan(c,p,g);
    if((int)ft[0][0].size()>g){double lo[3]={-R,-R,-R};rec(0,0,lo,p,g);}
    p.l=g+1;size_t cc=c;for(int k=m;k>=0;k--){auto&f=ft[k][cc];while((int)f.size()<p.l)f.push_back((float)p.t);cc>>=D;}
    leaf[c].push_back(p);return p.l;}
};
static int levels(vector<P>&v,double T,vector<int>&out){ // v sorted by t
  int L=0;out.resize(v.size());
  if(D==1){vector<int>id(v.size());for(size_t i=0;i<id.size();i++)id[i]=i;sort(id.begin(),id.end(),[&](int a,int b){return v[a].t+v[a].x[0]<v[b].t+v[b].x[0];});
    vector<double>tl;for(int i:id){double w=v[i].t-v[i].x[0];auto it=lower_bound(tl.begin(),tl.end(),w);out[i]=it-tl.begin()+1;if(it==tl.end())tl.push_back(w);else *it=w;}return tl.size();}
  Tree tr;tr.init(T);for(size_t i=0;i<v.size();i++){out[i]=tr.add(v[i]);L=max(L,out[i]);}return L;}
static int brute(vector<P>&v,vector<int>&o){int L=0;o.assign(v.size(),1);for(size_t i=0;i<v.size();i++){for(size_t j=0;j<i;j++){double dt=v[i].t-v[j].t,s=0;for(int k=0;k<D;k++)s+=pow(v[i].x[k]-v[j].x[k],2);if(s<=dt*dt)o[i]=max(o[i],o[j]+1);}L=max(L,o[i]);}return L;}
int main(int c,char**a){D=atoi(a[1]);double T=atof(a[2]);int ns=atoi(a[3]);unsigned seed=atoi(a[4]);char mode=a[5][0];
  double cut=c>7?atof(a[7]):0; // optional: also report the length when only r < 3+cut*(4s(1-s))^0.6 is kept
  mt19937_64 g(seed*1000003ULL+D*7919+(int)T);uniform_real_distribution<double>U(0,1);normal_distribution<double>G;
  double V=D==1?T*T/2:D==2?M_PI*T*T*T/12:M_PI*pow(T,4)/24;poisson_distribution<long>Po(V);
  const int NB=60;vector<double>pt(NB),pc(NB),pi(NB),pn(NB);
  for(int s=0;s<ns;s++){long N=Po(g);vector<P>v(N);
    for(auto&p:v){double z=T/2*pow(U(g),1./(D+1));bool up=U(g)<.5;double r=z*pow(U(g),1./D);double n=0;for(int j=0;j<D;j++){p.x[j]=G(g);n+=p.x[j]*p.x[j];}n=sqrt(n);for(int j=0;j<D;j++)p.x[j]*=r/n;for(int j=D;j<3;j++)p.x[j]=0;p.t=up?z:T-z;}
      if(cut<0){vector<P>w;for(auto&p:v){double q=0;for(int j=0;j<D;j++)q+=p.x[j]*p.x[j];double ww=-cut*pow(4*p.t/T*(1-p.t/T),.6)+3;if(q<ww*ww)w.push_back(p);}v.swap(w);N=v.size();}
    // z above is the distance in time from the nearer tip
    sort(v.begin(),v.end(),[](const P&a,const P&b){return a.t<b.t;});
    vector<int>u,d;int L=mode=='W'?0:levels(v,T,u); // mode W: tube only, for speed
    if(mode=='C'){vector<int>b;int L2=brute(v,b);long bad=0;for(long i=0;i<N;i++)bad+=b[i]!=u[i];printf("check d=%d T=%g N=%ld L=%d brute=%d bad_levels=%ld\n",D,T,N,L,L2,bad);if(s==ns-1)return 0;continue;}
    int Lc=0;if(cut>0){vector<P>w;for(auto&p:v){double q=0;for(int j=0;j<D;j++)q+=p.x[j]*p.x[j];double ww=cut*pow(4*p.t/T*(1-p.t/T),.6)+3;if(q<ww*ww)w.push_back(p);}vector<int>o;Lc=levels(w,T,o);}
    if(mode=='L'||mode=='W'){printf("%d %d\n",L,Lc);fflush(stdout);continue;}
    vector<P>w(v.rbegin(),v.rend());for(auto&p:w)p.t=T-p.t;int L3=levels(w,T,d);if(L3!=L){printf("ERR\n");return 1;}
    struct S{double n=0,x[3]={0,0,0},t=0,r2=0;};vector<S>lv(L+1);double pn3=0,pr=0,pr2=0,pna=0,pra=0;
    vector<vector<int>>mem(L+1);
    for(long i=0;i<N;i++)if(u[i]+d[N-1-i]-1==L){S&q=lv[u[i]];q.n++;double r2=0;for(int j=0;j<D;j++){q.x[j]+=v[i].x[j];r2+=v[i].x[j]*v[i].x[j];}q.t+=v[i].t;q.r2+=r2;mem[u[i]].push_back(i);pna++;pra+=sqrt(r2);if(v[i].t>T/3&&v[i].t<2*T/3){pn3++;pr+=sqrt(r2);pr2+=r2;}}
    double k=0,tot=0,cen=0,in=0,ina=0,multi=0;
    for(int l=1;l<=L;l++){S&q=lv[l];double c2=0;for(int j=0;j<D;j++)c2+=pow(q.x[j]/q.n,2);double r2=q.r2/q.n,t=q.t/q.n/T,iv=max(0.,r2-c2);int b=min(NB-1,(int)(t*NB));pt[b]+=r2;pc[b]+=c2;pi[b]+=iv;pn[b]++;
      if(t>1./3&&t<2./3){k++;tot+=r2;cen+=c2;in+=iv;multi+=q.n;for(int i:mem[l]){double e=0;for(int j=0;j<D;j++)e+=pow(v[i].x[j]-q.x[j]/q.n,2);ina+=sqrt(e)/q.n;}}}
    // L N | paper: mean r (mid third, pooled points), mean r (all), pooled r^2 | per level: total r^2, centre^2, inner variance, inner mean |dev|, points per level
    printf("%d %ld %.5g %.5g %.5g %.5g %.5g %.5g %.5g %.5g\n",L,N,pr/pn3,pra/pna,pr2/pn3,tot/k,cen/k,in/k,ina/k,multi/k);fflush(stdout);}
  if(mode=='B'&&c>6&&a[6][0]!='-'){FILE*f=fopen(a[6],"w");for(int b=0;b<NB;b++)fprintf(f,"%g %g %g %g %g\n",(b+.5)/NB,pt[b],pc[b],pi[b],pn[b]);fclose(f);}
}
