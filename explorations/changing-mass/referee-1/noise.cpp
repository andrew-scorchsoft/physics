// Referee's own simulation, D=2, density 1, source (0,0), receiver u=v=tau.
// Frozen rule (reference mass = label of the receiver) and fixed-reference rule, on a chosen background.
// usage: noise tau reps seed background a b [scale]
// also prints the continuum target, solved on a characteristic grid.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <random>
#include <string>
using namespace std;
string bg; double a,b,sc,T;
double hashv(long i,long j){unsigned long h=i*73856093UL^j*19349663UL^0x9e3779b97f4a7c15UL;h^=h>>31;h*=0xbf58476d1ce4e5b9UL;h^=h>>27;h*=0x94d049bb133111ebUL;h^=h>>31;return (h>>11)*pow(2.,-53);}
double mu(double u,double v){
  double t=(u+v)/2,x=(u-v)/2;
  if(bg=="const") return a;
  if(bg=="tstep") return t<T/2?a:b;            // spacelike wall
  if(bg=="null")  return u<T/2?a:b;            // null wall
  if(bg=="hyp")   return (u>T/3&&v>T/4)?b:a;   // future of a point: null, kinked
  if(bg=="endwall") return (u>=T&&v>=T)?b:a;   // future of the receiver itself: receiver on the wall
  if(bg=="ramp")  return a+(b-a)*t/T;          // rises along every causal curve
  if(bg=="stairs")return a+(b-a)*floor(8*t/T)/8;
  if(bg=="static")return x<0?a:b;              // timelike wall through both ends
  if(bg=="slow")  return a+(b-a)*0.5*(1+sin(x/sc)); // static, slowly varying
  if(bg=="osc")   return a+(b-a)*0.5*(1+sin(t/sc)); // in time, for ever
  if(bg=="rough") return hashv(floor(u/sc),floor(v/sc))<0.5?a:b; // one fixed rough chequer
  exit(1);}
double target(int n){ // 4 G_uv=-mu G, G=1/2 on the cone from y; centred box scheme
  double h=T/n; vector<double> G(n+1,0.5),H(n+1);
  for(int i=0;i<n;i++){H[0]=0.5;for(int j=0;j<n;j++){double q=mu((i+.5)*h,(j+.5)*h)*h*h/16;
     H[j+1]=((H[j]+G[j+1])*(1-q)-G[j]*(1+q))/(1+q);} G=H;}
  return G[n];}
int main(int c,char**v){
  T=atof(v[1]);int R=atoi(v[2]);mt19937_64 r(atoi(v[3]));bg=v[4];a=atof(v[5]);b=atof(v[6]);sc=c>7?atof(v[7]):1;
  uniform_real_distribution<double> U(0,1);
  bool iid=bg=="iid"; double g= iid?0:target(bg=="rough"?(int)ceil(T/sc)*(T>20?16:40):4000);
  double S[2]={0,0},S2[2]={0,0},S4[2]={0,0},P=0,P2=0,P4=0;
  double m0=(a+b)/2;
  for(int q=0;q<R;q++){
    int n=poisson_distribution<int>(T*T/2)(r);
    vector<array<double,2>> p(n);for(auto&x:p)x={U(r)*T,U(r)*T};sort(p.begin(),p.end());
    vector<int> rk(n+1),o(n);for(int i=0;i<n;i++)o[i]=i;sort(o.begin(),o.end(),[&](int i,int j){return p[i][1]<p[j][1];});
    for(int i=0;i<n;i++)rk[o[i]]=i; rk[n]=n;
    vector<double> m(n+1);for(int i=0;i<n;i++)m[i]=iid?(U(r)<.5?a:b):mu(p[i][0],p[i][1]);m[n]=iid?m0:mu(T,T);
    vector<double> uu(n+1),vv(n+1);for(int i=0;i<n;i++){uu[i]=p[i][0];vv[i]=p[i][1];}uu[n]=vv[n]=T;
    // cnt[i][r]: number of points with index<i and rank<r, kept as rows
    vector<vector<int>> C(n+2,vector<int>(n+2,0));
    for(int i=0;i<=n;i++)for(int k=0;k<=n;k++)C[i+1][k+1]=C[i+1][k]+C[i][k+1]-C[i][k]+(rk[i]==k&&i<n);
    vector<double> K(n+1),F(n+1),Q(n+1),L(n+2),L0(n+2);
    auto lag=[&](vector<double>&L,double s,int M){L[0]=1;if(M>0)L[1]=1-s;for(int k=1;k<M;k++)L[k+1]=((2*k+1-s)*L[k]-k*L[k-1])/(k+1);};
    lag(L0,m0/2,n+1);
    for(int x=0;x<=n;x++){int Ny=C[x][rk[x]];lag(L,m[x]/2,Ny+1);
      double k=.5*L[Ny],f=.5*L0[Ny],w=iid?.5*j0(sqrt(m0*uu[x]*vv[x])):0;
      for(int z=0;z<x;z++)if(rk[z]<rk[x]){int N=C[x][rk[x]]-C[z+1][rk[x]]-C[x][rk[z]+1]+C[z+1][rk[z]+1];
        if(m[z]!=m[x])k-=(m[z]-m[x])*.5*L[N]*K[z]; f-=(m[z]-m0)*.5*L0[N]*F[z];
        if(iid)w-=(m[z]-m0)*.5*j0(sqrt(m0*(uu[x]-uu[z])*(vv[x]-vv[z])))*Q[z];}
      K[x]=k;F[x]=f;Q[x]=w;}
    double y[2]={K[n],F[n]};for(int i=0;i<2;i++){S[i]+=y[i];S2[i]+=y[i]*y[i];S4[i]+=pow(y[i],4);}P+=Q[n];P2+=Q[n]*Q[n];P4+=pow(Q[n],4);}
  auto pr=[&](const char*s,double A,double B,double D){A/=R;B/=R;D/=R;printf("  %s mean %.5f+-%.5f  EK2 %.5g+-%.2g",s,A,sqrt((B-A*A)/R),B,sqrt((D-B*B)/R));};
  printf("%s a=%g b=%g sc=%g tau=%g G=%.5f",bg.c_str(),a,b,sc,T,g);pr("frozen",S[0],S2[0],S4[0]);pr("fixed-ref",S[1],S2[1],S4[1]);if(iid)pr("positions",P,P2,P4);puts("");
}
