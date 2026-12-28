// Referee 1. Flat 4D webs, own code: links and G4 (window N0<=n<4 N0) at the tip of a past cone, J=1 for look-back time < T.
// One web gives T=1,1/2,1/4 (duration), and the far quarter T in (3/4,1) alone. usage: web seed rho runs N0
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <array>
#include <random>
#include <algorithm>
using namespace std;
int main(int c,char**v){ mt19937_64 g(atoll(v[1])*7919+13); double rho=atof(v[2]); int runs=atoi(v[3]),N0=atoi(v[4]),N1=4*N0;
 uniform_real_distribution<double> U(0,1); normal_distribution<double> Z;
 double S2=sqrt((N1+7*sqrt(N1)+10)*24/(M_PI*rho)); // beyond this s^2 an interval has < N1 points with negligible chance
 double W=0; for(int n=N0;n<N1;n++)W+=exp(lgamma(n+.5)-lgamma(n+1.))/sqrt(M_PI); double Nm=1/W;
 auto C=[](double a,int k){double f=1;for(int i=0;i<k;i++)f*=(a-i)/(i+1);return f;};
 auto flat=[](int j,int k){ // E[C(d-,j)C(d+,k)] / [C(n-1;j,k)] flat = B(2+2j,2+2k)/B(2,2) * 2-body factor, by the recursion of volumes
   auto lb=[](double a,double b){return lgamma(a)+lgamma(b)-lgamma(a+b);};
   // offsets t1,t2 with t1+t2+z^2=1: int t1^2j t2^2k (1-t1-t2) ; divided by the j=k=0 value
   auto D=[&](double a,double b){return lgamma(a+1)+lgamma(b+1)+lgamma(1)-lgamma(a+b+3);};
   return exp(lb(2+2*j,2+2*k)-lb(2,2)+D(2*j,2*k)-D(0,0)); };
 int J[4]={1,2,3,2},K[4]={0,0,0,2}; double co[5]={9251/192.,-2217/16.,3795/28.,-19305/448.,-715/672.},fl[4]; for(int q=0;q<4;q++)fl[q]=flat(J[q],K[q]);
 double pre=sqrt(rho)/(2*M_PI*sqrt(6.))/rho;
 for(int run=0;run<runs;run++){
  // box in (t, s2): d^4x = 2 pi r ds2 dt
  poisson_distribution<long> Po(rho*2*M_PI*S2*0.5); long M=Po(g); vector<array<double,4>> p; p.reserve(M);
  for(long i=0;i<M;i++){double t=sqrt(U(g)),s=S2*U(g); if(s>t*t)continue; double r=sqrt(t*t-s); if(U(g)*t>r)continue; double a=Z(g),b=Z(g),d=Z(g),h=r/sqrt(a*a+b*b+d*d); p.push_back({t,a*h,b*h,d*h});}
  sort(p.begin(),p.end()); long n=p.size(); vector<float> T(n),X(n),Y(n),Q(n); for(long i=0;i<n;i++){T[i]=p[i][0];X[i]=p[i][1];Y[i]=p[i][2];Q[i]=p[i][3];}
  double L[4]={0},G[4]={0}; vector<char> hit(1024); vector<int> id;
  for(long i=0;i<n;i++){ id.clear(); float ti=T[i],xi=X[i],yi=Y[i],zi=Q[i]; bool over=false;
   for(long e=i;e>0&&!over;){ long b=max(0L,e-1024); int cnt=0; for(long j=b;j<e;j++){float dt=ti-T[j],dx=xi-X[j],dy=yi-Y[j],dz=zi-Q[j]; hit[j-b]=dt*dt>dx*dx+dy*dy+dz*dz; cnt+=hit[j-b];}
     if(cnt)for(long j=b;j<e;j++)if(hit[j-b]){double dt=p[i][0]-p[j][0],dx=p[i][1]-p[j][1],dy=p[i][2]-p[j][2],dz=p[i][3]-p[j][3]; if(dt*dt>dx*dx+dy*dy+dz*dz)id.push_back(j);}
     if((int)id.size()>=N1)over=true; e=b;}
   if(over)continue; int m=id.size(); double F=0; if(m>0&&m<N0)continue;
   if(m){ double qs[4]={0}; for(int a:id){int dm=0,dp=0; for(int b:id)if(a!=b){double dt=p[a][0]-p[b][0],dx=p[a][1]-p[b][1],dy=p[a][2]-p[b][2],dz=p[a][3]-p[b][3]; if(dt*dt>dx*dx+dy*dy+dz*dz){if(dt>0)dp++;else dm++;}}
      for(int q=0;q<4;q++)qs[q]+=(C(dm,J[q])*C(dp,K[q])+C(dm,K[q])*C(dp,J[q]))/2; }
      F=co[0]; for(int q=0;q<4;q++)F+=co[q+1]*qs[q]/m/(C(m-1,J[q])*C(m-1-J[q],K[q]))/fl[q]; F*=Nm; }
   double t=p[i][0]; bool in[4]={true,t<.5,t<.25,t>.75}; for(int q=0;q<4;q++)if(in[q]){if(m)G[q]+=F;else L[q]+=1;} }
  double tr[4]={.5,.125,.03125,.5*(1-.5625)}; for(int q=0;q<4;q++)printf("%.6f ",pre*L[q]/tr[q]); for(int q=0;q<4;q++)printf("%.6f ",pre*G[q]/tr[q]); printf("\n"); fflush(stdout);
 }}
