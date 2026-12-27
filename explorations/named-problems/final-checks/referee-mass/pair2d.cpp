// 2D, density 1. Two massive kernels with the same average (1/2)J0(m tau):
//  G = (1/2) sum_k (-m^2/2)^k N_k   (mass inserted along chains)
//  K = (1/2) L_N(m^2/2)             (count kernel)
// Monte Carlo of mean and mean square over Poisson sprinklings of the interval [0,x], V=tau^2/2.
#include <cstdio>
#include <random>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace std;
int main(int c,char**v){double m2=atof(v[1]),V=atof(v[2]);long S=atol(v[3]);mt19937_64 r(atoi(v[4]));
 poisson_distribution<int> P(V);uniform_real_distribution<double>U(0,1);
 double g1=0,g2=0,g4=0,k1=0,k2=0,k4=0;vector<pair<double,double>>p;vector<double>f;
 for(long s=0;s<S;s++){int n=P(r);p.resize(n);f.resize(n);for(auto&q:p)q={U(r),U(r)};sort(p.begin(),p.end());
  double a=-m2/2,tot=1; // f_i = 1 + a sum_{j<i} f_j ; G = 1/2 (1 + a sum f)
  for(int i=0;i<n;i++){double t=0;for(int j=0;j<i;j++)if(p[j].second<p[i].second)t+=f[j];f[i]=1+a*t;tot+=a*f[i];}
  double G=.5*tot;double x=m2/2,L0=1,L1=1-x,L=n==0?1:L1;for(int k=1;k<n;k++){L=((2*k+1-x)*L1-k*L0)/(k+1);L0=L1;L1=L;}
  double K=.5*L;g1+=G;g2+=G*G;g4+=G*G*G*G;k1+=K;k2+=K*K;k4+=K*K*K*K;}
 double n=S;auto e=[&](double a2,double a1){return sqrt((a2/n-a1/n*a1/n)/n);};
 printf("%g %g %.6f %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n",m2,sqrt(2*V),g1/n,e(g2,g1),k1/n,e(k2,k1),g2/n,e(g4,g2),k2/n,e(k4,k2));}
