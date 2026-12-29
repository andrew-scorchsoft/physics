// A longer, separately seeded run of one row of webs.cpp (label-list rule, step mass 0.3 then 2, rho = 1, V = 16), because that row sat about 3 standard errors out.
#include <cstdio>
#include <cmath>
#include <random>
using namespace std;
int main(){mt19937_64 R(77);uniform_real_distribution<double>U(0,1);poisson_distribution<int>Po(16);const int M=40000000;double a=0,b=0,f=0;
 for(int i=0;i<M;i++){int n=Po(R);static double e[100];e[0]=1;for(int k=0;k<n;k++){double x=U(R)<.5?.3:2.;e[k+1]=0;for(int l=k+1;l;l--)e[l]+=x*e[l-1];}double K=0,c=.5;for(int l=0;l<=n;l++){K+=c*e[l];c*=-.5/(l+1);}a+=K;b+=K*K;f+=K*K*K*K;}
 a/=M;b/=M;f/=M;double M1=18.4,ks=2.045/2/1.15,z=sqrt(2*M1),F=0,t=1;for(int j=0;j<40;j++){F+=.25*t*pow(jn(j,z),2);t*=ks/(j+1);}
 printf("mean %.6f +- %.6f  formula %.6f | mean square %.6f +- %.6f  formula %.6f\n",a,sqrt((b-a*a)/M),.5*j0(z),b,sqrt((f-b*b)/M),F);}
