// 2D density 1. K=C(exp L -1), C=e^gamma/2. Response G=K(1+m2 K)^{-1}=F(L), F=C(e^s-1)/(1+m2 C(e^s-1)).
// Mean square of F(L)(x,0) for several masses on the same sprinklings.
#include <cstdio>
#include <random>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace std; typedef __float128 Q; typedef long double D;
int main(int c,char**v){double V=atof(v[1]);long S=atol(v[2]);mt19937_64 r(atoi(v[3]));const int KM=60;
 vector<double> ms={0.25,0.5,1.0,1.1229189671337703,1.25,1.5,2.0,2.5};int M=ms.size();D C=expl(0.57721566490153286061L)/2;
 vector<vector<D>>F(M,vector<D>(KM+1,0));vector<D>e(KM+1,0);e[1]=1;for(int k=2;k<=KM;k++)e[k]=e[k-1]/k; 
 for(int i=0;i<M;i++){D a=ms[i]*C; for(int k=1;k<=KM;k++){D t=C*e[k];for(int j=1;j<k;j++)t-=a*e[j]*F[i][k-j];F[i][k]=t;}}
 poisson_distribution<int>P(V);uniform_real_distribution<double>U(0,1);vector<pair<double,double>>p;
 vector<double>s1(M),s2(M),s4(M),top(M);
 for(long s=0;s<S;s++){int n=P(r);p.resize(n);for(auto&q:p)q={U(r),U(r)};sort(p.begin(),p.end());p.push_back({2,2});
  vector<vector<D>>w(n+1,vector<D>(KM+1,0));vector<int> h(n+1,1);int hx=0;
  for(int i=0;i<=n;i++){ // links into i: scan j downward keeping max of second coordinate
   double mx=-1;for(int j=i-1;j>=0;j--)if(p[j].second<p[i].second&&p[j].second>mx){mx=p[j].second;for(int k=1;k<KM;k++)w[i][k+1]+=w[j][k];}
   if(mx<0)w[i][1]=1;}
  for(int i=0;i<M;i++){D t=0;for(int k=1;k<=KM;k++)t+=F[i][k]*w[n][k];double g=t;s1[i]+=g;s2[i]+=g*g;s4[i]+=g*g*g*g;top[i]=max(top[i],g*g);}}
 for(int i=0;i<M;i++){double n=S;printf("tau=%.3f m2=%.4f mean=%.4f meansq=%.5g +- %.2g largest share=%.2g\n",sqrt(2*V),ms[i],s1[i]/n,s2[i]/n,sqrt((s4[i]/n-pow(s2[i]/n,2))/n),top[i]/s2[i]);}}
