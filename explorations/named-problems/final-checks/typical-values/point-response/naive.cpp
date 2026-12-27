// Second, deliberately simple program for the 4D point response: counts by triple loop, one receiver at (T,0). use: naive eps T runs seed
#include <bits/stdc++.h>
using namespace std;typedef array<double,4> P;
bool lt(const P&a,const P&b){double t=b[0]-a[0];if(t<=0)return 0;double s=t*t;for(int i=1;i<4;i++)s-=(b[i]-a[i])*(b[i]-a[i]);return s>0;}
int main(int c,char**v){double e=atof(v[1]),T=atof(v[2]);int R=atoi(v[3]);mt19937_64 g(atoi(v[4]));uniform_real_distribution<double>u(0,1);
 vector<vector<double>>A={{1,-11.162625,34.121125,-54.2645,47.01,-16.704},{1,-9.4855703125,23.463140625,-27.0155703125,13.553,-7.028,15.844,-10.331}};
 vector<vector<double>>f(2);
 for(auto&a:A){double s=0,H=0;for(size_t i=1;i<a.size();i++){H+=1./i;s+=a[i]*H;}for(double&x:a)x/=3*s;}
 auto U=[&](int k,int n){double s=0;for(size_t j=0;j<A[k].size()&&(int)j<=n;j++)s+=A[k][j]*exp(lgamma(n+1)-lgamma(j+1)-lgamma(n-j+1)+j*log(e)+(n-j)*log(1-e));return e*s;};
 vector<vector<double>>tab(2);for(int k=0;k<2;k++)for(int n=0;n<4000;n++)tab[k].push_back(U(k,n));
 P O={0,0,0,0},X={T,0,0,0};
 for(int r=0;r<R;r++){int N=poisson_distribution<int>(M_PI/24*T*T*T*T/e)(g);vector<P>p{O};while((int)p.size()<=N){P q={u(g)*T,(u(g)-.5)*T,(u(g)-.5)*T,(u(g)-.5)*T};if(lt(O,q)&&lt(q,X))p.push_back(q);}p.push_back(X);
  sort(p.begin(),p.end());int M=p.size();vector<vector<char>>C(M,vector<char>(M));for(int i=0;i<M;i++)for(int j=i+1;j<M;j++)C[i][j]=lt(p[i],p[j]);
  for(int k=0;k<2;k++){if(k==0)for(auto&x:f)x.assign(M,0);}
  f[0][0]=f[1][0]=1;for(int j=1;j<M;j++)for(int i=0;i<j;i++)if(C[i][j]){int n=0;for(int z=i+1;z<j;z++)n+=C[i][z]&C[z][j];for(int k=0;k<2;k++)f[k][j]+=tab[k][n]*f[k][i];}
  printf("%.10g %.10g\n",f[0][M-1],f[1][M-1]);}}
