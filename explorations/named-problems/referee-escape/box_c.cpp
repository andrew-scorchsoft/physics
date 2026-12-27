// Referee: 5(c), density 1, K=1/2, static V in |x|<R. E G_V(x,0)^2 at |x|<R in time windows t+-2.5, many runs. Compare with box2d.out "exact".
#include <bits/stdc++.h>
using namespace std;int main(){mt19937_64 g(77);uniform_real_distribution<double>U(0,1);
 struct Q{double V,R,T;int runs;};for(Q q:{Q{1,1,23,200000},Q{1,4,43,6000},Q{2,2,33,20000},Q{2,.5,23,300000}}){vector<double>ts={5,10,20,30,40},s(5),n(5),s2(5);
  for(int r=0;r<q.runs;r++){int N=poisson_distribution<int>(2*q.R*q.T)(g);vector<array<double,2>>p(N);for(auto&z:p)z={U(g)*q.T,(2*U(g)-1)*q.R};sort(p.begin(),p.end());p.insert(p.begin(),{0,0});vector<double>f(N+1),run(5);
   for(int i=1;i<=N;i++){double S=0,C=0;double cut=p[i][0]-2*q.R;int j=i-1;for(;j>=0;j--)if(p[i][0]-p[j][0]>fabs(p[i][1]-p[j][1]))S+=j==0?.5:-q.V*.5*f[j];f[i]=S;for(int k=0;k<5;k++)if(fabs(p[i][0]-ts[k])<2.5){run[k]+=S*S;n[k]++;}}
   for(int k=0;k<5;k++){s[k]+=run[k];s2[k]+=run[k]*run[k];}}
  printf("V=%g R=%g:",q.V,q.R);for(int k=0;k<5;k++)if(ts[k]+2.5<=q.T+.01)printf("  t=%g %.3g+-%.1g",ts[k],s[k]/n[k],sqrt(s2[k])/n[k]);puts("");}}
