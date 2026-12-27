// Independent check, written from the definitions. 2D, density 1, mass m=1. Each run sprinkles ONE interval of fixed
// proper time tau from 0 to x and computes the response at x itself (no binning, no averaging over positions).
// Part (1-d)m^2 of the mass sits in the count kernel K(n)=L_n((1-d)m^2/2)/2; the rest d m^2 is added by repeated insertion:
// G(x)=K(x,0)-d m^2 sum_y K(x,y)G(y). All five G share the average J0(m tau)/2.
// use: fixed_interval TAU RUNS SEED
#include <bits/stdc++.h>
using namespace std;
int main(int c,char**a){double tau=atof(a[1]);int R=atoi(a[2]);mt19937_64 g(atoi(a[3]));uniform_real_distribution<double>U(0,1);
 double V=tau*tau/2;const int D=5;double d[D]={0,.1,.25,.5,1};vector<double>L[D];
 int M=(int)(V+20*sqrt(V)+200);for(int k=0;k<D;k++){double x=(1-d[k])/2;L[k].assign(M,1);L[k][1]=1-x;for(int n=1;n+1<M;n++)L[k][n+1]=((2*n+1-x)*L[k][n]-n*L[k][n-1])/(n+1);}
 double s1[D]={},s2[D]={},s4[D]={};vector<vector<double>>all(D);
 for(int r=0;r<R;r++){int N=poisson_distribution<int>(V)(g);vector<double>u(N);vector<int>v(N+2);for(auto&t:u)t=U(g);
  // only ranks matter: sorted by u, the v-ranks are a uniform random permutation
  vector<int>p(N);iota(p.begin(),p.end(),1);shuffle(p.begin(),p.end(),g);v[0]=0;for(int i=0;i<N;i++)v[i+1]=p[i];v[N+1]=N+1;int n=N+2;
  // backward: H(y) = sum over continuations from y to x; G = K - d K G, so use the transposed recursion from x down
  vector<array<double,D>>G(n);vector<array<double,D>>acc(n);for(auto&q:acc)q.fill(0);
  // forward push: when G(y) is known, add its contribution to every later x; counts by scanning with a running rank table
  vector<int>B(n+1);
  for(int y=0;y<n;y++){ // G(y) final
   if(y>0)for(int k=0;k<D;k++)G[y][k]=acc[y][k];
   fill(B.begin(),B.end(),0);
   for(int x=y+1;x<n;x++)if(v[x]>v[y]){int s=0;for(int q=v[x];q>0;q-=q&-q)s+=B[q];for(int q=v[x]+1;q<=n;q+=q&-q)B[q]++;
     for(int k=0;k<D;k++)acc[x][k]+=.5*L[k][s]*(y==0?1.:-d[k]*G[y][k]);}}
  for(int k=0;k<D;k++){double z=G[n-1][k];s1[k]+=z;s2[k]+=z*z;s4[k]+=z*z*z*z;all[k].push_back(z*z);}}
 printf("tau %g runs %d  mean should be %.5f\n",tau,R,j0(tau)/2);
 for(int k=0;k<D;k++){nth_element(all[k].begin(),all[k].begin()+R/2,all[k].end());printf("  inserted %.2f mean %9.5f +- %.5f  E G^2 %.5e +- %.1e  rms %.4e  median G^2 %.3e\n",d[k],s1[k]/R,sqrt(max(0.,s2[k]/R-pow(s1[k]/R,2))/R),s2[k]/R,sqrt((s4[k]/R-pow(s2[k]/R,2))/R),sqrt(s2[k]/R),all[k][R/2]);}
}
