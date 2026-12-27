// 2D density-1 sprinkling, box sides sqrt(N) on the light cone. Applies F(L) = tail series + poles to one element at the corner.
// Usage: long N seed coeffile ; coeffile: nP, then (Re s, Im s, Re r, Im r)*, nT, Taylor coefficients. Output: V-bin index, count, sum G, sum G^2, sum P^2 (nearest pole pair alone)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <algorithm>
#include <complex>
#include <map>
using namespace std; typedef complex<double> C; typedef vector<double> D;
int main(int a,char**b){ double N=atof(b[1]); mt19937_64 g(atoi(b[2])); double S=sqrt(N); int n=poisson_distribution<int>(N)(g)+1;
 uniform_real_distribution<double> U(0,S); vector<pair<double,double>> p(n); for(auto&q:p) q={U(g),U(g)}; p[0]={0,0}; sort(p.begin(),p.end());
 vector<int> rk(n),o(n); for(int i=0;i<n;i++)o[i]=i; sort(o.begin(),o.end(),[&](int i,int j){return p[i].second<p[j].second;}); for(int i=0;i<n;i++) rk[o[i]]=i;
 int Z=1; while(Z<n)Z*=2; vector<int> t(2*Z,-1); vector<size_t> st(n+1); vector<int> lk;
 auto mx=[&](int l,int r){int m=-1; for(l+=Z,r+=Z;l<r;l/=2,r/=2){ if(l&1)m=max(m,t[l++]); if(r&1)m=max(m,t[--r]);} return m;};
 for(int i=0;i<n;i++){ st[i]=lk.size(); int lo=0; while(1){int j=mx(lo,rk[i]); if(j<0)break; lk.push_back(j); lo=rk[j]+1;} for(int k=rk[i]+Z;k;k/=2)t[k]=max(t[k],i);} st[n]=lk.size();
 FILE*f=fopen(b[3],"r"); int nP,nT; if(fscanf(f,"%d",&nP)!=1)return 1; vector<C> s(nP),r(nP); for(int i=0;i<nP;i++){double w,x,y,z; if(fscanf(f,"%lf%lf%lf%lf",&w,&x,&y,&z)!=4)return 1; s[i]=C(w,x); r[i]=C(y,z);} 
 if(fscanf(f,"%d",&nT)!=1)return 1; D c(nT); for(auto&x:c) if(fscanf(f,"%lf",&x)!=1)return 1;
 D G(n,0.),P(n,0.),x(n,0.),y(n); x[0]=1; double last=0; // tail
 for(int k=0;k<nT;k++){ last=0; for(int i=0;i<n;i++){double z=c[k]*x[i]; G[i]+=z; last=max(last,fabs(z));} for(int i=0;i<n;i++){double z=0; for(size_t e=st[i];e<st[i+1];e++)z+=x[lk[e]]; y[i]=z;} swap(x,y);}
 vector<C> q(n); for(int j=0;j<nP;j++){ C is=1./s[j]; for(int i=0;i<n;i++){C z=(i==0)?-1.:0.; for(size_t e=st[i];e<st[i+1];e++)z+=q[lk[e]]; q[i]=z*is;} for(int i=0;i<n;i++){double z=real(r[j]*q[i]); G[i]+=z; if(j==0)P[i]=z;} }
 // each listed pole stands for itself (real) or a conjugate pair (r already doubled)
 int B=4*(int)(sqrt(2*N)+1); vector<double> h(4*B,0.); for(int i=1;i<n;i++){int k=(int)(4*sqrt(2*p[i].first*p[i].second)); if(k<B){h[4*k]++;h[4*k+1]+=G[i];h[4*k+2]+=G[i]*G[i];h[4*k+3]+=P[i]*P[i];}}
 fprintf(stderr,"n %d links %zu last tail term %.1e\n",n,lk.size(),last); for(int k=0;k<B;k++) printf("%d %.0f %.12g %.12g %.12g\n",k,h[4*k],h[4*k+1],h[4*k+2],h[4*k+3]); }
