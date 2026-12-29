// Theorem 16's rule in D=2 for a unit source at the origin and a receiver at (tau,0). Density rho.
// mu is 1 or 2: 0 one switch half way, 1 drift 1->2, 2 wall at x=0 (rest frame of the pair), 3 switches every P units of time.
// usage: osc tau rho webs seed P    Prints mean, standard error, mean square (+-), median |K|, share of the mean square from the top 1%.
#include <bits/stdc++.h>
using namespace std;
double T,P; double mu(int c,double t,double x){ if(c==0) return t<T/2?1:2; if(c==1) return 1+t/T; if(c==2) return x<0?1:2; return ((long)floor(t/P))%2?2:1; }
double lag(int n,double s){ double a=1,b=1-s; if(!n) return a; for(int k=1;k<n;k++){double c=((2*k+1-s)*b-k*a)/(k+1);a=b;b=c;} return b; }
int main(int c_,char**v){ T=atof(v[1]); double rho=atof(v[2]); int W=atoi(v[3]); mt19937_64 r(atoi(v[4])); P=atof(v[5]);
 double L=T/sqrt(2.); uniform_real_distribution<double> U(0,L); poisson_distribution<int> Po(rho*L*L); vector<vector<double>> out(4);
 for(int w=0;w<W;w++){ int N=Po(r); vector<array<double,2>> p(N+1); for(int i=0;i<N;i++) p[i]={U(r),U(r)}; p[N]={L*(1+1e-12),L*(1+1e-12)}; sort(p.begin(),p.end());
  // v-ranks; S[i][j] = number of points among the first i (in u) with v-rank < j
  vector<int> o(N+1),R(N+1); iota(o.begin(),o.end(),0); sort(o.begin(),o.end(),[&](int a,int b){return p[a][1]<p[b][1];}); for(int j=0;j<=N;j++) R[o[j]]=j;
  int M=N+2; vector<int> S(M*M,0); for(int i=0;i<=N;i++) for(int j=0;j<M;j++) S[(i+1)*M+j]=S[i*M+j]+(R[i]<j);
  auto cnt=[&](int a,int b){ return S[b*M+R[b]]-S[(a+1)*M+R[b]]-S[b*M+R[a]+1]+S[(a+1)*M+R[a]+1]; };
  for(int c=0;c<4;c++){ vector<double> m(N+1),K(N+1); for(int i=0;i<=N;i++){double t=(p[i][0]+p[i][1])/sqrt(2.),x=(p[i][0]-p[i][1])/sqrt(2.); if(i==N) x=1e-9; m[i]=mu(c,min(t,T*(1-1e-12)),x);}
   vector<vector<double>> tab(2); if(c!=1) for(int k=0;k<2;k++){ double s=(k+1)/(2*rho),a=1,b=1-s; tab[k].resize(N+2); tab[k][0]=.5; tab[k][1]=.5*b; for(int n=1;n<=N;n++){double q=((2*n+1-s)*b-n*a)/(n+1);a=b;b=q;tab[k][n+1]=.5*b;} }
   vector<double> loc(N+2);
   for(int x=0;x<=N;x++){ const vector<double>*t; if(c==1){ double s=m[x]/(2*rho),a=1,b=1-s; loc[0]=.5; loc[1]=.5*b; int q=S[x*M+R[x]]; for(int n=1;n<=q;n++){double d=((2*n+1-s)*b-n*a)/(n+1);a=b;b=d;loc[n+1]=.5*b;} t=&loc; } else t=&tab[m[x]>1.5];
    double s=(*t)[S[x*M+R[x]]]; for(int z=0;z<x;z++) if(R[z]<R[x]&&m[z]!=m[x]) s-=(m[z]-m[x])/rho*(*t)[cnt(z,x)]*K[z]; K[x]=s; }
   out[c].push_back(K[N]); } }
 const char*nm[]={"one switch ","drift      ","wall       ","oscillating"};
 for(int c=0;c<4;c++){ auto&a=out[c]; double s=0,s2=0,s4=0; for(double k:a){s+=k;s2+=k*k;s4+=k*k*k*k;} s/=W;s2/=W;s4/=W; vector<double> b; for(double k:a)b.push_back(fabs(k)); sort(b.begin(),b.end()); double top=0; for(int i=W-max(1,W/100);i<W;i++) top+=b[i]*b[i];
  printf("tau %3g rho %g %s mean %+.4g +- %.2g  mean square %.4g +- %.2g  median|K| %.3g  top1%% share %.2f  webs %d\n",T,rho,nm[c],s,sqrt((s2-s*s)/W),s2,sqrt((s4-s2*s2)/W),b[W/2],top/(W*s2),W); } }
