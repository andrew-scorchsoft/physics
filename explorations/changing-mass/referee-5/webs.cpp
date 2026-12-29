// Independent runs: frozen rule at a switch (A, B1), frozen rule on a random chequer against Bessel (2), label-list rule on a non-product mass (E).
#include <cstdio>
#include <cmath>
#include <random>
#include <vector>
#include <algorithm>
#include <functional>
using namespace std; typedef double D; mt19937_64 R(20261229);
D Lag(int n,D x){D a=1,b=1-x;if(!n)return 1;for(int k=1;k<n;k++){D c=((2*k+1-x)*b-k*a)/(k+1);a=b;b=c;}return b;}
struct P{D u,v,m;};
D frozen(vector<P>&p,D mx,D s,D rho){ // y=(0,0), x=(s,s)
  sort(p.begin(),p.end(),[](const P&a,const P&b){return a.u<b.u;}); p.push_back({s,s,mx}); int n=p.size(); vector<D>K(n);
  for(int x=0;x<n;x++){ D S=.5*Lag([&]{int c=0;for(int z=0;z<x;z++)c+=p[z].v<p[x].v;return c;}(),p[x].m/2/rho);
    for(int z=0;z<x;z++)if(p[z].v<p[x].v&&p[z].m!=p[x].m){int c=0;for(int w=z+1;w<x;w++)c+=p[w].v>p[z].v&&p[w].v<p[x].v;
      S-=(p[z].m-p[x].m)/rho*.5*Lag(c,p[x].m/2/rho)*K[z];} K[x]=S;}
  return K[n-1];}
D wave(function<D(D,D)>mu,D s,int n){D h=s/n;vector<D>a(n+1,.5),b(n+1,.5);for(int i=0;i<n;i++){b[0]=.5;for(int j=0;j<n;j++){D q=mu((i+.5)*h,(j+.5)*h)*h*h/8;b[j+1]=((b[j]+a[j+1])*(1-q)-a[j]*(1+q))/(1+q);}swap(a,b);}return a[n];}
int main(){ uniform_real_distribution<D>U(0,1);
 puts("frozen rule, switch in time from m1 to m2 at the middle:  mean, error, true wave | rms, bound B1");
 for(auto q:vector<array<D,4>>{{1,2,1,2},{1,2,3,1},{1,3,1,2},{2,3,1,3},{.5,3,.5,1},{1,2,0,2}}){D rho=q[0],s=q[1],m1=q[2],m2=q[3],V=s*s;auto mu=[&](D u,D v){return u+v<s?m1:m2;};
  poisson_distribution<int>Po(rho*V);int M=1000000;D a=0,b=0,f=0;for(int i=0;i<M;i++){vector<P>p(Po(R));for(auto&z:p){z.u=s*U(R);z.v=s*U(R);z.m=mu(z.u,z.v);}D k=frozen(p,m2,s,rho);a+=k;b+=k*k;f+=k*k*k*k;}
  a/=M;b/=M;D C=.5*exp(max(m1,m2)/4/rho),r=fabs(m1-m2),N=rho*V;
  printf("rho=%g V=%g %g->%g: %.5f +- %.5f  %.5f | %.4f  %.4f\n",rho,V,m1,m2,a,sqrt((b-a*a)/M),wave(mu,s,2000),sqrt(b),C+C*C*r/rho*sqrt(N+N*N));}
 puts("random 3x3 chequer mu0 +- A, labels of y and x fixed at mu0: mean square of the frozen rule | Bessel floor (2) over all 512 sets T | mean of G^2");
 for(auto q:vector<array<D,4>>{{1,2,1,1},{.5,2,1,1},{2,1.5,2,2},{.3,3,1,.7}}){D rho=q[0],s=q[1],m0=q[2],A=q[3];int m=3;D v=s*s/9,qq=1-exp(-rho*v);
  vector<D>G(512);D g2=0;for(int c=0;c<512;c++){G[c]=wave([&](D u,D w){int i=min(2,(int)(u/s*3)),j=min(2,(int)(w/s*3));return m0+A*((c>>(3*i+j)&1)?1:-1);},s,300);g2+=G[c]*G[c]/512;}
  D floor=0;for(int T=0;T<512;T++){D e=0;for(int c=0;c<512;c++)e+=G[c]*(__builtin_popcount(T&~c)&1?-1:1);e/=512;floor+=e*e/pow(qq,__builtin_popcount(T));}
  poisson_distribution<int>Po(rho*s*s);int M=1000000;D b=0,f=0;for(int t=0;t<M;t++){int c=R()&511;vector<P>p(Po(R));for(auto&z:p){z.u=s*U(R);z.v=s*U(R);int i=min(2,(int)(z.u/s*3)),j=min(2,(int)(z.v/s*3));z.m=m0+A*((c>>(3*i+j)&1)?1:-1);}D k=frozen(p,m0,s,rho);b+=k*k;f+=k*k*k*k;}
  b/=M;f/=M;printf("rho=%g V=%g mu0=%g A=%g: %.4f +- %.4f | %.4f | %.4f\n",rho,s*s,m0,A,b,sqrt((f-b*b)/M),floor,g2);}
 puts("label-list rule, mu = 2 above the middle time and 0.3 below (not a product), and mu = 1+cos(3(u-v)): mean, formula | mean square, error, formula");
 for(int w=0;w<2;w++)for(auto q:vector<array<D,2>>{{1,2},{1,4},{3,3}}){D rho=q[0],s=q[1];auto mu=[&](D u,D v){return w?1+cos(3*(u-v)):(u+v<s?.3:2.);};D M1=0,M2=0;int n=1000;for(int i=0;i<n;i++)for(int j=0;j<n;j++){D x=mu((i+.5)*s/n,(j+.5)*s/n);M1+=x*s*s/n/n;M2+=x*x*s*s/n/n;}
  if(!w){M1=1.15*s*s;M2=2.045*s*s;} // exact for the step
  D ks=M2/2/rho/M1,z=sqrt(2*M1),F=0,t=1;for(int j=0;j<40;j++){F+=.25*t*pow(jn(j,z),2);t*=ks/(j+1);}
  poisson_distribution<int>Po(rho*s*s);int M=1000000;D a=0,b=0,f=0;for(int i=0;i<M;i++){int N=Po(R);vector<D>e(N+1,0);e[0]=1;for(int k=0;k<N;k++){D x=mu(s*U(R),s*U(R));for(int l=k+1;l;l--)e[l]+=x*e[l-1];}D K=0,c=.5;for(int l=0;l<=N;l++){K+=c*e[l];c*=-1/(2*rho)/(l+1);}a+=K;b+=K*K;f+=K*K*K*K;}
  a/=M;b/=M;f/=M;printf("mass %d rho=%g V=%g: %.5f %.5f | %.5f +- %.5f  %.5f\n",w,rho,s*s,a,.5*j0(z),b,sqrt((f-b*b)/M),F);}
}
