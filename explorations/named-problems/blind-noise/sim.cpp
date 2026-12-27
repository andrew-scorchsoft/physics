// Response G(x,o) of phi(x)=sum_{y<x}U([y,x])phi(y)+J to a unit source at o, on a Poisson sprinkling
// (density 1) of the interval [o,x] of volume V, plus optional fixed extra points (D=2 only).
// usage: sim D rule par V nsamp seed [L]   (L given: covering test, D=2)
// rules: const U=par | link U=par*[n=0] | sork2 Sorkin 2D f(n,eps), eps=par | bd4 minimal 4D | zero2 U=+par*odds on 2-chain, -par on 2-antichain (zero mean)
//        expo U=par*0.5^n
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int D; string rule; double par; mt19937_64 rg;
double U(int n,bool ch){
  if(rule=="const")return par; if(rule=="link")return n==0?par:0;
  if(rule=="expo")return par*pow(.5,n);
  if(rule=="bd4"){static double b[4]={1,-9,16,-8};return n<4?b[n]:0;}
  if(rule=="zero2")return n==2?(ch?par*(D==2?1:D==3?27./8:9):-par):0; // chain odds 1/2, 8/35, 1/10 in D=2,3,4 so mean is zero
  if(rule=="sork2"){double e=par; if(e==1){static double b[3]={2,-4,2};return n<3?b[n]:0;}
    return 2*e*pow(1-e,n)*(1-2*e*n/(1-e)+e*e*n*(n-1.)/(2*(1-e)*(1-e)));}
  abort();}
typedef array<double,4> P;
bool lt(const P&a,const P&b){ if(D==2) return a[0]<b[0]&&a[1]<b[1]; // light-cone coords in D=2
  double t=b[0]-a[0]; if(t<=0)return 0; double r=0; for(int i=1;i<D;i++)r+=(a[i]-b[i])*(a[i]-b[i]); return t*t>r;}
// returns G(x,o); pts excludes ends; also G2: sum_y U^2-type not needed
double G(vector<P> p,const P&o,const P&x){
  p.push_back(o);p.push_back(x);
  sort(p.begin(),p.end(),[](const P&a,const P&b){return D==2? a[0]+a[1]<b[0]+b[1]:a[0]<b[0];});
  int N=p.size(),W=(N+63)/64; vector<u64> past(N*W,0),fut(N*W,0);
  for(int i=0;i<N;i++)for(int j=0;j<i;j++)if(lt(p[j],p[i])){past[i*W+j/64]|=1ull<<(j%64);fut[j*W+i/64]|=1ull<<(i%64);}
  static vector<double> tab; if(tab.size()<(size_t)N+1){for(int n=tab.size();n<=2*N+1;n++)tab.push_back(U(n,false));}
  vector<double> g(N,0);g[0]=1;
  for(int i=1;i<N;i++){double s=0;for(int j=0;j<i;j++)if(past[i*W+j/64]>>(j%64)&1){int n=0;
      if(rule!="const")for(int w=j/64;w<=i/64;w++)n+=__builtin_popcountll(past[i*W+w]&fut[j*W+w]);
      double u=tab[n]; if(rule=="zero2"&&n==2){int a=-1,b=-1;for(int k=j+1;k<i;k++)if((past[i*W+k/64]>>(k%64)&1)&&(fut[j*W+k/64]>>(k%64)&1)){if(a<0)a=k;else b=k;}
        u=U(2,lt(p[a],p[b]));}
      s+=u*g[j];} g[i]=s;}
  return g[N-1];}
int main(int c,char**v){D=atoi(v[1]);rule=v[2];par=atof(v[3]);double V=atof(v[4]);int S=atoi(v[5]);rg.seed(atoi(v[6]));
  uniform_real_distribution<double>u(0,1);
  auto sprinkle=[&](double V,P&o,P&x){vector<P>p;o=x={0,0,0,0};
    if(D==2){double l=sqrt(V);x={l,l,0,0};int n=poisson_distribution<int>(V)(rg);while(n--)p.push_back({l*u(rg),l*u(rg),0,0});return p;}
    double c=D==3?M_PI/12:M_PI/24, T=pow(V/c,1./D);x={T,0,0,0};int n=poisson_distribution<int>(V)(rg);
    while((int)p.size()<n){P q={T*u(rg),0,0,0};double r=0;for(int i=1;i<D;i++){q[i]=T*(u(rg)-.5);r+=q[i]*q[i];}double h=min(q[0],T-q[0]);if(r<h*h)p.push_back(q);}
    return p;};
  if(c>7){ // covering test: o, z at (L,1/L), x at (L+1/L)(1,1); each step has volume 1. D_zG=G(with z)-G(without)
    double L=atof(v[7]),l=L+1/L;double a=0,b=0;for(int s=0;s<S;s++){P o,x;auto p=sprinkle(l*l,o,x);double g0=G(p,o,x);p.push_back({L,1/L,0,0});double d=G(p,o,x)-g0;a+=d;b+=d*d;}
    a/=S;b/=S;printf("L=%g  E D_z G = %.5f +- %.5f\n",L,a,sqrt((b-a*a)/S));return 0;}
  vector<double>g2,ab;double m=0;for(int s=0;s<S;s++){P o,x;auto p=sprinkle(V,o,x);double g=G(p,o,x);m+=g;g2.push_back(g*g);ab.push_back(fabs(g));}
  m/=S;double q=0,qq=0;for(double t:g2){q+=t;qq+=t*t;}q/=S;qq/=S;sort(ab.begin(),ab.end());
  double k=D==2?sqrt(2*V):D==3?pow(V*12/M_PI,1./3):pow(V*24/M_PI,.25);
  printf("V=%-6g tau=%-6.3f EG=%-11.4g +-%-9.2g EG2=%-11.4g +-%-9.2g median|G|=%-10.4g\n",V,k,m,sqrt((q-m*m)/S),q,sqrt((qq-q*q)/S),ab[S/2]);}
