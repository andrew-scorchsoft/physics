// 5(b): 2D, K=c*link, static V in |x|<a/2, density rho. E G_V(x,0)^2/c^2 against 1/((1-q)^2-A^2).
// 5(c): 2D, K=1/2 on related pairs, same box. Mean square of phi in time bins.
#include <bits/stdc++.h>
using namespace std;
int main(){mt19937_64 rng(5);uniform_real_distribution<double>U(0,1);
 auto geom=[&](double rho,double a,double p){ // sup over x of int_box exp(-p rho (t^2-x^2)/2), taken at best x0
  double best=0;for(int k=0;k<=10;k++){double x0=a/2*k/10,s=0;double d=0.005;for(double x=-a/2+d/2;x<a/2;x+=d)for(double t=fabs(x-x0)+d/2;t<60;t+=d)s+=exp(-p*rho*(t*t-(x-x0)*(x-x0))/2)*d*d;best=max(best,s);}return best;};
 puts("5(b) link kernel, c=1, rho=4, a=2");{double rho=4,a=2,T=30;double g1=geom(rho,a,.5),g2=geom(rho,a,1);
 for(double V:{-0.25,-0.3,-0.4,-0.6,0.3,0.6,3.0,6.0}){double q=fabs(V)*g1,A=sqrt(V*V*g2/rho);double bd=(q+A<1)?1/((1-q)*(1-q)-A*A):INFINITY;
  vector<double>s(6),n(6);int runs=3000;for(int r=0;r<runs;r++){int N=poisson_distribution<int>(rho*a*T)(rng);vector<array<double,2>>p(N);for(auto&z:p)z={U(rng)*T,(U(rng)-.5)*a};sort(p.begin(),p.end());p.insert(p.begin(),{0,0});vector<double>f(N+1);
   for(int i=1;i<=N;i++){double L=-1e9,R=1e9;double S=0;/* links: scan back in time */double x=p[i][1],t=p[i][0];vector<int>lk;for(int j=i-1;j>=0;j--){double dt=t-p[j][0],dx=p[j][1]-x;if(dt>a+30)break;if(fabs(dx)>=dt)continue;bool ok=true;for(int l:lk){if(p[l][0]-p[j][0]>fabs(p[l][1]-p[j][1])){ok=false;break;}}if(!ok)continue;lk.push_back(j);S+=j==0?1.0:-V/rho*f[j];}
     f[i]=S;int b=min(5,(int)(t/5));s[b]+=S*S;n[b]++;}}
  printf("V=%5.2f q=%.3f A=%.3f bound=%8.3f  E G^2 by time bin:",V,q,A,bd);for(int b=0;b<6;b++)printf(" %.3g",s[b]/n[b]);puts("");}}
 puts("5(c) K=1/2, a=1: E phi^2 at bins of T=20/8, thin-box prediction rate mu((1-g)^2-1), g=V/(2rho)");
 for(double a:{0.02,1.0})for(double g:{-.1,0.5,1.5,1.9,2.1,2.5}){double mu=2,rho=mu/a,V=2*rho*g,T=8;int nb=8;vector<double>s(nb);int runs=200000;for(int r=0;r<runs;r++){int N=poisson_distribution<int>(mu*T)(rng);vector<array<double,2>>p(N);for(auto&z:p)z={U(rng)*T,(U(rng)-.5)*a};for(int b=1;b<=nb;b++)p.push_back({T*b/nb,0});sort(p.begin(),p.end());vector<double>f(p.size());int bb=0;for(size_t i=0;i<p.size();i++){double S=1;for(int j=(int)i-1;j>=0;j--)if(p[i][0]-p[j][0]>fabs(p[i][1]-p[j][1]))S-=V/(2*rho)*f[j];
    f[i]=S;if(p[i][1]==0){s[bb++]+=S*S;f[i]=0;}}}
   printf("a=%.2f g=%.1f thin rate %+.2f; ln E phi^2 /t:",a,g,mu*((1-g)*(1-g)-1));for(int b=0;b<nb;b++)printf(" %+.2f",log(s[b]/runs)/(T*(b+1)/nb));puts("");}
}
