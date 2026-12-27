// Check E D_Z phi(x) = eps^{n+1} P_Z(0,x), n=1,2, b=(-2,1): simulation of the sprinkling vs the integral formula
#include <bits/stdc++.h>
#include "hc.h"
using namespace std; typedef array<double,4> P; const double c0=M_PI/24;
mt19937_64 rg; double U01(){return uniform_real_distribution<double>(0,1)(rg);}
double sq(const P&a,const P&b){double t=b[0]-a[0];return t*t-(b[1]-a[1])*(b[1]-a[1])-(b[2]-a[2])*(b[2]-a[2])-(b[3]-a[3])*(b[3]-a[3]);}
bool lt(const P&a,const P&b){return b[0]>a[0]&&sq(a,b)>0;}
double V(const P&a,const P&b){double s=sq(a,b);return c0*s*s;}
double hf(double v){double r=0;for(int i=59;i>=0;i--)r=r*v+HC[i];return r;}
// f=(-2+V)e^-V ; f'=(3-V)e^-V ; f''=(-4+V)e^-V
double fd(int s,double v){return (s==0?-2+v:s==1?3-v:-4+v)*exp(-v);}
P unif(double T){P p;do{p={U01()*T,(2*U01()-1)*T/2,(2*U01()-1)*T/2,(2*U01()-1)*T/2};}while(!(lt({0,0,0,0},p)&&lt(p,{T,0,0,0})));return p;}
int main(int c,char**v){double T=atof(v[1]);double eps=atof(v[2]);int n=atoi(v[3]);long M=atol(v[4]);rg.seed(atoi(v[5]));double sh=atof(v[6]);
 P o={0,0,0,0},x={T,0,0,0}; vector<P>Z; if(n==1)Z={{T*0.45,sh*T,0,0}}; else Z={{T*0.3,sh*T,0,0},{T*0.65,0,sh*T,0}};
 double Vx=V(o,x); poisson_distribution<int> poi(Vx/eps);
 auto U=[&](int k){return eps*(-2*pow(1-eps,k)+(k>0?k*eps*pow(1-eps,k-1):0));}; vector<double>Ut(400);for(int k=0;k<400;k++)Ut[k]=U(k);
 double s=0,s2=0,q=0; 
 for(long m=0;m<M;m++){int N=poi(rg);vector<P>e(N);for(auto&p:e)p=unif(T);
  auto phi=[&](int mask){vector<P>w=e;for(int i=0;i<n;i++)if(mask>>i&1)w.push_back(Z[i]);w.push_back(o);w.push_back(x);sort(w.begin(),w.end());int K=w.size();vector<double>ph(K,0);ph[0]=1;
   vector<vector<char>>r(K,vector<char>(K));for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)r[i][j]=lt(w[i],w[j]);
   for(int j=1;j<K;j++)for(int i=0;i<j;i++)if(r[i][j]){int k=0;for(int l=i+1;l<j;l++)k+=r[i][l]&&r[l][j];ph[j]+=Ut[k]*ph[i];}return ph[K-1];};
  double f0=phi(0);double d=n==1?phi(1)-f0:phi(3)-phi(1)-phi(2)+f0;s+=d;s2+=d*d;q+=f0*f0;}
 double sc=pow(eps,-(n+1));printf("SIM eps=%.2f n=%d: E D_Z phi/eps^{n+1} = %.4f +- %.4f   (E phi^2 = %.4f)\n",eps,n,s/M*sc,sqrt((s2/M-s*s/M/M)/M)*sc,q/M);
 // formula: G=delta+h; sample y uniform in J(a,b) via rejection from J(0,x)
 long K=3000000; double lead=1,byp=0; vector<double>acc(8,0); double a1=0,a2=0;
 auto H=[&](const P&a,const P&b){return hf(V(a,b));};
 for(long m=0;m<K;m++){P p=unif(T),r=unif(T),u=unif(T),w2=unif(T);double t=0;
  if(n==1){const P&z=Z[0];bool A=lt(p,z),B=lt(z,r);
   t=H(o,z)*H(z,x)+fd(1,Vx)+(A?Vx*H(o,p)*fd(1,V(p,x)):0)+(B?Vx*fd(1,V(o,r))*H(r,x):0)+(A&&B?Vx*Vx*H(o,p)*fd(1,V(p,r))*H(r,x):0);}
  else{const P&z=Z[0],&y=Z[1];double h1=H(o,z),h2=H(z,y),h3=H(y,x);t=h1*h2*h3;
   // I(a,z,b): one junction
   auto I=[&](const P&a,const P&z,const P&b){bool A=lt(a,p)&&lt(p,z),B=lt(z,r)&&lt(r,b);return fd(1,V(a,b))+(A?Vx*H(a,p)*fd(1,V(p,b)):0)+(B?Vx*fd(1,V(a,r))*H(r,b):0)+(A&&B?Vx*Vx*H(a,p)*fd(1,V(p,r))*H(r,b):0);};
   t+=I(o,z,y)*h3+h1*I(z,y,x);
   {bool A=lt(p,z),B=lt(y,r);t+=fd(2,Vx)+(A?Vx*H(o,p)*fd(2,V(p,x)):0)+(B?Vx*fd(2,V(o,r))*H(r,x):0)+(A&&B?Vx*Vx*H(o,p)*fd(2,V(p,r))*H(r,x):0);}
   // two separate bypasses: L(w) G(w,y') R(y')
   auto L=[&](const P&w){return fd(1,V(o,w))+(lt(p,z)?Vx*H(o,p)*fd(1,V(p,w)):0);};
   auto R=[&](const P&w){return fd(1,V(w,x))+(lt(y,r)?Vx*fd(1,V(w,r))*H(r,x):0);};
   if(lt(z,u)&&lt(u,y)){t+=Vx*L(u)*R(u);if(lt(u,w2)&&lt(w2,y))t+=Vx*Vx*L(u)*H(u,w2)*R(w2);}}
  a1+=t;a2+=t*t;}
 double hh=n==1?H(o,Z[0])*H(Z[0],x):H(o,Z[0])*H(Z[0],Z[1])*H(Z[1],x);
 printf("FORMULA P_Z = %.4f +- %.4f   (product of h alone %.4f)  V(0,x)=%.2f\n",a1/K,sqrt((a2/K-a1/K*a1/K)/K),hh,Vx);}
