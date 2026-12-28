// Averaged (Rao-Blackwell) unbiased rule for a TIMELIKE step (class: a on the left, b on the right of any timelike curve).
// Knows positions. Statistic: staircase corners of each label's hull + number n of the rest, which are uniform in the hulls.
// K_RB = E[chain rule | statistic] = fixed-n coefficient of a wave equation with point masses at corners and uniform density in hulls.
// usage: rb rho tau a b nsamp seed cellsPerLength
#include <bits/stdc++.h>
using namespace std; typedef double D; typedef complex<double> Z;
int main(int c,char**v){D rho=atof(v[1]),tau=atof(v[2]),a=atof(v[3]),b=atof(v[4]);long S=atol(v[5]);mt19937_64 r(atol(v[6]));int M=(int)(tau*atof(v[7]));D h=tau/M;
 uniform_real_distribution<D>U(0,1);poisson_distribution<int>P(rho*tau*tau/2);
 D m1=0,m2=0,m4=0,mx=0;
 for(long q=0;q<S;q++){int n=P(r);
  // grid resolution of hulls: for u-column i: bh[i]=max v of b-points with u<=u_i (region v<=bh); ah[i]=min v of a-points with u>=u_i
  vector<array<D,2>>B,A;for(int i=0;i<n;i++){D u=U(r)*tau,w=U(r)*tau;(u>w?B:A).push_back({u,w});}
  sort(B.begin(),B.end());sort(A.begin(),A.end());
  vector<array<D,3>>E;D hi=-1;int in=0;for(auto&p:B)if(p[1]>hi){hi=p[1];E.push_back({p[0],p[1],b});}else in++;
  D lo=1e9;for(int i=(int)A.size()-1;i>=0;i--)if(A[i][1]<lo){lo=A[i][1];E.push_back({A[i][0],A[i][1],a});}else in++;
  vector<D>bh(M,-1),ah(M,1e9);{size_t k=0;D x=-1;for(int i=0;i<M;i++){while(k<B.size()&&B[k][0]<=(i+.5)*h)x=max(x,B[k++][1]);bh[i]=x;}int l=A.size()-1;x=1e9;for(int i=M-1;i>=0;i--){while(l>=0&&A[l][0]>=(i+.5)*h)x=min(x,A[l--][1]);ah[i]=x;}}
  long cnt=0;for(int i=0;i<M;i++)for(int j=0;j<M;j++){D w=(j+.5)*h;cnt+=(w<=bh[i])||(w>=ah[i]);}
  vector<vector<pair<int,D>>>pm(M);for(auto&e:E)pm[min(M-1,(int)(e[0]/h))].push_back({min(M-1,(int)(e[1]/h)),e[2]/rho});
  auto F=[&](Z lam){vector<Z>f(M+1,.5),g(M+1);vector<D>dm(M);for(int i=0;i<M;i++){fill(dm.begin(),dm.end(),0.);for(auto&e:pm[i])dm[e.first]+=e.second;Z d=lam/(D)max(1L,cnt)/rho;g[0]=.5;Z db=d*b,da=d*a;D y=bh[i]/h-.5,z=ah[i]/h-.5;
    for(int j=0;j<M;j++){Z m=dm[j];if(j<=y)m+=db;else if(j>=z)m+=da;g[j+1]=g[j]+f[j+1]-f[j]-.25*m*(g[j]+f[j+1]);}swap(f,g);}return f[M];};
  D K;if(in<20){// exact small-n: use more angles
    int A0=64;Z s=0;D R=max(in,1);for(int k=0;k<A0;k++){Z l=polar(R,2*M_PI*(k+.5)/A0);s+=exp(l-(D)in*log(l)+lgamma(in+1.))*F(l);}K=s.real()/A0;}
  else{D w=6.5/sqrt((D)in);int A0=14;D dt=w/A0,s=0;D st=lgamma(in+1.);for(int k=0;k<A0;k++){D th=(k+.5)*dt;Z l=polar((D)in,th);s+=(exp(l-(D)in*log(l)+st)*F(l)).real();}K=s*dt/M_PI;}
  m1+=K;m2+=K*K;m4+=K*K*K*K;mx=max(mx,fabs(K));}
 m1/=S;m2/=S;m4/=S;vector<D>f(M+1,.5),g(M+1);for(int i=0;i<M;i++){g[0]=.5;for(int j=0;j<M;j++){D mu=i>j?b:i<j?a:(a+b)/2;g[j+1]=g[j]+f[j+1]-f[j]-mu*h*h/8*(g[j]+f[j+1]);}swap(f,g);}
 printf("tau=%5.1f G=%+.5f  K_RB mean %+.5f(%.5f)  K2 %.5g(%.2g) var %.5g max|K| %.3f  n=%ld\n",tau,f[M],m1,sqrt((m2-m1*m1)/S),m2,sqrt((m4-m2*m2)/S),m2-m1*m1,mx,S);}
