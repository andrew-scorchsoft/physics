// Static charged boson star, proper-distance form. y=(r,h,k,psi,chi,A,P,lnn), '=d/dl
// h=r'(so N=h^2), k=n'/n, chi=psi', A=(omega-eV)/n, P=r^2 V_r/sigma, n=sqrt(N)sigma
#pragma once
#include <cmath>
#include <cstdio>
#include <vector>
#include <quadmath.h>
#include <algorithm>
typedef __float128 Q;
inline Q EXP(Q x){return expq(x);} inline double EXP(double x){return std::exp(x);} inline long double EXP(long double x){return expl(x);}
inline Q SQRT(Q x){return sqrtq(x);} inline double SQRT(double x){return std::sqrt(x);} inline long double SQRT(long double x){return sqrtl(x);}
inline Q ABS(Q x){return fabsq(x);} inline double ABS(double x){return std::fabs(x);} inline long double ABS(long double x){return fabsl(x);}
inline Q POW(Q x,Q y){return powq(x,y);} inline double POW(double x,double y){return std::pow(x,y);} inline long double POW(long double x,long double y){return powl(x,y);}
inline Q LOG(Q x){return logq(x);} inline double LOG(double x){return std::log(x);} inline long double LOG(long double x){return logl(x);}
const int NV=8;
template<class T> struct Par{T e,al,Lam;};
template<class T> void rhs(const T*y,T*f,const Par<T>&p){
  T r=y[0],h=y[1],k=y[2],s=y[3],c=y[4],A=y[5],P=y[6];
  T ir=1/r, s2=s*s, ex=EXP(-s2), U=1-ex, E=P*ir*ir, a2=A*A*s2, c2=c*c, E2=E*E/2;
  f[0]=h;
  T hp=(1-h*h)*ir/2-r*p.Lam/2-p.al*r*(U+a2+c2+E2);
  f[1]=hp;
  f[2]=-k*k-hp*ir-k*h*ir-p.Lam+2*p.al*(a2-c2-U+E2);
  f[3]=c;
  f[4]=-(2*h*ir+k)*c-A*A*s+ex*s;
  f[5]=-p.e*E-k*A;
  f[6]=-2*p.e*r*r*A*s2;
  f[7]=k;
}
// power series about the centre by Picard iteration, even series in t=l^2, NO terms
const int NO=16;
template<class T> struct Ser{T c[NO]; Ser(){for(int i=0;i<NO;i++)c[i]=0;}
  Ser operator*(const Ser&b)const{Ser r;for(int i=0;i<NO;i++)for(int j=0;i+j<NO;j++)r.c[i+j]+=c[i]*b.c[j];return r;}
  Ser operator+(const Ser&b)const{Ser r;for(int i=0;i<NO;i++)r.c[i]=c[i]+b.c[i];return r;}
  Ser operator-(const Ser&b)const{Ser r;for(int i=0;i<NO;i++)r.c[i]=c[i]-b.c[i];return r;}
  Ser operator*(T a)const{Ser r;for(int i=0;i<NO;i++)r.c[i]=c[i]*a;return r;}
  Ser up()const{Ser r;for(int i=1;i<NO;i++)r.c[i]=c[i-1];return r;}   // times t
  Ser integ(int p,T s)const{Ser r;for(int i=0;i<NO;i++)r.c[i]=s*c[i]/(2*i+p+1);return r;} // int l^p f = l^{p+1} r
  T at(T t)const{T v=0;for(int i=NO-1;i>=0;i--)v=v*t+c[i];return v;}
};
template<class T> Ser<T> inv(const Ser<T>&a){Ser<T> r;r.c[0]=1/a.c[0];for(int i=1;i<NO;i++){T v=0;for(int j=1;j<=i;j++)v+=a.c[j]*r.c[i-j];r.c[i]=-v*r.c[0];}return r;}
template<class T> Ser<T> sq(const Ser<T>&a){Ser<T> r;r.c[0]=SQRT(a.c[0]);for(int i=1;i<NO;i++){T v=a.c[i];for(int j=1;j<i;j++)v-=r.c[j]*r.c[i-j];r.c[i]=v/(2*r.c[0]);}return r;}
template<class T> Ser<T> ex(const Ser<T>&a){Ser<T> r;r.c[0]=EXP(a.c[0]);for(int i=1;i<NO;i++){T v=0;for(int j=1;j<=i;j++)v+=j*a.c[j]*r.c[i-j];r.c[i]=v/i;}return r;}
template<class T> void start(T s0,T A0,T l,T*y,const Par<T>&p){
  typedef Ser<T> S; S one;one.c[0]=1; S rho=one,h=one,c,Pp,ka,psi,A,n=one,ln; psi.c[0]=s0;A.c[0]=A0;
  for(int it=0;it<NO+3;it++){
    S s2=psi*psi, E=ex(s2*T(-1)), U=one-E, a2=A*A*s2, c2=(c*c).up(), r2=rho*rho, ir=inv(rho), El=Pp*ir*ir; // field=l*El
    S E2=(El*El).up()*T(0.5);
    S dens=U+a2+c2+E2, pr=a2+c2-U-E2;
    S mu=(h*r2*(one*(p.Lam/2)+dens*p.al)).integ(2,T(1)); // m=l^3 mu
    S h2=one-(mu*ir).up()*T(2);
    S q=mu*ir*ir*ir; // (1-h^2)/(2r^2)=m/r^3
    S kn=(q*T(2)-one*p.Lam+pr*(2*p.al))*rho*inv(h)*T(0.5); // k=l*kn
    S cn=(r2*n*(E-A*A)*psi).integ(2,T(1))*inv(r2*n);
    S Pn=(r2*A*s2).integ(2,-2*p.e);
    S W=(n*El).integ(1,-p.e).up(); W.c[0]+=A0; // W=A0-e int n E
    ln=kn.integ(1,T(1)).up(); S nn=ex(ln);
    S psn=c.integ(1,T(1)).up(); psn.c[0]+=s0;
    A=W*inv(nn); h=sq(h2); rho=h.integ(0,T(1)); c=cn;Pp=Pn;ka=kn;n=nn;psi=psn;
  }
  T t=l*l; y[0]=l*rho.at(t);y[1]=h.at(t);y[2]=l*ka.at(t);y[3]=psi.at(t);y[4]=l*c.at(t);y[5]=A.at(t);y[6]=l*t*Pp.at(t);y[7]=ln.at(t);
}
// GBS extrapolation step (modified midpoint, Neville in h^2), fixed column K, adaptive step
template<class T> struct GBS{
  int K; T tol; long nrhs=0;
  GBS(int K_,T t):K(K_),tol(t){}
  bool step(T*y,T H,T*yo,T&err,const Par<T>&p){
    static thread_local T tab[20][20][NV];
    T f0[NV]; rhs(y,f0,p);nrhs++;
    for(int j=0;j<=K;j++){
      int n=2*(j+1); T h=H/n; T a[NV],b[NV],f[NV];
      for(int i=0;i<NV;i++){a[i]=y[i];b[i]=y[i]+h*f0[i];}
      for(int m=1;m<n;m++){rhs(b,f,p);nrhs++;for(int i=0;i<NV;i++){T t=a[i]+2*h*f[i];a[i]=b[i];b[i]=t;}}
      rhs(b,f,p);nrhs++;
      for(int i=0;i<NV;i++)tab[j][0][i]=(a[i]+b[i]+h*f[i])/2;
      for(int q=1;q<=j;q++){T ra=T(j+1)/T(j+1-q);T d=ra*ra-1;
        for(int i=0;i<NV;i++)tab[j][q][i]=tab[j][q-1][i]+(tab[j][q-1][i]-tab[j-1][q-1][i])/d;}
    }
    err=0;
    for(int i=0;i<NV;i++){yo[i]=tab[K][K][i];T d=ABS(tab[K][K][i]-tab[K][K-1][i]);
      T sc=(i==3||i==4)?ABS(yo[3])+ABS(yo[4])+T(1e-60):ABS(yo[i])+T(1e-3);
      if(i==0) sc=ABS(yo[0]); else if(i!=3&&i!=4) sc=ABS(yo[i])+1;
      d/=sc; if(!(d<=err))err=d;}
    return !(err!=err);
  }
};
template<class T> T dval(T x){return x;}

// Second integrator: implicit Gauss-Legendre collocation, GS stages (order 2*GS), step-doubling error control
const int GS=8;
template<class T> struct GL{
  T tol; T c[GS],b[GS],a[GS][GS]; long nrhs=0; int K=0;
  GL(int,T t):tol(t){
    for(int i=0;i<GS;i++){ T x=T(cos(M_PI*(i+0.75)/(GS+0.5))); T dp=0; for(int it=0;it<12;it++){T p0=1,p1=x;for(int n=2;n<=GS;n++){T p2=((2*n-1)*x*p1-(n-1)*p0)/n;p0=p1;p1=p2;} dp=GS*(x*p1-p0)/(x*x-1); x-=p1/dp;} c[i]=(1-x)/2; b[i]=1/((1-x*x)*dp*dp); }
    // a_ij=int_0^{c_i} l_j : use Gauss quadrature on [0,c_i] (exact)
    for(int i=0;i<GS;i++)for(int j=0;j<GS;j++){T v=0;for(int q=0;q<GS;q++){T x=c[i]*c[q],l=1;for(int m=0;m<GS;m++)if(m!=j)l*=(x-c[m])/(c[j]-c[m]);v+=b[q]*l;}a[i][j]=v*c[i];}
  }
  bool one(const T*y,T H,T*yo,const Par<T>&p){
    T k[GS][NV],f0[NV]; rhs(y,f0,p); for(int i=0;i<GS;i++)for(int v=0;v<NV;v++)k[i][v]=f0[v];
    T last=1e30; for(int it=0;it<120;it++){ T d=0; for(int i=0;i<GS;i++){T Y[NV];for(int v=0;v<NV;v++){T s=0;for(int j=0;j<GS;j++)s+=a[i][j]*k[j][v];Y[v]=y[v]+H*s;} T g[NV];rhs(Y,g,p);nrhs++;for(int v=0;v<NV;v++){T e=ABS(g[v]-k[i][v])*H;if(!(e<=d))d=e;k[i][v]=g[v];}}
      if(d!=d||d>1e6)return false; if(d<tol*T(0.001)||(d>=last&&d<tol*10))break; last=d; if(it==119)return false;}
    for(int v=0;v<NV;v++){T s=0;for(int j=0;j<GS;j++)s+=b[j]*k[j][v];yo[v]=y[v]+H*s;} return true; }
  bool step(T*y,T H,T*yo,T&err,const Par<T>&p){ T y1[NV],ym[NV]; if(!one(y,H,y1,p)||!one(y,H/2,ym,p)||!one(ym,H/2,yo,p))return false; err=0;
    for(int i=0;i<NV;i++){T d=ABS(yo[i]-y1[i]);T sc=(i==3||i==4)?ABS(yo[3])+ABS(yo[4])+T(1e-60):ABS(yo[i])+(i==0?0:1); d/=sc;if(!(d<=err))err=d;} return !(err!=err);}
};
