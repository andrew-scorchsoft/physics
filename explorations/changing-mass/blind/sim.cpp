// D=2 Poisson sprinkling in a diamond of proper time tau, density rho; two-valued mu (a or b).
// Rules: chain (iterated), fr (frozen at x, exact for all mu), m0 (Born series round fixed m0), e (label multiset rule).
// usage: sim rho tau a b background nsamp seed
#include <bits/stdc++.h>
using namespace std; typedef double D;
int main(int c,char**v){D rho=atof(v[1]),tau=atof(v[2]),a=atof(v[3]),b=atof(v[4]);string bg=v[5];long S=atol(v[6]);mt19937_64 r(atol(v[7]));
 uniform_real_distribution<D>U(0,1);D V=tau*tau/2;poisson_distribution<int>P(rho*V);D m0=(a+b)/2;
 auto isb=[&](D u,D w)->int{D t=(u+w)/2,x=(u-w)/2; if(bg=="const")return 1; if(bg=="iid")return U(r)<.5; if(bg=="space")return t>tau/2;
  if(bg=="time")return x>0; if(bg=="null")return u>tau/2; if(bg=="nullstripes")return ((int)floor(u/1.0))&1; if(bg=="layers3")return ((int)floor(4*t/tau))&1;
  if(bg=="tstripes")return ((int)floor(t/1.0))&1; if(bg=="curvy")return t>tau/2+0.1*tau*sin(6.28*x/tau*2)*0.5; exit(1);};
 int NM=(int)(rho*V+12*sqrt(rho*V)+30);
 auto lag=[&](D s){vector<D>L(NM+2);L[0]=1;L[1]=1-s;for(int n=1;n<=NM;n++)L[n+1]=((2*n+1-s)*L[n]-n*L[n-1])/(n+1);return L;};
 vector<D>La=lag(a/2/rho),Lb=lag(b/2/rho),L0=lag(m0/2/rho);
 const int R=4;vector<D>m1(R),m2(R),m4(R);D d1=0,d2=0;
 for(long q=0;q<S;q++){int n=P(r);vector<array<D,2>>p(n);for(auto&z:p)z={U(r)*tau,U(r)*tau};sort(p.begin(),p.end());
  vector<int>rk(n),o(n);iota(o.begin(),o.end(),0);sort(o.begin(),o.end(),[&](int i,int j){return p[i][1]<p[j][1];});for(int i=0;i<n;i++)rk[o[i]]=i;
  vector<int>B(n+1);for(int i=0;i<n;i++)B[i]=isb(p[i][0],p[i][1]);
  // top point x: label = value at the corner (frozen rule uses it)
  {D e=1e-9;B[n]=bg=="iid"?(U(r)<.5):isb(tau*(1-e),tau*(1-e));}
  // C[i][j]= # points with index<i and v-rank<j
  vector<vector<int>>C(n+1,vector<int>(n+1));for(int i=0;i<n;i++)for(int j=0;j<=n;j++)C[i+1][j]=C[i][j]+(rk[i]<j);
  vector<D>kc(n+1),kf(n+1),k0(n+1);
  for(int i=0;i<=n;i++){int ri=i<n?rk[i]:n;int N=C[i][ri];vector<D>&L=B[i]?Lb:La;D mi=B[i]?b:a;D sc=0,sf=0,s0=0;
   for(int j=0;j<i;j++)if(rk[j]<ri){D mj=B[j]?b:a;int M=C[i][ri]-C[j+1][ri]-C[i][rk[j]+1]+C[j+1][rk[j]+1];
     sc+=mj*kc[j];if(B[j]!=B[i])sf+=(mj-mi)*L[M]*kf[j];s0+=(mj-m0)*L0[M]*k0[j];}
   kc[i]=.5-.5/rho*sc;kf[i]=.5*L[N]-.5/rho*sf;k0[i]=.5*L0[N]-.5/rho*s0;}
  // e rule: 1/2 sum_k (-1/2rho)^k e_k/k!  (long double, only trust for moderate n)
  int nb=0;for(int i=0;i<n;i++)nb+=B[i];long double sum=0;{vector<long double>e(n+1,0);e[0]=1;for(int i=0;i<n;i++){long double s=(B[i]?b:a)/2/rho;for(int k=min(i+1,120);k>0;k--)e[k]-=s*e[k-1]/k;}for(int k=0;k<=min(n,120);k++)sum+=e[k];}
  D K[4]={kc[n],kf[n],k0[n],(D)(.5L*sum)};for(int k=0;k<R;k++){m1[k]+=K[k];m2[k]+=K[k]*K[k];m4[k]+=pow(K[k],4);}
 }
 // PDE for G with the deterministic background
 D G=NAN;if(bg!="iid"){int M=3000;D h=tau/M;vector<D>f(M+1,.5),g(M+1);for(int i=0;i<M;i++){g[0]=.5;for(int j=0;j<M;j++){D mu=isb((i+.5)*h,(j+.5)*h)?b:a;g[j+1]=g[j]+f[j+1]-f[j]-mu*h*h/4*.5*(g[j]+f[j+1]);}swap(f,g);}G=f[M];}
 else G=.5*j0(sqrt(m0)*tau);
 printf("%-11s tau=%5.1f G=%+.5f |",bg.c_str(),tau,G);const char*nm[]={"chain","fr","m0","e"};
 for(int k=0;k<R;k++){m1[k]/=S;m2[k]/=S;m4[k]/=S;printf(" %s mean %+.4f(%.4f) K2 %.4g(%.2g) |",nm[k],m1[k],sqrt((m2[k]-m1[k]*m1[k])/S),m2[k],sqrt(max(0.,m4[k]-m2[k]*m2[k])/S));}puts("");}
