// Frozen rule K_fr and chain rule for continuously varying mu. usage: sim2 rho tau a b kind L nsamp seed ; ramp: a->b over whole tau; osc: period L; tanh: width L
#include <bits/stdc++.h>
using namespace std; typedef double D;
int main(int c,char**v){D rho=atof(v[1]),tau=atof(v[2]),a=atof(v[3]),b=atof(v[4]);string k=v[5];D Lc=atof(v[6]);long S=atol(v[7]);mt19937_64 r(atol(v[8]));
 uniform_real_distribution<D>U(0,1);poisson_distribution<int>P(rho*tau*tau/2);
 auto mu=[&](D u,D w){D t=(u+w)/2;if(k=="ramp")return a+(b-a)*t/tau;if(k=="osc")return (a+b)/2+(b-a)/2*sin(2*M_PI*t/Lc);return (a+b)/2+(b-a)/2*tanh((t-tau/2)/Lc);};
 D f1=0,f2=0,f4=0,c1=0,c2=0;
 for(long q=0;q<S;q++){int n=P(r);vector<array<D,2>>p(n);for(auto&z:p)z={U(r)*tau,U(r)*tau};sort(p.begin(),p.end());vector<int>rk(n+1),o(n);iota(o.begin(),o.end(),0);sort(o.begin(),o.end(),[&](int i,int j){return p[i][1]<p[j][1];});for(int i=0;i<n;i++)rk[o[i]]=i;rk[n]=n;
  vector<D>m(n+1);for(int i=0;i<n;i++)m[i]=mu(p[i][0],p[i][1]);m[n]=mu(tau,tau);
  vector<vector<int>>C(n+1,vector<int>(n+1));for(int i=0;i<n;i++)for(int j=0;j<=n;j++)C[i+1][j]=C[i][j]+(rk[i]<j);
  vector<D>kf(n+1),kc(n+1),L(n+2);
  for(int i=0;i<=n;i++){int ri=rk[i],N=C[i][ri];D s=m[i]/2/rho;L[0]=1;L[1]=1-s;for(int z=1;z<N;z++)L[z+1]=((2*z+1-s)*L[z]-z*L[z-1])/(z+1);
   D x=0,y=0;for(int j=0;j<i;j++)if(rk[j]<ri){int M=C[i][ri]-C[j+1][ri]-C[i][rk[j]+1]+C[j+1][rk[j]+1];x+=(m[j]-m[i])*L[M]*kf[j];y+=m[j]*kc[j];}
   kf[i]=.5*L[N]-.5/rho*x;kc[i]=.5-.5/rho*y;}
  D K=kf[n];f1+=K;f2+=K*K;f4+=K*K*K*K;c1+=kc[n];c2+=kc[n]*kc[n];}
 f1/=S;f2/=S;f4/=S;c1/=S;c2/=S;int M=3000;D h=tau/M;vector<D>f(M+1,.5),g(M+1);for(int i=0;i<M;i++){g[0]=.5;for(int j=0;j<M;j++)g[j+1]=g[j]+f[j+1]-f[j]-mu((i+.5)*h,(j+.5)*h)*h*h/8*(g[j]+f[j+1]);swap(f,g);}
 printf("%s L=%.0f tau=%4.0f G=%+.4f | fr mean %+.4f(%.4f) K2 %.4g(%.2g) | chain mean %+.3f(%.3f) K2 %.4g\n",k.c_str(),Lc,tau,f[M],f1,sqrt((f2-f1*f1)/S),f2,sqrt((f4-f2*f2)/S),c1,sqrt((c2-c1*c1)/S),c2);}
