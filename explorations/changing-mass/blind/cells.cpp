// Cell model: mu = m2 + A*xi_c*phi_c(z), xi_c=+-1 independent, square cells of side l in (u,v) (area l^2/2), phi = (4 s(1-s) 4 t(1-t))^2 (C^1 bump).
// Mean Walsh degree <|T|> of G_mu(x,y), from resampling each xi with small probability p: 1 - E[G G']/E[G^2] = p*<|T|> + O(p^2).
#include <bits/stdc++.h>
using namespace std; typedef double D;
int main(int c,char**v){D l=atof(v[1]),A=atof(v[2]),tau=atof(v[3]);long S=atol(v[4]);D p=atof(v[5]);int k=16;D h=l/k;int C=ceil(tau/l),M=(int)round(tau/h);mt19937_64 r(5);uniform_real_distribution<D>U(0,1);
 vector<D>b(k);for(int i=0;i<k;i++){D s=(i+.5)/k;b[i]=pow(4*s*(1-s),2);}
 auto G=[&](vector<int>&x){vector<D>f(M+1,.5),g(M+1);for(int i=0;i<M;i++){g[0]=.5;for(int j=0;j<M;j++)g[j+1]=g[j]+f[j+1]-f[j]-(1+A*x[(i/k)*C+j/k]*b[i%k]*b[j%k])*h*h/8*(g[j]+f[j+1]);swap(f,g);}return f[M];};
 D gg=0,d=0,d2=0;for(long q=0;q<S;q++){vector<int>x(C*C);for(auto&e:x)e=r()&1?1:-1;auto y=x;for(auto&e:y)if(U(r)<p)e=r()&1?1:-1;D a=G(x),e=G(y);gg+=(a*a+e*e)/2;D t=(a-e)*(a-e)/2;d+=t;d2+=t*t;}
 printf("cell side %.1f A=%.2f tau=%5.0f: E G^2=%.4g (constant mass %.3g)  mean degree %.3f (%.3f)\n",l,A,tau,gg/S,.25*pow(j0(tau),2),d/gg/p,sqrt(d2/S-d/S*d/S)/sqrt(S)/(gg/S)/p);}
