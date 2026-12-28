// Order-only (left/right known) version of the averaged rule for a timelike step: average an exact order-only rule (K_m0)
// over all rearrangements of the non-corner points that keep every u-rank, v-rank and the two hulls. E K^2 from two independent averages.
#include <bits/stdc++.h>
using namespace std; typedef double D;
int main(int c,char**v){D rho=1,tau=atof(v[1]),a=.5,b=1.5,m0=1;long S=atol(v[2]);int R=atoi(v[3]);mt19937_64 r(atol(v[4]));uniform_real_distribution<D>U(0,1);poisson_distribution<int>P(rho*tau*tau/2);
 vector<D>L(5000);L[0]=1;D s=m0/2/rho;L[1]=1-s;for(int n=1;n<4999;n++)L[n+1]=((2*n+1-s)*L[n]-n*L[n-1])/(n+1);
 D m1=0,m2=0,w2=0,raw=0,p4=0;
 for(long q=0;q<S;q++){int n=P(r);vector<D>u(n),w(n);vector<int>cor(n);for(int i=0;i<n;i++){u[i]=U(r)*tau;}sort(u.begin(),u.end());for(auto&x:w)x=U(r)*tau;
  vector<int>lab(n);for(int i=0;i<n;i++)lab[i]=u[i]>w[i];
  D hi=-1;for(int i=0;i<n;i++)if(lab[i]&&w[i]>hi){hi=w[i];cor[i]=1;}D lo=1e9;for(int i=n-1;i>=0;i--)if(!lab[i]&&w[i]<lo){lo=w[i];cor[i]=1;}
  vector<D>bh(n),ah(n);D x=-1;for(int i=0;i<n;i++){if(lab[i]&&cor[i])x=max(x,w[i]);bh[i]=x;}x=1e9;for(int i=n-1;i>=0;i--){if(!lab[i]&&cor[i])x=min(x,w[i]);ah[i]=x;}
  vector<int>in;for(int i=0;i<n;i++)if(!cor[i])in.push_back(i);
  auto val=[&](vector<D>&y){vector<int>o(n),rk(n+1);iota(o.begin(),o.end(),0);sort(o.begin(),o.end(),[&](int i,int j){return y[i]<y[j];});for(int i=0;i<n;i++)rk[o[i]]=i;rk[n]=n;
   static vector<int>C;int W=n+1;C.assign(W*W,0);for(int i=0;i<n;i++)for(int j=0;j<=n;j++)C[(i+1)*W+j]=C[i*W+j]+(rk[i]<j);
   vector<D>k(n+1),mm(n);for(int i=0;i<n;i++)mm[i]=((cor[i]?lab[i]:(y[i]<=bh[i]))?b:a)-m0;
   for(int i=0;i<=n;i++){int ri=rk[i];D s0=0;for(int j=0;j<i;j++)if(rk[j]<ri)s0+=mm[j]*k[j]*L[C[i*W+ri]-C[(j+1)*W+ri]-C[i*W+rk[j]+1]+C[(j+1)*W+rk[j]+1]];k[i]=.5*L[C[i*W+ri]]-.5/rho*s0;}return k[n];};
  D av[2];for(int h=0;h<2;h++){vector<D>y=w;int I=in.size();auto sweep=[&](int z){if(I>1)for(int k=0;k<z*I;k++){int i=in[r()%I],j=in[r()%I];if(i==j)continue;auto ok=[&](int t,D e){return e<=bh[t]||e>=ah[t];};if(ok(i,y[j])&&ok(j,y[i]))swap(y[i],y[j]);}};
    sweep(20);D t=0;for(int k=0;k<R;k++){sweep(3);t+=val(y);}av[h]=t/R;}
  D K0=val(w);raw+=K0*K0;m1+=(av[0]+av[1])/2;m2+=av[0]*av[1];p4+=pow(av[0]*av[1],2);}
 printf("tau=%.0f order-only averaged rule: mean %+.4f(%.4f), K2 %.4g(%.2g); unaveraged K_m0 K2 %.4g; n=%ld x 2 x %d\n",tau,m1/S,sqrt(m2/S/S),m2/S,sqrt(p4/S/S),raw/S,S,R);}
