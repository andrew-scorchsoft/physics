// Referee's own code. 2D sprinkling, density 1, V=uv (u,v light-cone, so V=tau^2/2).
// K = C(exp(L)-1), C=e^gamma/2, G = K(1+m^2 K)^-1 applied to a unit source at the origin.
// lam=m^2 C.  G = (1/m^2)[1 - R], R=(1-lam+lam e^L)^-1.
// lam!=1: R by partial fractions over the zeros s_k of 1-lam+lam e^s (equal residues), forward
//   substitution for |k|<=KP and a power series in L for the tail.  lam==1: R=e^{-L} in M substeps.
// method 2 (check): R by M-step-free series in long double for small tau.
#include <bits/stdc++.h>
using namespace std; typedef complex<double> cd;
int N; vector<int> ptr,idx;
template<class T> void applyL(const vector<T>&a,vector<T>&b){for(int i=0;i<N;i++){T s=0;for(int j=ptr[i];j<ptr[i+1];j++)s+=a[idx[j]];b[i]=s;}}
int main(int c,char**v){double T=atof(v[1]);int runs=atoi(v[2]);int seed=atoi(v[3]);int check=c>4?atoi(v[4]):0;
 const double g=0.57721566490153286;double C=exp(g)/2;
 double ms[3]={1.0,sqrt(1/C),1.1};mt19937_64 rng(seed);double S=T/sqrt(2.);
 int nb=25;vector<vector<double>> s2(3,vector<double>(nb)),s1=s2;vector<double> cnt(nb);vector<vector<double>> s4=s2;
 for(int r=0;r<runs;r++){poisson_distribution<int>P(S*S);uniform_real_distribution<double>U(0,S);
  int n=P(rng);N=n+1;vector<pair<double,double>>p(n);for(auto&q:p)q={U(rng),U(rng)};sort(p.begin(),p.end());p.insert(p.begin(),{0,0});
  vector<int>o(N),rk(N);iota(o.begin(),o.end(),0);sort(o.begin(),o.end(),[&](int a,int b){return p[a].second<p[b].second;});for(int i=0;i<N;i++)rk[o[i]]=i;
  int Z=1;while(Z<N)Z*=2;vector<int>t(2*Z,-1);auto Q=[&](int l,int h){int m=-1;for(l+=Z,h+=Z;l<h;l/=2,h/=2){if(l&1)m=max(m,t[l++]);if(h&1)m=max(m,t[--h]);}return m;};
  ptr.assign(1,0);idx.clear();for(int i=0;i<N;i++){int lo=0;while(1){int y=Q(lo,rk[i]);if(y<0)break;idx.push_back(y);lo=rk[y]+1;}ptr.push_back(idx.size());int q=rk[i]+Z;while(q){t[q]=max(t[q],i);q/=2;}}
  vector<vector<double>>G(3,vector<double>(N));
  for(int a=0;a<3;a++){double m2=ms[a]*ms[a],lam=m2*C;vector<double>R(N,0.);
   if(a==1){int M=8;R[0]=1;vector<double>x,y(N);for(int q=0;q<M;q++){x=R;for(int k=1;k<60;k++){applyL(x,y);double mx=0;for(int i=0;i<N;i++){x[i]=-y[i]/(M*k);R[i]+=x[i];mx=max(mx,fabs(x[i]));}if(mx<1e-16)break;}}}
   else{ // 1/(1-lam+lam e^s) = c0 + (1/(lam-1)) * sum_k [1/(s-s_k)] symmetric
     int KP=8;double b=1-1/lam;cd s0=log(cd(b,0));double res=1/(lam-1);
     // symmetric sum over conjugate pairs. s_k = Re + i w_k.
     double re=log(fabs(b));vector<double>w;if(b<0)for(int k=0;k<200000;k++)w.push_back((2*k+1)*M_PI);else for(int k=1;k<200000;k++)w.push_back(2*k*M_PI);
     vector<double>co(80,0.);// tail: 1/(s-sk) = -sum_j s^j/sk^{j+1}
     for(size_t k=KP;k<w.size();k++){cd z(re,w[k]),q=1./z;cd pw=q;for(int j=0;j<80;j++){co[j]-=2*pw.real();pw*=q;if(k>200&&j>6)break;}}
     // c0 by value at s=0
     double at0=1.0;double sum0=0;for(int k=0;k<KP;k++)sum0+=2*real(1./(-cd(re,w[k])));if(b>0)sum0+=1/(-re);sum0+=co[0];
     double c0=at0-res*sum0;
     vector<double>x(N,0.),y(N);x[0]=1;for(int i=0;i<N;i++)R[i]=c0*x[i];
     for(int j=0;j<80;j++){double mx=0;for(int i=0;i<N;i++){R[i]+=res*co[j]*x[i];mx=max(mx,fabs(x[i]*co[j]));}if(j>8&&mx<1e-17)break;applyL(x,y);swap(x,y);}
     for(int k=0;k<KP;k++){cd z(re,w[k]),iz=1./z;vector<cd>f(N);for(int i=0;i<N;i++){cd s=0;for(int j=ptr[i];j<ptr[i+1];j++)s+=f[idx[j]];if(i==0)s-=1.;f[i]=s*iz;R[i]+=res*2*f[i].real();}}
     if(b>0){double iz=1/re;vector<double>f(N);for(int i=0;i<N;i++){double s=0;for(int j=ptr[i];j<ptr[i+1];j++)s+=f[idx[j]];if(i==0)s-=1.;f[i]=s*iz;R[i]+=res*f[i];}}
   }
   for(int i=0;i<N;i++)G[a][i]=((i==0)-R[i])/m2;
   if(check){ // direct: recursion coefficients of 1/(1-lam+lam e^s) in __float128
     typedef __float128 Fq;int J=600;vector<Fq>r(J),e(J);e[0]=1;for(int j=1;j<J;j++)e[j]=e[j-1]/j;Fq l=lam;r[0]=1;for(int j=1;j<J;j++){Fq s=0;for(int k=1;k<=j;k++)s-=l*e[k]*r[j-k];r[j]=s;}
     vector<Fq>x(N),y(N),Rq(N);x[0]=1;for(int j=0;j<J;j++){Fq mx=0;for(int i=0;i<N;i++){Rq[i]+=r[j]*x[i];if(x[i]>mx)mx=x[i];}if(mx==0)break;for(int i=0;i<N;i++){Fq s=0;for(int q=ptr[i];q<ptr[i+1];q++)s+=x[idx[q]];y[i]=s;}swap(x,y);}
     double d=0,mm=0;for(int i=0;i<N;i++){d=max(d,fabs(R[i]-(double)Rq[i]));mm=max(mm,fabs((double)Rq[i]));}printf("check m=%.4f N=%d maxdiff %.2e max|R| %.3g\n",ms[a],N,d,mm);}
  }
  for(int i=1;i<N;i++){double tau=sqrt(2*p[i].first*p[i].second);int b=min(nb-1,(int)(tau/T*nb));cnt[b]++;for(int a=0;a<3;a++){double q=G[a][i];s2[a][b]+=q*q;s1[a][b]+=q;s4[a][b]+=q*q*q*q;}}
 }
 printf("T=%g runs=%d; tau  n  | rms, mean, kurt for m=1, 1.0597, 1.1\n",T,runs);
 for(int b=0;b<nb;b++){if(!cnt[b])continue;printf("%7.1f %9.0f",(b+.5)*T/nb,cnt[b]);for(int a=0;a<3;a++)printf(" | %.4e %+.2e %6.1f",sqrt(s2[a][b]/cnt[b]),s1[a][b]/cnt[b],s4[a][b]*cnt[b]/s2[a][b]/s2[a][b]);puts("");}
}
