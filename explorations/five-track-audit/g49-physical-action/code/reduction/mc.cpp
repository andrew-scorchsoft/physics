#include <complex>
#include <vector>
#include <random>
#include <fstream>
#include <iostream>
#include <thread>
#include <cmath>
#include <array>
using namespace std; typedef complex<double> cd; int k,nx,nf,nz; vector<array<int,3>> id; vector<cd> val; vector<vector<cd>> Bm;
static cd lpf(vector<cd>&A,int n){ // returns log Pf (complex)
  cd l=0; auto a=[&](int i,int j)->cd&{return A[i*n+j];};
  for(int p=0;p<n;p+=2){ int b=p+1;double m=0; for(int j=p+1;j<n;j++){double q=norm(a(p,j)); if(q>m){m=q;b=j;}}
    if(m==0) return cd(-1e300,0);
    if(b!=p+1){ for(int j=0;j<n;j++) swap(a(b,j),a(p+1,j)); for(int j=0;j<n;j++) swap(a(j,b),a(j,p+1)); l+=cd(0,M_PI);}
    cd pv=a(p,p+1); l+=log(pv); cd iv=1.0/pv;
    for(int i=p+2;i<n;i++){ cd u=a(p,i)*iv, v=a(p+1,i)*iv; if(u==0.0&&v==0.0) continue; cd*r=&a(i,0),*r0=&a(p,0),*r1=&a(p+1,0);
      for(int j=p+2;j<n;j++) r[j]+= -u*r1[j]+v*r0[j]; } }
  return l; }
typedef vector<cd> M;
static M mul(const M&a,const M&b){M c(k*k,0);for(int i=0;i<k;i++)for(int l=0;l<k;l++)for(int j=0;j<k;j++)c[i*k+j]+=a[i*k+l]*b[l*k+j];return c;}
static M com(const M&a,const M&b){M c=mul(a,b),d=mul(b,a);for(int i=0;i<k*k;i++)c[i]-=d[i];return c;}
static double trs(const M&a){cd t=0;for(int i=0;i<k;i++)for(int j=0;j<k;j++)t+=a[i*k+j]*a[j*k+i];return t.real();}
// i-eta form of (1/2)tr(tau^cT sbar^{mn}) supplied numerically
static double Ere[3][4][4],Eim[3][4][4];
static double SBf(const vector<double>&x,double*s){ vector<M> X(10,M(k*k,0)); vector<cd> w(2*k,0);
  for(int i=0;i<nx;i++){ const cd*b=Bm[i].data(); for(int a=0;a<10;a++)for(int j=0;j<k*k;j++)X[a][j]+=x[i]*b[a*k*k+j]; for(int j=0;j<2*k;j++)w[j]+=x[i]*b[10*k*k+j]; }
  double S=0; for(int a=0;a<6;a++)for(int b=a+1;b<6;b++)S-=4*trs(com(X[a],X[b])); for(int a=0;a<6;a++)for(int m=6;m<10;m++)S-=trs(com(X[a],X[m]));
  M C2(k*k,0); for(int a=0;a<6;a++){M q=mul(X[a],X[a]);for(int i=0;i<k*k;i++)C2[i]+=q[i];}
  for(int s1=0;s1<2;s1++)for(int i=0;i<k;i++)for(int j=0;j<k;j++)S+=(conj(w[s1*k+i])*C2[i*k+j]*w[s1*k+j]).real();
  static const cd I(0,1); static const cd tau[3][2][2]={{{0,1},{1,0}},{{0,-I},{I,0}},{{1,0},{0,-1}}};
  for(int c=0;c<3;c++){ M P(k*k,0); for(int i=0;i<k;i++)for(int j=0;j<k;j++)for(int p=0;p<2;p++)for(int q=0;q<2;q++)P[i*k+j]+=conj(w[p*k+j])*tau[c][p][q]*w[q*k+i];
    cd t=0;for(int i=0;i<k;i++)t+=P[i*k+i]; s[c]=t.real();
    for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){cd e(Ere[c][m][n],Eim[c][m][n]); if(e==0.0)continue; M q=com(X[6+m],X[6+n]);for(int i=0;i<k*k;i++)P[i]-=2.0*e*q[i];}
    S+=trs(P)/16; }
  return S;}
static cd logpf(const vector<double>&x){vector<cd>A(nf*nf,0);for(int z=0;z<nz;z++){cd v=x[id[z][0]]*val[z];A[id[z][1]*nf+id[z][2]]+=v;A[id[z][2]*nf+id[z][1]]-=v;}return lpf(A,nf);}
struct R{vector<array<double,6>> rec;long acc=0,tot=0;};
int main(int c,char**v){ ifstream f(v[1]); double T=atof(v[2]);int nth=atoi(v[3]); long seed=atol(v[4]); f>>k>>nx>>nf>>nz; id.resize(nz);val.resize(nz); for(int z=0;z<nz;z++){double a,b;f>>id[z][0]>>id[z][1]>>id[z][2]>>a>>b;val[z]=cd(a,b);}
  Bm.assign(nx,vector<cd>(10*k*k+2*k)); for(auto&r:Bm)for(auto&q:r){double a,b;f>>a>>b;q=cd(a,b);} 
  ifstream g("E.txt"); for(int a=0;a<3;a++)for(int m=0;m<4;m++)for(int n=0;n<4;n++)g>>Ere[a][m][n]>>Eim[a][m][n];
  { ifstream h(v[5]); vector<double>x(nx); for(auto&q:x)h>>q; double s[3]; cd l=logpf(x); cerr<<"test S_B "<<SBf(x,s)<<" log|Pf| "<<l.real()<<" phase(Pf^2) "<<remainder(2*l.imag(),2*M_PI)<<endl; }
  vector<R> rs(nth); vector<thread> th; for(int t=0;t<nth;t++)th.emplace_back([&,t]{ mt19937_64 g(seed*1000+t); normal_distribution<double> N; uniform_real_distribution<double> U; vector<double>x(nx); for(auto&q:x)q=1.0*N(g); double s[3]; double S=SBf(x,s); cd l=logpf(x); double lw=l.real()-S;
     int nc=6*k*k, na=4*(k*k-1); double st[4]={.35,.5,.6,.25}; long ac[4]={0},tr[4]={0}; auto t0=chrono::steady_clock::now(); long it=0; bool burn=true;
     while(true){ double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count(); if(el>T)break; if(burn&&el>T*.15){burn=false;}
       int b=it%4; auto y=x; int lo=b==0?0:b==1?nc:b==2?nc+na:0,hi=b==0?nc:b==1?nc+na:nx; 
       double jac=0; if(b==3){ // overall scaling of a random sector
          int sct=g()%3; lo=sct==0?0:sct==1?nc:nc+na; hi=sct==0?nc:sct==1?nc+na:nx; double e=st[3]*N(g); for(int i=lo;i<hi;i++)y[i]*=exp(e); jac=(hi-lo)*e; }
       else for(int i=lo;i<hi;i++) y[i]+=st[b]*N(g)*0.5;
       double s2[3]; double S2=SBf(y,s2); cd l2=logpf(y); double lw2=l2.real()-S2; tr[b]++; if(log(U(g))<lw2-lw+jac){x=y;lw=lw2;l=l2;S=S2;for(int c=0;c<3;c++)s[c]=s2[c];ac[b]++;}
       if(burn&&tr[b]%100==0){double r=ac[b]/100.; st[b]*=exp((r-.3)*.5); ac[b]=0;} 
       if(!burn&&it%8==0){ double q=s[0]*s[0]+s[1]*s[1]+s[2]*s[2],h=0; for(int i=0;i<nc;i++)h+=x[i]*x[i]; double aa=0;for(int i=nc;i<nc+na;i++)aa+=x[i]*x[i]; rs[t].rec.push_back({q,cos(l.imag()),sin(l.imag()),S,h,aa});} it++; }
     rs[t].tot=it; cerr<<"thread its "<<it<<" steps "<<st[0]<<" "<<st[1]<<" "<<st[2]<<" "<<st[3]<<endl; });
  for(auto&t:th)t.join(); for(int t=0;t<nth;t++)for(auto&r:rs[t].rec)cout<<t<<" "<<r[0]<<" "<<r[1]<<" "<<r[2]<<" "<<r[3]<<" "<<r[4]<<" "<<r[5]<<"\n"; }
