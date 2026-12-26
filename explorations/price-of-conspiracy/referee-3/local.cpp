// Classical strategies for Q(q): alternating best response with random restarts/kicks. Verifies the winner from the raw rule.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
#include <cmath>
#include <ctime>
using namespace std; int Q,POLY,k,N; vector<int> M; vector<int> sq; int m(int a,int b){return M[a*Q+b];}
int mul(int a,int b){int r=0;while(b){if(b&1)r^=a;a<<=1;if(a&Q)a^=POLY;b>>=1;}return r;}
int main(int c,char**v){Q=atoi(v[1]);double T=atof(v[2]);mt19937 g(atoi(v[3]));int polys[]={0,3,7,11,19,37,67,131};k=__builtin_ctz(Q);POLY=polys[k];N=Q+1;
 M.resize(Q*Q);sq.resize(Q);for(int a=0;a<Q;a++)for(int b=0;b<Q;b++)M[a*Q+b]=mul(a,b);for(int a=0;a<Q;a++)sq[m(a,a)]=a;
 vector<int>U0(N,1),U1(N),R(N*N);for(int i=0;i<Q;i++)U1[i]=i;U0[Q]=0;U1[Q]=1;
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)R[i*N+j]=sq[m(m(U0[i],U1[i]),m(U0[j],U1[j]))];
 vector<int>a(2*N),b(2*N),B; int best=0; clock_t t0=clock(); vector<int> cn(Q*Q);
 auto step=[&](vector<int>&x,const vector<int>&y,int i){ // best response of i against y (rule symmetric in u,w)
   for(auto&z:cn)z=0; int bs=-1,nb=0,ch=0;
   for(int j=0;j<N;j++){int r=R[i*N+j]^m(y[2*j],U0[i])^m(y[2*j+1],U1[i]);
     if(j<Q){for(int s=0;s<Q;s++)cn[(r^m(s,U1[j]))*Q+s]++;} else for(int s=0;s<Q;s++)cn[s*Q+r]++;}
   for(int z=0;z<Q*Q;z++){if(cn[z]>bs){bs=cn[z];nb=1;ch=z;}else if(cn[z]==bs&&g()%++nb==0)ch=z;}
   x[2*i]=ch/Q;x[2*i+1]=ch%Q;return bs;};
 while((clock()-t0)/(double)CLOCKS_PER_SEC<T){
   for(auto&z:a)z=g()%Q;for(auto&z:b)z=g()%Q; int cur=0,st=0; vector<int>sa=a,sb=b;int sv=0;
   while(st<400&&(clock()-t0)/(double)CLOCKS_PER_SEC<T){
     int p=-1,s=0; for(int it=0;it<60&&s!=p;it++){p=s;for(int i=0;i<N;i++)step(a,b,i);s=0;for(int j=0;j<N;j++)s+=step(b,a,j);}
     if(s>=sv){if(s>sv)st=0;sv=s;sa=a;sb=b;}else{a=sa;b=sb;} st++;
     if(sv>best){best=sv;int chk=0;for(int i=0;i<N;i++)for(int j=0;j<N;j++)chk+=(m(sa[2*i],U0[j])^m(sa[2*i+1],U1[j])^m(sb[2*j],U0[i])^m(sb[2*j+1],U1[i]))==R[i*N+j];if(chk!=best)puts("MISMATCH");}
     int kk=1+g()%(1+N/6);for(int z=0;z<kk;z++){int i=g()%N;(g()&1?a:b)[2*i+(g()&1)]=g()%Q;}}}
 // integer counting bound
 double cap=2.0*N*(N-1)*(N-2)/6;int tot=0;{vector<int>d(N,2);tot=2*N;double used=0;for(;;){int i=0;for(int j=1;j<N;j++)if(d[j]<d[i])i=j;double inc=d[i]*(d[i]-1)/2.;if(d[i]>=N||used+inc>cap)break;used+=inc;d[i]++;tot++;}}
 printf("q=%d N=%d seed %s: best %d/%d = %.4f  -log2/n=%.4f  counting bound %d  Theorem J %.4f  trivial (4N-4) %d  exponent -log_N(best/N^2)=%.3f\n",Q,N,v[3],best,N*N,best/(double)(N*N),-log2(best/(double)(N*N))/(2*k),tot,pow(2,1/3.)*pow(N,-1/3.)+2./N,4*N-4,-log(best/(double)(N*N))/log(N));
}
