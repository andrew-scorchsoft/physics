// Structured classical strategies for Q(q). After a change of basis the rule reads Tr(A_u w + B_w u) = 1 for u,w in mu_{q+1}
// (norm-1 elements of F_{q^2}, Tr to F_q). Take A_u=a u^e, B_w=b w^f, ef=1 mod q+1. Then (u,w) is good iff
// y=u^e w satisfies Tr(a y + b y^f)=1. Count of such y = good questions per row. Maximise over a,b by solving on random 4-tuples.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <random>
#include <numeric>
#include <cmath>
#include <ctime>
using namespace std; typedef long L; int K2,QQ; vector<int> lg,ex; 
int m(int a,int b){return a&&b?ex[lg[a]+lg[b]]:0;} int inv(int a){return ex[QQ-1-lg[a]];} int pw(int a,L e){return a?ex[(L)lg[a]*(e%(QQ-1))%(QQ-1)]:0;}
int main(int c,char**v){int k=atoi(v[1]);double T=atof(v[2]);bool all=atoi(v[3]);K2=2*k;QQ=1<<K2;int q=1<<k,N=q+1;
 int prim[]={0,0,7,0,19,0,67,0,285,0,1033,0,4179,0,16427,0,65581,0,262183,0,1048585};int P=prim[K2];
 lg.assign(QQ,0);ex.assign(2*QQ,0);int x=1;for(int i=0;i<QQ-1;i++){if(i&&x==1){puts("not primitive");return 1;}ex[i]=ex[i+QQ-1]=x;lg[x]=i;x<<=1;if(x&QQ)x^=P;}
 mt19937 g(5);vector<int> fs;for(int f=2;f<=N/2;f++)if(gcd(f,N)==1){bool p2=false;L z=1;for(int i=0;i<K2;i++){if(z==f||N-z==f)p2=true;z=z*2%N;}if(all||p2)fs.push_back(f);}
 vector<int> mu(N);for(int i=0;i<N;i++)mu[i]=ex[(L)(q-1)*i];
 int gb=0,gf=0;for(int f:fs){int best=0;clock_t t0=clock();while((clock()-t0)/(double)CLOCKS_PER_SEC<T/fs.size()){
   int A[4][5];bool ok=true;int is[4]={0,(int)(g()%N),(int)(g()%N),(int)(g()%N)};
   // unknowns a,a^q,b,b^q treated as free over F_{q^2}: solution automatically conjugate-consistent if unique
   for(int r=0;r<4;r++){int y=mu[is[r]],z=mu[(L)is[r]*f%N];A[r][0]=y;A[r][1]=inv(y);A[r][2]=z;A[r][3]=inv(z);A[r][4]=1;}
   for(int r=0;r<4&&ok;r++){int p=r;while(p<4&&!A[p][r])p++;if(p==4){ok=false;break;}swap(A[p],A[r]);int iv=inv(A[r][r]);for(int j=0;j<5;j++)A[r][j]=m(A[r][j],iv);
     for(int s=0;s<4;s++)if(s!=r&&A[s][r]){int h=A[s][r];for(int j=0;j<5;j++)A[s][j]^=m(h,A[r][j]);}}
   if(!ok)continue;int a=A[0][4],aq=A[1][4],b=A[2][4],bq=A[3][4];if(pw(a,q)!=aq||pw(b,q)!=bq)continue;
   int n=0;for(int i=0;i<N;i++){int j=(L)i*f%N;n+=(m(a,mu[i])^m(aq,mu[i?N-i:0])^m(b,mu[j])^m(bq,mu[j?N-j:0]))==1;}
   if(n>best)best=n;}
   if(best>gb){gb=best;gf=f;} if(c>4)printf("  f=%d:%d",f,best);}
 printf("q=2^%d N=%d: %d good per row (f=%d, %zu f tried) value>=%.5f  /sqrt(q)=%.3f  /q^(2/3)=%.3f\n",k,N,gb,gf,fs.size(),gb/(double)N,gb/sqrt(q),gb/pow(q,2/3.));}
