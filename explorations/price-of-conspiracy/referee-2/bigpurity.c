/* local search for eps_N, N=2..6. Lagrangians enumerated from the X-part subspace U (RREF) + symmetric form on U. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned short u16; typedef unsigned char u8;
int N,D,Q; long nb=0,cap; u16*G; u8*a; long v[4096]; int perm=0;
static int ph(int p,int q){ /* W_p W_q = i^k W_{p^q}, W=i^{x.z}X^xZ^z */
  int m=D-1,x1=p&m,z1=p>>N,x2=q&m,z2=q>>N,x=x1^x2,z=z1^z2;
  int k=__builtin_popcount(x1&z1)+__builtin_popcount(x2&z2)+2*__builtin_popcount(z1&x2)-__builtin_popcount(x&z);
  return ((k%4)+4)%4; }
static void elems(long b,int*e,signed char*s){ e[0]=0;s[0]=1; int n=1; for(int i=0;i<N;i++){int g=G[b*N+i]; for(int j=0;j<n;j++){int k=ph(g,e[j]); if(k&1)abort(); e[n+j]=g^e[j]; s[n+j]=s[j]*(k?-1:1);} n*=2;} }
static void addU(int*u,int*piv,int r){ int pm=0; for(int i=0;i<r;i++)pm|=1<<piv[i];
  int w[8],nw=0; for(int c=0;c<N;c++) if(!(pm>>c&1)){int z=1<<c; for(int i=0;i<r;i++) if(u[i]>>c&1) z|=1<<piv[i]; w[nw++]=z;}
  int nf=r*(r+1)/2; for(long f=0;f<(1L<<nf);f++){ int z[8]={0},t=0; for(int i=0;i<r;i++)for(int j=i;j<r;j++,t++) if(f>>t&1){z[i]|=1<<piv[j]; if(i!=j) z[j]|=1<<piv[i];}
    for(int i=0;i<r;i++)G[nb*N+i]=u[i]|(z[i]<<N); for(int i=0;i<nw;i++)G[nb*N+r+i]=w[i]<<N; nb++; } }
static void recU(int c,int*u,int*piv,int r){ /* scan columns; each column is pivot or free with arbitrary entries in existing rows */
  if(c==N){addU(u,piv,r);return;}
  for(int m=0;m<(1<<r);m++){ for(int i=0;i<r;i++) if(m>>i&1)u[i]|=1<<c; recU(c+1,u,piv,r); for(int i=0;i<r;i++)u[i]&=~(1<<c);}
  u[r]=1<<c;piv[r]=c;recU(c+1,u,piv,r+1);u[r]=0; }
static void app(long b,int sg){int e[64];signed char s[64];elems(b,e,s);for(int j=1;j<D;j++)v[e[j]]+=sg*s[j]*(__builtin_parity(j&a[b])?-1:1);}
int main(int c,char**g){ N=atoi(g[1]);int T=atoi(g[2]);D=1<<N;Q=D*D; cap=1;for(int i=1;i<=N;i++)cap*=(1<<i)+1; G=malloc(cap*N*2);a=malloc(cap);int u[8]={0},piv[8]={0};recU(0,u,piv,0);
 if(nb!=cap){printf("count wrong %ld %ld\n",nb,cap);return 1;} double k=(double)cap/(D+1); srand(5);
 for(int t=0;t<T;t++){ memset(v,0,sizeof v); int fixed=t%2; if(fixed)for(int p=1;p<Q;p++)v[p]=(p&(D-1))?(rand()%3-1):1000000; 
  if(!fixed)for(long b=0;b<nb;b++){a[b]=rand()%D;app(b,1);} double e0=-1; int sw=0;
  for(;;sw++){ long ch=0; int seed=(sw==0&&fixed); static long v0[4096]; if(seed){memcpy(v0,v,sizeof v);memset(v,0,sizeof v);}
   for(long b=0;b<nb;b++){ int e[64];signed char s[64];elems(b,e,s); long w[64]; long*V=seed?v0:v;
     if(!seed)for(int j=1;j<D;j++)v[e[j]]-=s[j]*(__builtin_parity(j&a[b])?-1:1);
     w[0]=0;for(int j=1;j<D;j++)w[j]=V[e[j]]*s[j]; for(int h=1;h<D;h*=2)for(int i=0;i<D;i+=2*h)for(int j=i;j<i+h;j++){long x=w[j],y=w[j+h];w[j]=x+y;w[j+h]=x-y;}
     int ba=seed?0:a[b]; for(int x=0;x<D;x++)if(w[x]>w[ba])ba=x; if(seed||ba!=a[b]){ch++;a[b]=ba;}
     for(int j=1;j<D;j++)v[e[j]]+=s[j]*(__builtin_parity(j&a[b])?-1:1);}
   double E=0;for(int p=1;p<Q;p++)E+=(double)v[p]*v[p]; E/=(Q-1.0)*k*k; if(sw==0)e0=E; if(N==6&&sw%5==0){printf("  sweep %d eps %.6f changed %ld\n",sw,E,ch);fflush(stdout);} if(!ch||sw>200)  {printf("N=%d start=%s first=%.6f final eps=%.6f sweeps=%d\n",N,fixed?"fixed state":"random",e0,E,sw);fflush(stdout);break;} } }
}
