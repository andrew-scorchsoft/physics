#include <complex.h>
#include <string.h>
#include <stdlib.h>
/* sum over sigma,tau,rho of sgn sgn sgn prod_i R[i][s_i][t_i][r_i], subset DP */
static int sg(int mask,int j){return __builtin_popcount(mask>>(j+1))&1?-1:1;}
void mixdet(int n,const double complex*R,double complex*out){
 int N=1<<n; double complex*cur=calloc((size_t)N*N*N,sizeof*cur),*nx=calloc((size_t)N*N*N,sizeof*nx);
 cur[0]=1;
 for(int i=0;i<n;i++){memset(nx,0,(size_t)N*N*N*sizeof*nx);
  for(int a=0;a<N;a++)if(__builtin_popcount(a)==i)for(int b=0;b<N;b++)if(__builtin_popcount(b)==i)for(int c=0;c<N;c++)if(__builtin_popcount(c)==i){
   double complex v=cur[((size_t)a*N+b)*N+c]; if(v==0)continue;
   for(int s=0;s<n;s++)if(!(a>>s&1))for(int t=0;t<n;t++)if(!(b>>t&1)){double complex w=v*(sg(a,s)*sg(b,t));
    for(int r=0;r<n;r++)if(!(c>>r&1))nx[((size_t)(a|1<<s)*N+(b|1<<t))*N+(c|1<<r)]+=w*sg(c,r)*R[((i*n+s)*n+t)*n+r];}}
  double complex*T=cur;cur=nx;nx=T;}
 *out=cur[((size_t)(N-1)*N+N-1)*N+N-1];free(cur);free(nx);}
