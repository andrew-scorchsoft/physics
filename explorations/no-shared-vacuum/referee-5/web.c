/* referee 5. Build: gcc -O3 -march=native -shared -fPIC web.c -o web.so -lm, then set WEBSO to its path.
   Links of a D=4 web by bitsets: x linked to y iff future(x) & past(y) is empty.
   pts: N*4 (t,x,y,z) sorted by t. L>0: space is a torus of side L (need L>=2T). Returns the number of links written. */
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef uint64_t u;
long links(int N,const double*p,double L,int*I,int*J,long max){
  long W=(N+63)/64,n=0; u*F=calloc((size_t)N*W,8),*P=calloc((size_t)N*W,8);
  for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
    double t=p[4*j]-p[4*i],s=t*t;
    for(int k=1;k<4&&s>0;k++){double d=fabs(p[4*j+k]-p[4*i+k]);if(L>0&&d>L/2)d=L-d;s-=d*d;}
    if(s>0){F[(size_t)i*W+j/64]|=1ull<<(j%64);P[(size_t)j*W+i/64]|=1ull<<(i%64);}}
  for(int i=0;i<N;i++){u*f=F+(size_t)i*W;
    for(long w=i/64;w<W;w++){u b=f[w];while(b){int j=w*64+__builtin_ctzll(b);b&=b-1;
      u*q=P+(size_t)j*W;int ok=1;for(long v=i/64;v<=j/64;v++)if(f[v]&q[v]){ok=0;break;}
      if(ok){if(n<max){I[n]=i;J[n]=j;}n++;}}}}
  free(F);free(P);return n;}
/* past links of the origin of a conformally flat web: pts (u=time before now, x,y,z) sorted by u */
long past(int N,const double*p){long c=0;for(int i=0;i<N;i++){int ok=1;const double*a=p+4*i;
  for(int j=0;j<i&&ok;j++){const double*b=p+4*j;double t=a[0]-b[0],s=t*t;for(int k=1;k<4;k++)s-=(a[k]-b[k])*(a[k]-b[k]);if(s>0)ok=0;}c+=ok;}return c;}
