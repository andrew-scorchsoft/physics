// Links of a web sorted by time. Pairs with expected occupancy above vmax are skipped (chance exp(-vmax) of being a link).
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
long links(int n,int D,const float*p,float smax,int32_t*I,int32_t*J,long cap){
  long w=(n+63)/64,m=0; uint64_t*F=calloc((size_t)n*w,8),*P=calloc((size_t)n*w,8); if(!F||!P)return -1;
  for(int pass=0;pass<2;pass++)
  for(int i=0;i<n;i++){ const float*a=p+(size_t)i*D;
    for(int j=i+1;j<n;j++){ const float*b=p+(size_t)j*D; float dt=b[0]-a[0],r=0; for(int k=1;k<D;k++){float d=b[k]-a[k];r+=d*d;}
      float s=dt*dt-r; if(s<=0)continue;
      if(!pass){F[i*w+j/64]|=1ULL<<(j%64);P[j*w+i/64]|=1ULL<<(i%64);}
      else if(s<smax){ uint64_t*f=F+i*w,*g=P+j*w; int hit=0; for(long k=i/64;k<=j/64;k++) if(f[k]&g[k]){hit=1;break;}
        if(!hit){ if(m>=cap){free(F);free(P);return -2;} I[m]=i;J[m++]=j; } } } }
  free(F);free(P);return m;}
