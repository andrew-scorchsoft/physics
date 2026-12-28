#include "star.h"
int main(){ // m=1 flat; for each p0, scan A0: record q, and binding w=q mu
 for(D p0=.02;p0<3;p0*=1.15){ D best=0,bw=0,bQ=0,bM=0,bA=0; for(D a=.3;a<40;a*=1.02){D q;Out o; if(!findq(p0,a,1,0,.05/a,8/a,q,o,1e-10))continue; D w=q*o.mu; if(w<1-1e-4&&w>0&&o.maxr<1e-3*o.Q&&q>best){best=q;bw=w;bQ=o.Q;bM=o.M;bA=a;}} 
  printf("p0=%.4f qmax=%.6f w/m=%.6f Q=%.5g M=%.5g A0=%.3f\n",p0,best,bw,bQ,bM,bA);}
}
