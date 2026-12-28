#include "star.h"
#include <cstdlib>
int main(int c,char**v){D De=atof(v[1]);D m2=De*(De-3);
 // small amplitude check & scan
 for(D x: {0.02,0.1,0.3,0.6}) for(D A0:{0.8,0.9,0.95,1.0,1.05,1.1}){D q;Out o; if(findq(x,A0,m2,1,0.3*De/A0,3*De/A0,q,o)) printf("p0=%g A0=%g q=%.8f q/D=%.6f Q=%.6g M=%.6g mu=%.8f err=%.1e r=%.2f\n",x,A0,q,q/De,o.Q,o.M,o.mu,o.maxr,o.r); else printf("p0=%g A0=%g none\n",x,A0);}
}
