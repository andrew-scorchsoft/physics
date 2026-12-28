#include "star.h"
int main(){for(D De:{4.,6.})for(D A:{.95,1.,1.05}){D q;Out o;findq(.01,A,De*(De-3),1,.3*De/A,3*De/A,q,o,1e-13);printf("D=%g q=%.6f c=%.5f\n",De,q,(o.mu-De/q)/o.Q);}}
