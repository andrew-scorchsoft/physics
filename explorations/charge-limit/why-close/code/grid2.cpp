#include "star.h"
#include <cstdlib>
int main(int c,char**v){D De=atof(v[1]);D m2=De*(De-3); 
 for(D p0=0.3;p0<1.6;p0*=1.05) for(D a=0.4;a<12;a*=1.05){D q;Out o; if(findq(p0,a,m2,1,0.05*De/a,6*De/a+1,q,o,1e-9)) printf("%g %g %.8f %.8g %.8g %.8g\n",p0,a,q,o.Q,o.M,o.mu);}
}
