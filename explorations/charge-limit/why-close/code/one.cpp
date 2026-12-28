#include "star.h"
#include <cstdlib>
int main(int c,char**v){D De=atof(v[1]),lam=atof(v[2]);D m2=lam>0?De*(De-3):De*De;D p=atof(v[3]),a=atof(v[4]);D q;Out o;D s=lam>0?De:De; if(findq(p,a,m2,lam,0.05*s/a,6*s/a+1,q,o,atof(v[5])))printf("%.12f %.10g %.10g %.10g\n",q,o.Q,o.M,o.mu);}
