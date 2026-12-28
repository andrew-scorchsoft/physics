#include "bs.h"
int main(int c,char**v){double q=atof(v[1]),s1=atof(v[2]),s2=atof(v[3]),w1=atof(v[4]),w2=atof(v[5]);int ns=atoi(v[6]),nw=atoi(v[7]);g=10*q;
 for(int i=0;i<ns;i++){double s0=s1*pow(s2/s1,(double)i/(ns-1));printf("%.4f ",s0);
  for(int j=0;j<nw;j++){double w=w1+(w2-w1)*j/(nw-1);Res z=shoot(s0,w*10/g,1e-8,0,200);putchar("0-HX"[z.cls]);}puts("");}}
